#!/usr/bin/env python3
"""validate_precursors.py -- recovery test for the precursor search.

antiSMASH produced 36 precursor predictions across the Planctomycetota set.
Those are the only semi-independent reference available, so a search that
cannot re-find them is not a method. This script measures that recovery.

For each antiSMASH precursor the full peptide is reconstructed from leader,
core and tail, and matched against the ORFs the search produced in the same
genome: exact match, or containment in either direction, since antiSMASH and
a raw ORF scan can disagree on the start codon.

Reports the recovery rate and, for recovered precursors, their rank among
that region's candidates. Recovery alone is not sufficient: a search that
re-finds them but ranks them among thousands of decoys is not usable.

Usage
-----
  python3 validate_precursors.py --peptides results/peptides.tsv \
      --runs as_runs
"""
import argparse
import csv
import glob
import gzip
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from find_precursors import (contig_seq, find_orfs, score_precursor)
except Exception as e:
    sys.exit(f"Could not import find_precursors.py (keep it in the same "
             f"folder): {e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--peptides", default="results/peptides.tsv")
    ap.add_argument("--runs", default="as_runs")
    ap.add_argument("--min-aa", type=int, default=20)
    ap.add_argument("--max-aa", type=int, default=150)
    ap.add_argument("--flank", type=int, default=8000)
    args = ap.parse_args()

    # Pull antiSMASH's own motifs straight out of the JSONs. peptides.tsv
    # keeps only the leader length, and the leader sequence is needed to
    # reconstruct the full precursor.
    by_acc = {}
    n_pep = 0
    for path in sorted(glob.glob(os.path.join(args.runs, "*", "*.json.gz"))):
        acc = os.path.basename(os.path.dirname(path))
        try:
            d = json.load(gzip.open(path, "rt"))
        except Exception:
            continue
        found = []
        for rec in d.get("records", []):
            for mn, m in (rec.get("modules") or {}).items():
                if not isinstance(m, dict):
                    continue
                for k, v in m.items():
                    if "motif" not in k.lower():
                        continue
                    vals = (v.values() if isinstance(v, dict)
                            else v if isinstance(v, list) else [])
                    for item in vals:
                        group = item if isinstance(item, list) else [item]
                        for mo in group:
                            if not isinstance(mo, dict):
                                continue
                            core = mo.get("core") or ""
                            if not core:
                                continue
                            found.append({
                                "leader": mo.get("leader") or "",
                                "core": core,
                                "tail": mo.get("tail") or "",
                                "locus": mo.get("locus_tag") or "",
                                "score": mo.get("score", ""),
                                "core_len": len(core),
                                "from_allorf": int(str(
                                    mo.get("locus_tag") or "").startswith(
                                        "allorf")),
                            })
        if found:
            by_acc[acc] = found
            n_pep += len(found)

    if not by_acc:
        sys.exit(f"No antiSMASH motifs found under {args.runs}")
    print(f"antiSMASH precursors to recover: {n_pep} "
          f"across {len(by_acc)} genomes")

    n_exact = n_contained = n_missed = 0
    results = []

    for acc, plist in sorted(by_acc.items()):
        hits = glob.glob(os.path.join(args.runs, acc, "*.json.gz"))
        if not hits:
            print(f"  {acc}: JSON missing, skipped")
            continue
        try:
            d = json.load(gzip.open(hits[0], "rt"))
        except Exception as e:
            print(f"  {acc}: unreadable ({e})")
            continue

        # all candidate ORFs in this genome's RiPP regions, with scores
        cands = []
        for rec in d.get("records", []):
            areas = rec.get("areas") or []
            if not areas:
                continue
            seq = contig_seq(rec)
            if not seq:
                continue
            for area in areas:
                prods = area.get("products") or []
                pcs = area.get("protoclusters") or {}
                cats = {(v or {}).get("category", "")
                        for v in pcs.values() if isinstance(v, dict)}
                if not ("RiPP" in cats or any("ripp" in str(x).lower()
                                              for x in prods)):
                    continue
                ws = max(0, area.get("start", 0) - args.flank)
                we = min(len(seq), area.get("end", 0) + args.flank)
                for o in find_orfs(seq[ws:we], args.min_aa, args.max_aa):
                    sc, _ = score_precursor(o["aa"])
                    cands.append((sc, o["aa"]))
        cands.sort(reverse=True, key=lambda x: x[0])
        aas = [a for _s, a in cands]
        n_c = len(cands)

        for p in plist:
            leader = (p.get("leader") or "").strip()
            core = (p.get("core") or "").strip()
            tail = (p.get("tail") or "").strip()
            target = leader + core + tail
            if not target:
                continue

            status, rank, sc_at = "missed", "", ""
            # exact
            for i, a in enumerate(aas):
                if a == target:
                    status, rank, sc_at = "exact", i + 1, cands[i][0]
                    break
            if status == "missed":
                for i, a in enumerate(aas):
                    if target in a or a in target:
                        status, rank, sc_at = "contained", i + 1, cands[i][0]
                        break

            if status == "exact":
                n_exact += 1
            elif status == "contained":
                n_contained += 1
            else:
                n_missed += 1

            results.append({
                "accession": acc, "locus": p.get("locus", ""),
                "core_len": p.get("core_len", ""),
                "as_score": p.get("score", ""),
                "from_allorf": p.get("from_allorf", ""),
                "status": status, "rank": rank, "our_score": sc_at,
                "n_candidates": n_c,
            })

    tot = n_exact + n_contained + n_missed
    print(f"\n{'acc':<18} {'locus':<34} {'asm_sc':>7} {'status':<10} "
          f"{'rank':>7} {'our_sc':>7} {'of':>8}")
    for r in results:
        print(f"{r['accession']:<18} {str(r['locus'])[:34]:<34} "
              f"{str(r['as_score']):>7} {r['status']:<10} "
              f"{str(r['rank']):>7} {str(r['our_score']):>7} "
              f"{r['n_candidates']:>8,}")

    print(f"\n--- RECOVERY ---")
    print(f"exact      : {n_exact:,} / {tot:,}")
    print(f"contained  : {n_contained:,} / {tot:,}")
    print(f"missed     : {n_missed:,} / {tot:,}")
    rec = n_exact + n_contained
    print(f"recovered  : {rec:,} / {tot:,} "
          f"({100*rec/max(tot,1):.0f}%)")

    ranks = [r["rank"] for r in results if isinstance(r["rank"], int)]
    if ranks:
        ranks.sort()
        print(f"\nrank among candidates (lower is better):")
        print(f"  best {ranks[0]:,}  median {ranks[len(ranks)//2]:,}  "
              f"worst {ranks[-1]:,}")
        top100 = sum(1 for x in ranks if x <= 100)
        print(f"  in top 100: {top100:,} / {len(ranks):,}")
        print("\nIf recovery is high but ranks are poor, the ORF search works")
        print("and the SCORE does not -- that is a fixable problem.")
        print("If recovery is low, the ORF search itself is missing them.")


if __name__ == "__main__":
    main()
