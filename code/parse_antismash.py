#!/usr/bin/env python3
"""parse_antismash.py -- turn antiSMASH JSONs into candidate tables.

Reads as_runs/<ACC>/<ACC>.json.gz and writes three TSVs:

  genome_summary.tsv  one row per genome: contigs, BGCs, RiPP BGCs, novel
                      RiPP BGCs, RRE hits, predicted peptides
  regions.tsv         one row per BGC region: coordinates, products,
                      categories, contig length, contig-edge flag,
                      KnownClusterBlast hits, CompaRiPPson hits, RRE support
  candidates.tsv      the shortlist: RiPP regions with no known-cluster
                      match and not on a contig edge, with predicted core
                      peptides

The contig-edge flag matters because 94% of this genome set is
metagenome-assembled. A cluster running off the end of a contig is
truncated, which both hides real clusters and makes partial ones look novel.
Edge regions are reported in regions.tsv but excluded from candidates.tsv.

Usage
-----
  python3 parse_antismash.py --runs as_runs --out-dir results

  # add taxonomy columns
  python3 parse_antismash.py --runs as_runs --out-dir results \
      --metadata main/kept_genomes.tsv

  # print the motif structure
  python3 parse_antismash.py --runs as_runs --inspect-motifs
"""
import argparse
import csv
import glob
import gzip
import json
import os
import sys

RIPP_MODULES = [
    "antismash.modules.lanthipeptides",
    "antismash.modules.lassopeptides",
    "antismash.modules.thiopeptides",
    "antismash.modules.sactipeptides",
]
EDGE_MARGIN = 100   # bp; a region within this of a contig end counts as edge


def contig_length(rec):
    """Contig length from an antiSMASH record.

    antiSMASH 8 serialises Biopython Seq objects as
    {"data": "<ACGT...>", "alphabet": "DNA"} -- so len(rec["seq"]) is 2,
    not the contig length. Getting this wrong marks EVERY region as
    contig-edge.
    """
    s = rec.get("seq")
    if isinstance(s, dict):
        d = s.get("data")
        if isinstance(d, str):
            return len(d)
        return 0
    if isinstance(s, str):
        return len(s)
    return 0


def load(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return json.load(fh)


def iter_runs(runs_dir):
    for p in sorted(glob.glob(os.path.join(runs_dir, "*", "*.json.gz"))
                    + glob.glob(os.path.join(runs_dir, "*", "*.json"))):
        acc = os.path.basename(os.path.dirname(p))
        yield acc, p


# ---------- extraction ----------
def known_hits_for_region(mods, region_number):
    """KnownClusterBlast hits for one region. 0 => nothing in MIBiG matches."""
    cb = mods.get("antismash.modules.clusterblast") or {}
    kc = cb.get("knowncluster") or {}
    best_name, best_pct, hits = "", "", None
    for res in kc.get("results", []) or []:
        if res.get("region_number") != region_number:
            continue
        hits = res.get("total_hits", 0)
        ranking = res.get("ranking") or []
        if ranking:
            try:
                top = ranking[0]
                # ranking entries are [ {cluster info}, {score info} ]
                info = top[0] if isinstance(top, list) else top
                if isinstance(info, dict):
                    best_name = str(info.get("accession")
                                    or info.get("description") or "")[:120]
                sc = top[1] if isinstance(top, list) and len(top) > 1 else {}
                if isinstance(sc, dict):
                    best_pct = sc.get("similarity", sc.get("hits", ""))
            except Exception:
                pass
    return (hits if hits is not None else ""), best_name, best_pct


def comparippson_hits(mod):
    """Count CompaRiPPson hits across databases. 0 => novel peptide.

    Key name differs by module: lanthipeptides/thiopeptides use
    'comparippson', lassopeptides/sactipeptides use 'comparippson_results'.
    """
    mod = mod or {}
    cp = {}
    for k, v in mod.items():
        if "comparippson" in k.lower() and isinstance(v, dict):
            cp = v
            break
    total, names = 0, []
    for db in cp.get("db_results", []) or []:
        hits = db.get("hits") or {}
        for _q, h in hits.items():
            if isinstance(h, dict):
                total += len(h)
                names.extend(list(h.keys())[:2])
            elif isinstance(h, list):
                total += len(h)
    return total, ";".join(names[:3])


def _flatten_motifs(container):
    """antiSMASH stores motifs as locus -> LIST of motif dicts (and in some
    modules as a bare list). Yield every motif dict, whatever the nesting."""
    if not container:
        return
    if isinstance(container, dict):
        vals = container.values()
    elif isinstance(container, list):
        vals = container
    else:
        return
    for v in vals:
        if isinstance(v, dict):
            yield v
        elif isinstance(v, list):
            for vv in v:
                if isinstance(vv, dict):
                    yield vv


def motif_rows(mod):
    """Pull predicted precursor peptides out of a RiPP module.

    Confidence matters here: antiSMASH emits low-scoring guesses, and loci
    named allorf_* were found by scanning all ORFs rather than annotated
    genes. Both are kept but flagged so they can be ranked, not trusted.
    """
    out = []
    mod = mod or {}
    containers = []
    for k, v in mod.items():
        if "motif" in k.lower():
            containers.append(v)
    for m in (mm for c in containers for mm in _flatten_motifs(c)):
        core = (m.get("core") or m.get("core_seq")
                or m.get("core_peptide") or "")
        leader = m.get("leader") or m.get("leader_seq") or ""
        det = m.get("detailed_info") or {}

        def first(key):
            v = det.get(key)
            if isinstance(v, list) and v:
                return v[0]
            return v if v is not None else ""

        locus = m.get("locus_tag") or ""
        out.append({
            "locus": locus,
            "peptide_class": m.get("peptide_class") or m.get("peptide_type")
                             or "",
            "peptide_subclass": m.get("peptide_subclass") or "",
            "core": core,
            "core_len": len(core) if isinstance(core, str) else "",
            "leader": leader,
            "tail": m.get("tail") or "",
            "full_precursor": (leader or "") + (core or "")
                              + (m.get("tail") or ""),
            "leader_len": len(leader) if isinstance(leader, str) else "",
            "score": m.get("score", ""),
            "rodeo_score": first("RODEO_score"),
            "n_bridges": first("number_of_bridges"),
            "from_allorf": int(str(locus).startswith("allorf")),
            "mono_mass": m.get("monoisotopic_mass", ""),
            "mol_weight": m.get("molecular_weight", ""),
            "location": m.get("location", ""),
            "tool": m.get("tool", ""),
        })
    return out


def rre_support(mods):
    """RREFinder hit counts. RRE is a class-independent RiPP handle."""
    rr = mods.get("antismash.modules.rrefinder") or {}
    by_pc = rr.get("hits_by_protocluster") or {}
    by_cds = rr.get("hits_by_cds") or {}
    n_pc = sum(len(v) if isinstance(v, (list, dict)) else 1
               for v in by_pc.values())
    return len(by_cds), n_pc, by_pc


def cmd_inspect_motifs(args):
    """Find the first non-empty motif anywhere and print its real shape."""
    shown = 0
    for acc, path in iter_runs(args.runs):
        try:
            d = load(path)
        except Exception:
            continue
        for rec in d.get("records", []):
            mods = rec.get("modules", {})
            for mname in RIPP_MODULES:
                m = mods.get(mname) or {}
                motifs = m.get("motifs") or {}
                if motifs:
                    print(f"\n===== {mname} motifs in {acc} / {rec.get('id')}")
                    items = (list(motifs.items()) if isinstance(motifs, dict)
                             else list(enumerate(motifs)))
                    k, v = items[0]
                    print("motif key:", k)
                    if isinstance(v, dict):
                        for kk, vv in v.items():
                            s = json.dumps(vv)
                            print(f"  {kk}: {s[:160]}")
                    else:
                        print(" ", json.dumps(v)[:400])
                    shown += 1
                    if shown >= args.n:
                        return
    if not shown:
        print("No non-empty motifs found yet. Normal early in the run -- "
              "most genomes have no characterisable RiPP. Re-run later.")


def main():
    ap = argparse.ArgumentParser(
        description="Parse antiSMASH JSONs into candidate tables.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default="as_runs")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--metadata",
                    help="kept_genomes.tsv to join taxonomy/quality columns")
    ap.add_argument("--edge-margin", type=int, default=EDGE_MARGIN)
    ap.add_argument("--include-edge", action="store_true",
                    help="keep contig-edge regions in candidates.tsv "
                         "(default: exclude -- truncated clusters fake novelty)")
    ap.add_argument("--inspect-motifs", action="store_true")
    ap.add_argument("-n", type=int, default=2)
    args = ap.parse_args()

    if args.inspect_motifs:
        cmd_inspect_motifs(args)
        return

    meta = {}
    if args.metadata and os.path.exists(args.metadata):
        with open(args.metadata) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                meta[row.get("accession", "")] = row

    os.makedirs(args.out_dir, exist_ok=True)
    gsum, regions, cands = [], [], []
    n_files = n_bad = 0
    from collections import Counter
    PEPTIDES = []
    prod_counts = Counter()
    ripp_prod_counts = Counter()
    contig_lens = []

    for acc, path in iter_runs(args.runs):
        try:
            d = load(path)
        except Exception as e:
            n_bad += 1
            print(f"  skip {acc}: {e}", file=sys.stderr)
            continue
        n_files += 1

        g = {"accession": acc, "n_contigs": 0, "n_regions": 0,
             "n_ripp_regions": 0, "n_ripp_novel": 0,
             "n_ripp_novel_anyloc": 0, "n_ripp_edge": 0,
             "n_rre_cds": 0, "n_peptides": 0}
        m = meta.get(acc, {})
        for col in ("family", "genus", "completeness", "contamination",
                    "n50", "contig_count", "is_mag", "gtdb_taxonomy"):
            g[col] = m.get(col, "")

        for rec in d.get("records", []):
            g["n_contigs"] += 1
            contig_len = contig_length(rec)
            contig_id = rec.get("id", "")
            mods = rec.get("modules", {})
            n_rre_cds, _n_rre_pc, _ = rre_support(mods)
            g["n_rre_cds"] += n_rre_cds

            # predicted peptides from every RiPP-class module on this contig
            peps = []
            for mname in RIPP_MODULES:
                for row in motif_rows(mods.get(mname)):
                    row["module"] = mname.rsplit(".", 1)[-1]
                    peps.append(row)
            g["n_peptides"] += len(peps)
            for row in peps:
                rec_row = {"accession": acc, "contig": contig_id,
                           "family": g["family"], "genus": g["genus"]}
                rec_row.update(row)
                PEPTIDES.append(rec_row)

            for i, area in enumerate(rec.get("areas", []) or [], start=1):
                g["n_regions"] += 1
                start, end = area.get("start", 0), area.get("end", 0)
                products = area.get("products") or []
                pcs = area.get("protoclusters") or {}
                cats = sorted({(v or {}).get("category", "")
                               for v in pcs.values() if isinstance(v, dict)}
                              - {""})
                is_ripp = "RiPP" in cats or any(
                    "ripp" in str(p).lower() for p in products)
                for pr in products:
                    prod_counts[str(pr)] += 1
                    if is_ripp:
                        ripp_prod_counts[str(pr)] += 1
                if contig_len:
                    contig_lens.append(contig_len)

                on_edge = bool(contig_len) and (
                    start <= args.edge_margin
                    or end >= contig_len - args.edge_margin)

                kh, kname, kpct = known_hits_for_region(mods, i)
                cp_total = 0
                cp_names = []
                for mname in RIPP_MODULES:
                    t, nm = comparippson_hits(mods.get(mname))
                    cp_total += t
                    if nm:
                        cp_names.append(nm)

                row = {
                    "accession": acc, "contig": contig_id,
                    "contig_len": contig_len, "region": i,
                    "start": start, "end": end, "length": end - start,
                    "products": ";".join(map(str, products)),
                    "categories": ";".join(cats),
                    "is_ripp": int(is_ripp),
                    "on_contig_edge": int(on_edge),
                    "knowncluster_hits": kh,
                    "knowncluster_best": kname,
                    "knowncluster_pct": kpct,
                    "comparippson_hits": cp_total,
                    "comparippson_best": ";".join(cp_names)[:120],
                    "rre_cds_hits": n_rre_cds,
                    "n_peptides_on_contig": len(peps),
                    "family": g["family"], "genus": g["genus"],
                }
                regions.append(row)

                if is_ripp:
                    g["n_ripp_regions"] += 1
                    if on_edge:
                        g["n_ripp_edge"] += 1
                    novel = (kh == 0 or kh == "") and cp_total == 0
                    if novel:
                        g["n_ripp_novel_anyloc"] += 1
                    if novel and (not on_edge or args.include_edge):
                        g["n_ripp_novel"] += 1
                        c = dict(row)
                        if peps:
                            best = max(peps, key=lambda p: (
                                len(p["core"]) if isinstance(p["core"], str)
                                else 0))
                            c.update({f"pep_{k}": v for k, v in best.items()})
                        cands.append(c)
        gsum.append(g)

    def write_tsv(name, rows):
        p = os.path.join(args.out_dir, name)
        if not rows:
            open(p, "w").write("")
            return p, 0
        cols = []
        for r in rows:
            for k in r:
                if k not in cols:
                    cols.append(k)
        with open(p, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        return p, len(rows)

    # every predicted peptide, with provenance, as its own table
    pep_rows = []
    for r in regions:
        pass
    p0, n0 = write_tsv("peptides.tsv", PEPTIDES)
    p1, n1 = write_tsv("genome_summary.tsv", gsum)
    p2, n2 = write_tsv("regions.tsv", regions)
    p3, n3 = write_tsv("candidates.tsv", cands)

    tot_reg = sum(g["n_regions"] for g in gsum)
    tot_ripp = sum(g["n_ripp_regions"] for g in gsum)
    tot_novel = sum(g["n_ripp_novel"] for g in gsum)
    tot_edge = sum(g["n_ripp_edge"] for g in gsum)
    tot_pep = sum(g["n_peptides"] for g in gsum)
    tot_rre = sum(g["n_rre_cds"] for g in gsum)
    with_ripp = sum(1 for g in gsum if g["n_ripp_regions"])

    tot_novel_any = sum(g["n_ripp_novel_anyloc"] for g in gsum)

    print(f"genomes parsed      : {n_files:,}" + (f"  ({n_bad} unreadable)"
                                                  if n_bad else ""))
    print(f"BGC regions         : {tot_reg:,}")
    print(f"RiPP regions        : {tot_ripp:,}")
    print(f"  on contig edge    : {tot_edge:,}  (excluded from candidates)")
    print(f"  no known match    : {tot_novel_any:,} "
          f"(all locations)")
    print(f"  CANDIDATES        : {tot_novel:,} "
          f"({'edge included' if args.include_edge else 'edge excluded'})")
    print(f"genomes with a RiPP : {with_ripp:,} / {n_files:,}"
          f" ({100*with_ripp/max(n_files,1):.1f}%)")
    print(f"RREFinder CDS hits  : {tot_rre:,}")
    print(f"predicted peptides  : {tot_pep:,}")
    if PEPTIDES:
        scored = [p for p in PEPTIDES
                  if isinstance(p.get("score"), (int, float))]
        pos = [p for p in scored if p["score"] > 0]
        allorf = [p for p in PEPTIDES if p.get("from_allorf")]
        rodeo = [p for p in PEPTIDES
                 if str(p.get("rodeo_score") or "0") not in ("0", "", "None")]
        print(f"  score > 0         : {len(pos):,} / {len(scored):,}"
              f"   <-- the only ones antiSMASH is confident in")
        print(f"  RODEO score > 0   : {len(rodeo):,}")
        print(f"  from allorf scan  : {len(allorf):,}"
              f"   (found outside gene annotation)")
        cls = Counter(p.get("peptide_class", "") for p in PEPTIDES)
        print("  classes           : "
              + ", ".join(f"{k}={v}" for k, v in cls.most_common(5)))

    if contig_lens:
        cl = sorted(contig_lens)
        med = cl[len(cl)//2]
        print(f"contig len (median) : {med:,} bp  "
              f"(min {cl[0]:,}, max {cl[-1]:,})")

    if ripp_prod_counts:
        print("\nRiPP products (why peptide predictions may be scarce):")
        for prod, n in ripp_prod_counts.most_common(12):
            generic = " <- generic: no precursor prediction" \
                if prod.lower() in ("ripp-like",) else ""
            print(f"  {prod:<28} {n:>6,}{generic}")

    if prod_counts:
        print("\nAll BGC products (top 12):")
        for prod, n in prod_counts.most_common(12):
            print(f"  {prod:<28} {n:>6,}")
    print(f"\nwrote {p0} ({n0:,})\n      {p1} ({n1:,})"
          f"\n      {p2} ({n2:,})\n      {p3} ({n3:,})")
    print("\nNOTE: 'no known match' means nothing in MIBiG matched -- a")
    print("candidate, not a discovery. Check top hits against the primary")
    print("literature before claiming novelty.")


if __name__ == "__main__":
    main()
