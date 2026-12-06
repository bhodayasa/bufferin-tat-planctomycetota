#!/usr/bin/env python3
"""mnio_filter.py -- remove artefacts from mnio_precursor_candidates.tsv.

mnio_loci.py produced 37,524 short ORFs and called 7,836 of them
cysteine-dyad hits. That list is dominated by two artefacts, both caused by a
six-frame ORF search in a GC-rich phylum:

  1. Alternate frames of real genes. The five wrong frames of a 900 bp
     DUF692 gene contain many short ORFs, all at distance 0 from the
     anchor. They are not genes.
  2. Compositional artefacts. In GC-rich DNA the wrong frames are rich in
     glycine, alanine, arginine, proline and cysteine (GGC and GGG give
     glycine, TGC gives cysteine), so a cysteine-dyad filter selects for
     the artefact. A peptide reading
     MFTKGASGGGGCGGGCGGGGGGCGGGGGCGGGCGGCGG is a frameshift, not a
     precursor.

Filters applied:

  frame   an ORF must either coincide with an annotated CDS, making it a
          real short gene, or lie in an intergenic gap, where gene calling
          may have skipped it, which is how real precursors are missed. An
          ORF that overlaps a CDS without coinciding with it is an
          alternate frame and is dropped.
  nested  ORFs sharing a stop codon are one ORF; the longest is kept.
  comp    low-complexity and GC-frame compositions are rejected.
  arch    a precursor carries its modifiable residues in the core, not the
          leader, so the cysteines must sit in the C-terminal portion with
          the leader no more cysteine-rich than the core.

Each filter reports how much it removed, so the attrition is auditable.

Usage
-----
  python3 mnio_filter.py --in-dir mnio --out-dir mnio_filt
"""
import argparse
import csv
import os
from collections import Counter, defaultdict

csv.field_size_limit(1 << 24)

# amino acids whose codons are AT-rich; a frame containing almost none
# of them is very likely a shifted frame of GC-rich DNA
AT_AA = set("KNIEDFYM")
# amino acids enriched in the wrong frames of GC-rich DNA
GC_AA = set("GARPW")


def load_cds(faa):
    """{(acc, contig): [(start, end, strand)]} from the protein headers."""
    cds = defaultdict(list)
    n = 0
    with open(faa) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split("|")
            if len(parts) < 3:
                continue
            acc, contig, coord = parts[0], parts[1], parts[2]
            strand = coord[-1] if coord and coord[-1] in "+-" else "+"
            body = coord[:-1] if strand in "+-" else coord
            if "_" not in body:
                continue
            a, b = body.split("_", 1)
            try:
                cds[(acc, contig)].append((int(a), int(b), strand))
            except ValueError:
                continue
            n += 1
    for k in cds:
        cds[k].sort()
    return cds, n


def frame_class(orf, cds_list, slack=6):
    """'annotated' | 'intergenic' | 'alt_frame'"""
    s, e, st = orf["orf_start"], orf["orf_end"], orf["strand"]
    overlaps = False
    for (cs, ce, cst) in cds_list:
        if ce < s or cs > e:
            continue
        overlaps = True
        if cst != st:
            continue
        # same stop codon on the same strand = the same gene, possibly
        # called from a different start. Not an alternate frame.
        stop_orf = e if st == "+" else s
        stop_cds = ce if cst == "+" else cs
        if abs(stop_orf - stop_cds) <= slack:
            return "annotated"
        if abs(cs - s) <= slack and abs(ce - e) <= slack:
            return "annotated"
    return "alt_frame" if overlaps else "intergenic"


def composition_flags(aa):
    n = len(aa)
    if n == 0:
        return {"low_complexity": True, "gc_frame": True, "no_at_aa": True}
    c = Counter(aa)
    top1 = c.most_common(1)[0][1] / n
    top3 = sum(v for _k, v in c.most_common(3)) / n
    gc = sum(c[x] for x in GC_AA) / n
    at = sum(c[x] for x in AT_AA) / n
    return {
        "low_complexity": top1 > 0.30 or top3 > 0.55,
        "gc_frame": gc > 0.50,
        "no_at_aa": at < 0.08,
        "top1_frac": round(top1, 3),
        "gc_aa_frac": round(gc, 3),
        "at_aa_frac": round(at, 3),
    }


def architecture(aa, leader_frac=0.45):
    """Cys must be in the core, as in every characterised MNIO substrate."""
    n = len(aa)
    cut = max(1, int(round(n * leader_frac)))
    lead, core = aa[:cut], aa[cut:]
    lc, cc = lead.count("C"), core.count("C")
    pos = [i for i, ch in enumerate(core) if ch == "C"]
    dyad = any(pos[j + 1] - pos[j] <= 8 for j in range(len(pos) - 1))
    return {
        "cys_leader": lc, "cys_core": cc,
        "core_dyad": int(dyad),
        "arch_ok": cc >= 2 and lc <= cc and dyad,
    }


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", default="mnio")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--candidates", default=None)
    ap.add_argument("--proteins", default=None)
    ap.add_argument("--max-dist", type=int, default=5000,
                    help="max bp from the MNIO gene (operons are compact)")
    ap.add_argument("--min-len", type=int, default=20)
    ap.add_argument("--max-len", type=int, default=80)
    ap.add_argument("--keep-alt-frames", action="store_true",
                    help="do not drop ORFs that overlap an annotated CDS")
    args = ap.parse_args()

    cand = args.candidates or os.path.join(
        args.in_dir, "mnio_precursor_candidates.tsv")
    faa = args.proteins or os.path.join(args.in_dir, "region_proteins.faa")
    for p in (cand, faa):
        if not os.path.exists(p):
            raise SystemExit(f"ERROR: missing {p}")
    os.makedirs(args.out_dir, exist_ok=True)

    cds, n_cds = load_cds(faa)
    print(f"annotated CDS       : {n_cds:,} in {len(cds):,} contigs",
          flush=True)

    with open(cand, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    print(f"input candidates    : {len(rows):,}", flush=True)
    for r in rows:
        for k in ("orf_start", "orf_end", "len_aa", "dist_to_anchor",
                  "n_cys", "cys_dyad", "same_strand"):
            try:
                r[k] = int(float(r.get(k) or 0))
            except ValueError:
                r[k] = 0

    stats = Counter()
    kept = []
    for r in rows:
        stats["in"] += 1
        if r["dist_to_anchor"] > args.max_dist:
            stats["drop_distance"] += 1
            continue
        if not (args.min_len <= r["len_aa"] <= args.max_len):
            stats["drop_length"] += 1
            continue
        fc = frame_class(r, cds.get((r["accession"], r["contig"]), ()))
        r["frame_class"] = fc
        if fc == "alt_frame" and not args.keep_alt_frames:
            stats["drop_alt_frame"] += 1
            continue
        cf = composition_flags(r["aa"])
        r.update({k: v for k, v in cf.items() if not isinstance(v, bool)})
        if cf["low_complexity"]:
            stats["drop_low_complexity"] += 1
            continue
        if cf["gc_frame"]:
            stats["drop_gc_frame"] += 1
            continue
        if cf["no_at_aa"]:
            stats["drop_no_at_aa"] += 1
            continue
        ar = architecture(r["aa"])
        r.update({k: v for k, v in ar.items() if k != "arch_ok"})
        if not ar["arch_ok"]:
            stats["drop_architecture"] += 1
            continue
        kept.append(r)

    # nested ORFs: same stop codon on the same strand is the same ORF
    by_stop = defaultdict(list)
    for r in kept:
        stop = r["orf_end"] if r["strand"] == "+" else r["orf_start"]
        by_stop[(r["accession"], r["contig"], r["strand"], stop)].append(r)
    collapsed = []
    for grp in by_stop.values():
        grp.sort(key=lambda r: -r["len_aa"])
        collapsed.append(grp[0])
        stats["drop_nested"] += len(grp) - 1
    kept = collapsed

    kept.sort(key=lambda r: (-r["cys_core"], r["dist_to_anchor"],
                             abs(r["len_aa"] - 45)))

    print()
    print("ATTRITION")
    for k in ("in", "drop_distance", "drop_length", "drop_alt_frame",
              "drop_low_complexity", "drop_gc_frame", "drop_no_at_aa",
              "drop_architecture", "drop_nested"):
        print(f"  {k:<22}{stats.get(k, 0):>8,}")
    print(f"  {'SURVIVING':<22}{len(kept):>8,}")

    fcounts = Counter(r["frame_class"] for r in kept)
    print()
    print(f"  of survivors: annotated CDS {fcounts.get('annotated', 0):,}, "
          f"intergenic {fcounts.get('intergenic', 0):,}")
    accs = len({r["accession"] for r in kept})
    print(f"  spread over {accs:,} genomes")

    out_tsv = os.path.join(args.out_dir, "candidates.tsv")
    out_faa = os.path.join(args.out_dir, "candidates.faa")
    if kept:
        cols = [c for c in kept[0].keys()]
        with open(out_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(kept)
        with open(out_faa, "w") as fh:
            for i, r in enumerate(kept, 1):
                fh.write(f">mf{i:05d} {r['accession']}|{r['contig']} "
                         f"{r['frame_class']} d={r['dist_to_anchor']} "
                         f"cys_core={r['cys_core']}\n{r['aa']}\n")
        print()
        hdr = (f"{'accession':<18}{'len':>4}{'dist':>6}{'Cl':>3}{'Cc':>3}"
               f"  {'frame':<11}peptide")
        print(hdr)
        for r in kept[:25]:
            print(f"{r['accession']:<18}{r['len_aa']:>4}"
                  f"{r['dist_to_anchor']:>6}{r['cys_leader']:>3}"
                  f"{r['cys_core']:>3}  {r['frame_class']:<11}"
                  f"{r['aa'][:40]}")
        print()
        print(f"wrote {out_tsv}")
        print(f"      {out_faa}  ({len(kept)} sequences)")
    else:
        open(out_tsv, "w").write("")
        print()
        print("Nothing survived. That is a result, not a failure: it means")
        print("the Cys-dyad hits were all alternate frames or compositional")
        print("artefacts. Re-run with --keep-alt-frames to see how much of")
        print("the original list that single filter accounted for.")

    print()
    print("READ THE 'frame' COLUMN FIRST")
    print("  annotated   a real short gene beside an MNIO that antiSMASH")
    print("              annotated but did not call a precursor.")
    print("  intergenic  a short ORF gene calling skipped entirely. This")
    print("              is how real precursors get missed -- and also")
    print("              where spurious ORFs live. Conservation across")
    print("              genera is what separates the two, so cluster")
    print("              these before believing any of them.")


if __name__ == "__main__":
    main()
