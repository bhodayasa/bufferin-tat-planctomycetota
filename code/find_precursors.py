#!/usr/bin/env python3
"""find_precursors.py -- class-independent RiPP precursor search.

In 985 Planctomycetota genomes antiSMASH detected 869 RiPP clusters but
produced readable precursors for only about 4% of them, and 80% of the ones
it did find came from scanning unannotated ORFs. Precursor genes are short
and frequently intergenic, so standard gene calling drops them.

This searches every RiPP region again from scratch:
  1. locate RiPP regions from the antiSMASH JSONs already on disk
  2. take the region sequence plus flanks
  3. call every ORF in all six frames, not only annotated genes
  4. score each candidate on composition and architecture
  5. write FASTA and TSV for downstream clustering

Everything is read from as_runs/*/*.json.gz, whose records carry
seq['data'], so the contig sequence is already present.

Usage
-----
  # print the feature structure for one genome
  python3 find_precursors.py --runs as_runs --inspect

  python3 find_precursors.py --runs as_runs --out-dir precursors

  # wider search
  python3 find_precursors.py --runs as_runs --out-dir precursors \
      --min-aa 15 --max-aa 150 --flank 10000
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
import sys

# Bacterial translation table 11 (same codon-to-residue mapping as table 1 here)
CODONS = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L',
    'CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V',
    'GTA':'V','GTG':'V','TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P',
    'CCC':'P','CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'GCT':'A','GCC':'A','GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*',
    'TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N',
    'AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C',
    'TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G',
    'GGG':'G',
}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
START_CODONS = ("ATG", "GTG", "TTG")   # bacterial alternatives are common


def revcomp(s):
    return s.translate(COMP)[::-1]


def translate(nt):
    aa = []
    for i in range(0, len(nt) - 2, 3):
        aa.append(CODONS.get(nt[i:i+3].upper(), 'X'))
    return "".join(aa)


def contig_seq(rec):
    s = rec.get("seq")
    if isinstance(s, dict):
        d = s.get("data")
        return d if isinstance(d, str) else ""
    return s if isinstance(s, str) else ""


def find_orfs(seq, min_aa, max_aa):
    """Every ORF in six frames: start codon -> in-frame stop.

    Deliberately permissive. Precursor genes are short, often use GTG/TTG,
    and are the class of gene that Prodigal drops, so gene calling is not
    delegated here.
    """
    out = []
    L = len(seq)
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        up = s.upper()
        for frame in range(3):
            i = frame
            # walk codons, remembering candidate starts
            starts = []
            while i + 3 <= L:
                cod = up[i:i+3]
                if cod in START_CODONS:
                    starts.append(i)
                elif cod in ("TAA", "TAG", "TGA"):
                    for st in starts:
                        n_aa = (i - st) // 3
                        if min_aa <= n_aa <= max_aa:
                            nt = up[st:i+3]
                            prot = translate(nt)[:-1] if translate(nt).endswith('*') \
                                else translate(nt)
                            prot = prot.rstrip('*')
                            if prot and 'X' not in prot[:3]:
                                if strand == "+":
                                    a, b = st, i + 3
                                else:
                                    a, b = L - (i + 3), L - st
                                out.append({
                                    "strand": strand, "start": a, "end": b,
                                    "aa": prot, "len_aa": len(prot),
                                    "start_codon": cod,
                                })
                    starts = []
                i += 3
    return out


def frac(seq, chars):
    if not seq:
        return 0.0
    return sum(seq.count(c) for c in chars) / len(seq)


def score_precursor(aa):
    """Heuristic precursor score, class-independent.

    Built on features shared across RiPP classes rather than one class's
    motif: a short peptide, a polar/charged N-terminal leader, and a
    C-terminal core enriched in the residues that get modified
    (Ser/Thr/Cys for lanthipeptides and thiopeptides, Cys for sactipeptides,
    Gly-rich for lassopeptides).

    This is a RANKING aid, not a classifier. It has not been validated
    against a labelled precursor set -- treat the score as "worth looking
    at", never as evidence a peptide is real.
    """
    n = len(aa)
    if n == 0:
        return 0.0, {}
    split = max(1, int(n * 0.55))          # nominal leader/core boundary
    leader, core = aa[:split], aa[split:]

    f_stc_core = frac(core, "STC")
    f_c_core = frac(core, "C")
    f_charge_leader = frac(leader, "DEKR")
    f_g_core = frac(core, "G")
    f_hydro = frac(aa, "AVLIMFWY")

    s = 0.0
    # length: precursors cluster around 30-80 aa
    if 25 <= n <= 90:
        s += 2.0
    elif 20 <= n <= 120:
        s += 1.0
    # modifiable residues concentrated in the core
    s += 6.0 * f_stc_core
    s += 4.0 * f_c_core
    # leaders are typically charged/polar
    s += 2.0 * f_charge_leader
    # Gly-rich cores (lasso/graspetide-like)
    s += 1.5 * f_g_core
    # heavily hydrophobic peptides are usually membrane proteins, not precursors
    if f_hydro > 0.45:
        s -= 2.0
    # core should actually be enriched vs the leader
    if frac(core, "STC") > frac(leader, "STC") + 0.05:
        s += 1.0

    feats = {
        "f_STC_core": round(f_stc_core, 3),
        "f_C_core": round(f_c_core, 3),
        "f_charged_leader": round(f_charge_leader, 3),
        "f_G_core": round(f_g_core, 3),
        "f_hydrophobic": round(f_hydro, 3),
        "leader_len": len(leader),
        "core_len": len(core),
        "core_guess": core,
    }
    return round(s, 3), feats


def cds_intervals(rec):
    """Annotated CDS spans, used to flag ORFs the annotation missed."""
    spans = []
    for f in rec.get("features") or []:
        if not isinstance(f, dict):
            continue
        if f.get("type") != "CDS":
            continue
        loc = f.get("location")
        if not isinstance(loc, str):
            continue
        # Biopython style: "[1234:5678](+)"  (also handles joins loosely)
        for m in re.finditer(r"\[(<?\d+):(>?\d+)\]", loc):
            try:
                a = int(m.group(1).lstrip("<"))
                b = int(m.group(2).lstrip(">"))
                spans.append((a, b))
            except ValueError:
                pass
    spans.sort()
    return spans


def overlaps(spans, a, b, min_frac=0.5):
    """True if [a,b) is mostly covered by an annotated CDS."""
    length = max(1, b - a)
    best = 0
    for s, e in spans:
        if e <= a:
            continue
        if s >= b:
            break
        best = max(best, min(b, e) - max(a, s))
    return (best / length) >= min_frac


def cmd_inspect(args):
    f = sorted(glob.glob(os.path.join(args.runs, "*", "*.json.gz")))[0]
    d = json.load(gzip.open(f, "rt"))
    print("file:", f)
    for rec in d.get("records", []):
        if not rec.get("areas"):
            continue
        seq = contig_seq(rec)
        spans = cds_intervals(rec)
        print("record     :", rec.get("id"))
        print("contig len :", len(seq))
        print("areas      :", [(a.get('start'), a.get('end'),
                                a.get('products')) for a in rec['areas']])
        feats = rec.get("features") or []
        print("n features :", len(feats))
        types = {}
        for x in feats:
            if isinstance(x, dict):
                types[x.get("type")] = types.get(x.get("type"), 0) + 1
        print("feat types :", types)
        print("CDS spans parsed:", len(spans), spans[:4])
        if feats:
            ex = next((x for x in feats
                       if isinstance(x, dict) and x.get("type") == "CDS"), None)
            if ex:
                print("example CDS keys:", list(ex.keys()))
                print("  location:", ex.get("location"))
        break


def main():
    ap = argparse.ArgumentParser(
        description="Class-independent RiPP precursor search.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default="as_runs")
    ap.add_argument("--out-dir", default="precursors")
    ap.add_argument("--min-aa", type=int, default=20)
    ap.add_argument("--max-aa", type=int, default=120)
    ap.add_argument("--flank", type=int, default=8000,
                    help="bp added either side of a RiPP region (default 8000, "
                         "matching RiPPER's +/-8 kb window)")
    ap.add_argument("--min-score", type=float, default=0.0,
                    help="drop candidates scoring below this")
    ap.add_argument("--ripp-only", action="store_true", default=True,
                    help="search only RiPP-category regions (default)")
    ap.add_argument("--all-regions", dest="ripp_only", action="store_false")
    ap.add_argument("--limit", type=int, help="first N genomes (for testing)")
    ap.add_argument("--inspect", action="store_true")
    args = ap.parse_args()

    if args.inspect:
        cmd_inspect(args)
        return

    files = sorted(glob.glob(os.path.join(args.runs, "*", "*.json.gz")))
    if args.limit:
        files = files[:args.limit]
    if not files:
        sys.exit(f"No JSONs under {args.runs}")

    os.makedirs(args.out_dir, exist_ok=True)
    fa = open(os.path.join(args.out_dir, "candidates.faa"), "w")
    tsv_path = os.path.join(args.out_dir, "candidates.tsv")
    cols = ["cand_id", "accession", "contig", "contig_len", "region",
            "region_start", "region_end", "products", "window_start",
            "window_end", "orf_start", "orf_end", "strand", "start_codon",
            "len_aa", "score", "novel_orf", "dist_to_region",
            "f_STC_core", "f_C_core", "f_charged_leader", "f_G_core",
            "f_hydrophobic", "leader_len", "core_len", "core_guess",
            "aa", "family", "genus"]
    tf = open(tsv_path, "w", newline="")
    tw = csv.DictWriter(tf, fieldnames=cols, delimiter="\t",
                        extrasaction="ignore")
    tw.writeheader()

    n_gen = n_reg = n_cand = n_novel = 0
    cds_ok = 0
    for fi, path in enumerate(files, 1):
        acc = os.path.basename(os.path.dirname(path))
        try:
            d = json.load(gzip.open(path, "rt"))
        except Exception:
            continue
        n_gen += 1
        for rec in d.get("records", []):
            areas = rec.get("areas") or []
            if not areas:
                continue
            seq = contig_seq(rec)
            if not seq:
                continue
            spans = cds_intervals(rec)
            if spans:
                cds_ok += 1
            contig_id = rec.get("id", "")

            for ri, area in enumerate(areas, start=1):
                prods = area.get("products") or []
                pcs = area.get("protoclusters") or {}
                cats = {(v or {}).get("category", "")
                        for v in pcs.values() if isinstance(v, dict)}
                is_ripp = "RiPP" in cats or any(
                    "ripp" in str(p).lower() for p in prods)
                if args.ripp_only and not is_ripp:
                    continue
                n_reg += 1

                rs, re_ = area.get("start", 0), area.get("end", 0)
                ws = max(0, rs - args.flank)
                we = min(len(seq), re_ + args.flank)
                window = seq[ws:we]

                for orf in find_orfs(window, args.min_aa, args.max_aa):
                    gs = ws + orf["start"]
                    ge = ws + orf["end"]
                    sc, feats = score_precursor(orf["aa"])
                    if sc < args.min_score:
                        continue
                    novel = 0 if (spans and overlaps(spans, gs, ge)) else 1
                    n_cand += 1
                    n_novel += novel
                    cid = f"{acc}|{contig_id}|r{ri}|{gs}_{ge}{orf['strand']}"
                    dist = 0 if (gs >= rs and ge <= re_) else \
                        min(abs(gs - re_), abs(rs - ge))
                    row = {
                        "cand_id": cid, "accession": acc,
                        "contig": contig_id, "contig_len": len(seq),
                        "region": ri, "region_start": rs, "region_end": re_,
                        "products": ";".join(map(str, prods)),
                        "window_start": ws, "window_end": we,
                        "orf_start": gs, "orf_end": ge,
                        "strand": orf["strand"],
                        "start_codon": orf["start_codon"],
                        "len_aa": orf["len_aa"], "score": sc,
                        "novel_orf": novel, "dist_to_region": dist,
                        "aa": orf["aa"],
                    }
                    row.update(feats)
                    tw.writerow(row)
                    fa.write(f">{cid} score={sc} len={orf['len_aa']} "
                             f"novel={novel} products={';'.join(map(str,prods))}\n"
                             f"{orf['aa']}\n")
        if fi % 100 == 0:
            print(f"  {fi}/{len(files)} genomes, {n_cand:,} candidates",
                  flush=True)

    fa.close()
    tf.close()
    print(f"\ngenomes scanned   : {n_gen:,}")
    print(f"RiPP regions      : {n_reg:,}")
    print(f"candidate ORFs    : {n_cand:,}")
    print(f"  not in annotation: {n_novel:,} "
          f"({100*n_novel/max(n_cand,1):.1f}%)  <-- what gene calling missed")
    print(f"records with parsed CDS spans: {cds_ok:,}")
    if cds_ok == 0:
        print("  WARNING: no CDS features parsed, so novel_orf is unreliable.")
        print("  Run with --inspect and send me the feature structure.")
    print(f"\nwrote {os.path.join(args.out_dir,'candidates.faa')}")
    print(f"      {tsv_path}")
    print("\nNEXT: cluster candidates into families. A precursor family seen")
    print("in several genera is a real signal; a singleton is usually noise.")
    print("The score is a ranking heuristic, NOT validated -- do not treat")
    print("a high score as evidence the peptide exists.")


if __name__ == "__main__":
    main()
