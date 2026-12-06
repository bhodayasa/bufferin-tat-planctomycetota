#!/usr/bin/env python3
"""ripp_taxon_select.py -- choose a taxon to mine for RiPP clusters.

Takes the BGC Atlas v2 genomes.tsv.gz, or any genome table carrying quality
and lineage columns, and ranks candidate taxa.

Subcommands
-----------
  inspect    Print the header and sample rows, to confirm column names.
  qc         Filter genomes to MIMAG and CheckM2 quality thresholds.
  summarize  Group surviving genomes by taxonomic rank and rank the taxa.

Reads in chunks and never loads the whole table, so it runs in 8 GB of RAM.

Usage
-----
  python3 ripp_taxon_select.py inspect genomes.tsv.gz

  python3 ripp_taxon_select.py summarize genomes.tsv.gz \
      --rank family --min-completeness 90 --max-contamination 5 \
      --out candidates_family.csv

Column auto-detection can be overridden:

  python3 ripp_taxon_select.py summarize genomes.tsv.gz \
      --col-completeness checkm2_completeness \
      --col-contamination checkm2_contamination \
      --col-lineage gtdb_taxonomy \
      --col-bgc-count n_bgcs
"""
import argparse
import gzip
import io
import sys

import pandas as pd

# ---------- column auto-detection ----------
# Ordered by preference; first substring match on a lowercased header wins.
CANDIDATES = {
    "completeness":  ["checkm2_completeness", "completeness", "complete"],
    "contamination": ["checkm2_contamination", "contamination", "contam"],
    "lineage":       ["gtdb_taxonomy", "gtdb_lineage", "lineage", "taxonomy",
                      "classification", "taxon"],
    "bgc_count":     ["bgc_count", "n_bgcs", "num_bgcs", "bgcs", "n_bgc"],
    "quality":       ["mimag_quality", "mimag", "quality"],
    "genome_id":     ["genome_id", "genome", "accession", "assembly", "id"],
}

GTDB_PREFIXES = {
    "domain": "d__", "phylum": "p__", "class": "c__", "order": "o__",
    "family": "f__", "genus": "g__", "species": "s__",
}


def smart_open(path):
    """Open plain or gzipped text transparently."""
    if str(path).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8",
                                errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def detect_columns(header, overrides=None):
    """Map logical names -> real column names. Returns (mapping, unresolved)."""
    overrides = overrides or {}
    lower = {h.lower(): h for h in header}
    mapping, unresolved = {}, []

    for logical, pats in CANDIDATES.items():
        if overrides.get(logical):
            want = overrides[logical]
            if want not in header:
                sys.exit(f"ERROR: --col-{logical.replace('_','-')}='{want}' "
                         f"not in header. Available: {', '.join(header)}")
            mapping[logical] = want
            continue
        hit = None
        for pat in pats:                      # exact match first
            if pat in lower:
                hit = lower[pat]
                break
        if hit is None:                       # then substring
            for pat in pats:
                for low, orig in lower.items():
                    if pat in low:
                        hit = orig
                        break
                if hit:
                    break
        if hit:
            mapping[logical] = hit
        else:
            unresolved.append(logical)
    return mapping, unresolved


def cmd_inspect(args):
    """Print header and a few rows. Run this before anything else."""
    with smart_open(args.table) as fh:
        header_line = fh.readline().rstrip("\n")
        sep = "\t" if "\t" in header_line else ","
        header = header_line.split(sep)
        rows = [fh.readline().rstrip("\n").split(sep) for _ in range(args.n)]

    print(f"Delimiter : {'TAB' if sep == chr(9) else repr(sep)}")
    print(f"Columns   : {len(header)}\n")
    print("--- HEADER ---")
    for i, h in enumerate(header):
        print(f"  [{i:>3}] {h}")

    mapping, unresolved = detect_columns(header)
    print("\n--- AUTO-DETECTED ---")
    for logical in CANDIDATES:
        got = mapping.get(logical)
        print(f"  {logical:<14} -> {got if got else '** NOT FOUND **'}")
    if unresolved:
        print(f"\n  WARNING: could not resolve {unresolved}.")
        print("  Pass them explicitly, e.g. --col-lineage <real_name>")

    print(f"\n--- FIRST {args.n} ROWS (by detected column) ---")
    for r_i, row in enumerate(rows):
        if not row or row == [""]:
            continue
        print(f"\n  row {r_i}:")
        for logical, real in mapping.items():
            try:
                val = row[header.index(real)]
            except (ValueError, IndexError):
                val = "<missing>"
            if len(val) > 110:
                val = val[:107] + "..."
            print(f"    {logical:<14} = {val}")


def parse_rank(lineage, rank):
    """Pull one rank out of a GTDB-style lineage string.

    Handles 'd__Bacteria;p__Actinomycetota;...' and falls back to
    semicolon/comma position if prefixes are absent.
    """
    if not isinstance(lineage, str) or not lineage:
        return None
    prefix = GTDB_PREFIXES[rank]
    parts = [p.strip() for p in lineage.replace("|", ";").split(";")]

    for p in parts:
        if p.startswith(prefix):
            name = p[len(prefix):].strip()
            return name or None

    # No prefixes -> assume canonical ordering by position
    order = list(GTDB_PREFIXES)
    idx = order.index(rank)
    if idx < len(parts):
        name = parts[idx].strip()
        return name or None
    return None


def cmd_summarize(args):
    overrides = {
        "completeness": args.col_completeness,
        "contamination": args.col_contamination,
        "lineage": args.col_lineage,
        "bgc_count": args.col_bgc_count,
    }

    with smart_open(args.table) as fh:
        header_line = fh.readline().rstrip("\n")
    sep = "\t" if "\t" in header_line else ","
    header = header_line.split(sep)
    mapping, _ = detect_columns(header, overrides)

    for need in ("completeness", "contamination", "lineage"):
        if need not in mapping:
            sys.exit(f"ERROR: no '{need}' column found. Run `inspect` first, "
                     f"then pass --col-{need.replace('_','-')} explicitly.")

    c_comp, c_cont = mapping["completeness"], mapping["contamination"]
    c_lin = mapping["lineage"]
    c_bgc = mapping.get("bgc_count")

    usecols = [c for c in {c_comp, c_cont, c_lin, c_bgc} if c]
    dtypes = {c_lin: "string"}

    kept_frames = []
    n_total = n_kept = 0

    reader = pd.read_csv(
        smart_open(args.table), sep=sep, usecols=usecols, dtype=dtypes,
        chunksize=args.chunksize, low_memory=False,
    )
    for chunk in reader:
        n_total += len(chunk)
        comp = pd.to_numeric(chunk[c_comp], errors="coerce")
        cont = pd.to_numeric(chunk[c_cont], errors="coerce")
        # Tolerate completeness stored as a 0-1 fraction
        if comp.dropna().le(1.0).all() and comp.dropna().size:
            comp = comp * 100.0
        mask = comp.ge(args.min_completeness) & cont.le(args.max_contamination)
        sub = chunk.loc[mask, usecols].copy()
        if c_bgc:
            sub["_bgc"] = pd.to_numeric(sub[c_bgc], errors="coerce")
        sub["_taxon"] = sub[c_lin].map(lambda s: parse_rank(s, args.rank))
        sub = sub[sub["_taxon"].notna()]
        n_kept += len(sub)
        kept_frames.append(sub[["_taxon"] + (["_bgc"] if c_bgc else [])])

    if not kept_frames:
        sys.exit("No rows survived filtering. Loosen thresholds or check columns.")

    df = pd.concat(kept_frames, ignore_index=True)

    agg = {"n_genomes": ("_taxon", "size")}
    if c_bgc:
        agg.update(bgc_median=("_bgc", "median"),
                   bgc_mean=("_bgc", "mean"),
                   bgc_total=("_bgc", "sum"))
    out = df.groupby("_taxon").agg(**agg).reset_index()
    out = out.rename(columns={"_taxon": args.rank})
    out = out[out["n_genomes"] >= args.min_genomes]

    sort_cols = (["bgc_median", "n_genomes"] if c_bgc else ["n_genomes"])
    out = out.sort_values(sort_cols, ascending=False).reset_index(drop=True)

    print(f"Rows read        : {n_total:,}")
    print(f"Passed QC        : {n_kept:,}  "
          f"(completeness >= {args.min_completeness}, "
          f"contamination <= {args.max_contamination})")
    print(f"Taxa at rank '{args.rank}' with >= {args.min_genomes} genomes: "
          f"{len(out):,}\n")
    if c_bgc is None:
        print("NOTE: no BGC-count column found -- ranking by genome count only.\n")

    with pd.option_context("display.width", 140,
                           "display.max_columns", None,
                           "display.float_format", lambda v: f"{v:,.1f}"):
        print(out.head(args.top).to_string(index=True))

    if args.out:
        out.to_csv(args.out, index=False)
        print(f"\nWrote {len(out):,} rows -> {args.out}")

    print("\nNEXT: this ranks by data availability, NOT by novelty.")
    print("Before committing to a taxon, search the literature for")
    print("'<taxon> RiPP genome mining' -- if it's been mined, pick another.")


def main():
    ap = argparse.ArgumentParser(
        description="Pick a taxon to mine for novel RiPPs.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_i = sub.add_parser("inspect", help="print header + sample rows")
    p_i.add_argument("table")
    p_i.add_argument("-n", type=int, default=3, help="sample rows (default 3)")
    p_i.set_defaults(func=cmd_inspect)

    p_s = sub.add_parser("summarize", help="QC + rank candidate taxa")
    p_s.add_argument("table")
    p_s.add_argument("--rank", default="family", choices=list(GTDB_PREFIXES))
    p_s.add_argument("--min-completeness", type=float, default=90.0)
    p_s.add_argument("--max-contamination", type=float, default=5.0)
    p_s.add_argument("--min-genomes", type=int, default=20,
                     help="drop taxa with fewer than this many genomes")
    p_s.add_argument("--top", type=int, default=30)
    p_s.add_argument("--chunksize", type=int, default=200_000)
    p_s.add_argument("--out")
    p_s.add_argument("--col-completeness")
    p_s.add_argument("--col-contamination")
    p_s.add_argument("--col-lineage")
    p_s.add_argument("--col-bgc-count")
    p_s.set_defaults(func=cmd_summarize)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
