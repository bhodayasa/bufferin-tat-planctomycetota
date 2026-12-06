#!/usr/bin/env python3
"""fetch_gtdb_taxon.py -- build a genome set for one GTDB taxon.

Step 1 of the mining pipeline. Avoids downloading the 179 GB GTDB
representative-genome archive: the 276 MB metadata table is filtered to an
accession list, and only those genomes are fetched from NCBI with the
datasets CLI.

Subcommands
-----------
  metadata  Download bac120_metadata_r232.tsv.gz. Resumable.
  header    Print the metadata column names and the detected mapping.
  filter    Stream the metadata, keep genomes matching taxon and quality,
            write accessions.txt and kept_genomes.tsv.
  download  Fetch genome FASTAs for the accession list, in batches.
            Resumable.

Usage
-----
  python3 fetch_gtdb_taxon.py metadata
  python3 fetch_gtdb_taxon.py header

  # one genome per genus first, which validates the pipeline cheaply
  python3 fetch_gtdb_taxon.py filter --one-per-genus --out-dir pilot
  python3 fetch_gtdb_taxon.py download --out-dir pilot

  # then the full set
  python3 fetch_gtdb_taxon.py filter --out-dir full
  python3 fetch_gtdb_taxon.py download --out-dir full

The download step requires the NCBI datasets CLI on PATH:
  conda install -c conda-forge ncbi-datasets-cli
"""
import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import urllib.request
import zipfile

GTDB_RELEASE = "232"
GTDB_BASE = (f"https://data.gtdb.ecogenomic.org/releases/"
             f"release{GTDB_RELEASE}/{GTDB_RELEASE}.0")
METADATA_URL = f"{GTDB_BASE}/bac120_metadata_r{GTDB_RELEASE}.tsv.gz"
METADATA_FILE = f"bac120_metadata_r{GTDB_RELEASE}.tsv.gz"

# GTDB column names drift between releases, so detect rather than hardcode.
COLSPEC = {
    "accession":    ["accession"],
    "taxonomy":     ["gtdb_taxonomy"],
    "completeness": ["checkm2_completeness", "checkm_completeness"],
    "contamination": ["checkm2_contamination", "checkm_contamination"],
    "representative": ["gtdb_representative"],
    "genome_size":  ["genome_size"],
    "category":     ["ncbi_genome_category"],
    "n50":          ["n50_contigs", "contig_n50", "n50_scaffolds", "n50"],
    "contigs":      ["contig_count", "total_contigs", "scaffold_count"],
    "longest":      ["longest_contig", "longest_scaffold"],
}

csv.field_size_limit(10 * 1024 * 1024)


def detect(header, overrides=None):
    overrides = overrides or {}
    lower = {h.lower(): h for h in header}
    out = {}
    for logical, cands in COLSPEC.items():
        if overrides.get(logical):
            out[logical] = overrides[logical]
            continue
        for c in cands:
            if c in lower:
                out[logical] = lower[c]
                break
    return out


def human(n):
    for u in ("B", "KB", "MB", "GB"):
        if n < 1024 or u == "GB":
            return f"{n:,.1f} {u}"
        n /= 1024


# ---------- metadata ----------
def cmd_metadata(args):
    dest = args.file
    if os.path.exists(dest) and not args.force:
        print(f"{dest} already present ({human(os.path.getsize(dest))}). "
              f"Use --force to re-download.")
        return
    print(f"Downloading {METADATA_URL}\n  -> {dest}  (~276 MB)")
    tmp = dest + ".part"
    try:
        with urllib.request.urlopen(METADATA_URL, timeout=120) as r, \
                open(tmp, "wb") as f:
            total = int(r.headers.get("Content-Length") or 0)
            done = 0
            while True:
                buf = r.read(1 << 20)
                if not buf:
                    break
                f.write(buf)
                done += len(buf)
                if total:
                    pct = 100 * done / total
                    print(f"\r  {human(done)} / {human(total)} ({pct:5.1f}%)",
                          end="", flush=True)
        print()
    except Exception as e:
        sys.exit(f"\nDownload failed: {e}\n"
                 f"You can fetch it manually:\n  curl -O {METADATA_URL}")
    os.replace(tmp, dest)
    print(f"Done: {dest} ({human(os.path.getsize(dest))})")


# ---------- header ----------
def cmd_header(args):
    with gzip.open(args.file, "rt", encoding="utf-8", errors="replace") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    print(f"Columns: {len(header)}\n")
    mapping = detect(header)
    print("--- DETECTED ---")
    for logical in COLSPEC:
        got = mapping.get(logical)
        print(f"  {logical:<15} -> {got if got else '** NOT FOUND **'}")
    missing = [k for k in ("accession", "taxonomy", "completeness",
                           "contamination") if k not in mapping]
    if missing:
        print(f"\n  WARNING: required columns missing: {missing}")
        print("  Pass e.g. --col-completeness <name> to filter.")
    if args.all:
        print("\n--- ALL COLUMNS ---")
        for i, h in enumerate(header):
            print(f"  [{i:>3}] {h}")


# ---------- filter ----------
def strip_prefix(acc):
    """GTDB writes 'RS_GCF_000018105.1' / 'GB_GCA_002401445.1'."""
    for p in ("RS_", "GB_"):
        if acc.startswith(p):
            return acc[len(p):]
    return acc


def rank_from_taxonomy(tax, prefix):
    for part in tax.split(";"):
        part = part.strip()
        if part.startswith(prefix):
            v = part[len(prefix):].strip()
            return v or None
    return None


def cmd_filter(args):
    os.makedirs(args.out_dir, exist_ok=True)
    overrides = {
        "completeness": args.col_completeness,
        "contamination": args.col_contamination,
        "taxonomy": args.col_taxonomy,
    }

    want = f"p__{args.taxon}" if not args.taxon.startswith(("d__", "p__",
                                                            "c__", "o__",
                                                            "f__", "g__")) \
        else args.taxon

    kept, seen_genus, n_rows, n_taxon = [], {}, 0, 0

    with gzip.open(args.file, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        m = detect(header, overrides)
        for need in ("accession", "taxonomy", "completeness", "contamination"):
            if need not in m:
                sys.exit(f"ERROR: column for '{need}' not found. "
                         f"Run `header --all` and pass it explicitly.")
        idx = {k: header.index(v) for k, v in m.items()}

        for row in reader:
            n_rows += 1
            if n_rows % 100_000 == 0:
                print(f"\r  scanned {n_rows:,} rows, kept {len(kept):,}",
                      end="", flush=True)
            try:
                tax = row[idx["taxonomy"]]
            except IndexError:
                continue
            if want not in tax:
                continue
            n_taxon += 1

            if args.reps_only and "representative" in idx:
                if row[idx["representative"]].strip().lower() not in ("t", "true"):
                    continue
            try:
                comp = float(row[idx["completeness"]])
                cont = float(row[idx["contamination"]])
            except (ValueError, IndexError):
                continue
            if comp < args.min_completeness or cont > args.max_contamination:
                continue

            if args.one_per_genus:
                g = rank_from_taxonomy(tax, "g__") or "<unclassified>"
                if g in seen_genus:
                    # keep the more complete representative of this genus
                    if comp <= seen_genus[g][0]:
                        continue
                seen_genus[g] = (comp, len(kept))

            def num(key):
                if key not in idx:
                    return None
                try:
                    return float(row[idx[key]])
                except (ValueError, IndexError):
                    return None

            n50 = num("n50")
            ncontig = num("contigs")

            # Assembly-contiguity gates. A fragmented assembly splits BGCs
            # across contigs: that causes both missed clusters and, worse,
            # partial clusters that masquerade as novel families.
            if args.min_n50 and (n50 is None or n50 < args.min_n50):
                continue
            if args.max_contigs and (ncontig is None or ncontig > args.max_contigs):
                continue

            acc = strip_prefix(row[idx["accession"]].strip())
            gsize = row[idx["genome_size"]] if "genome_size" in idx else ""
            cat = row[idx["category"]] if "category" in idx else ""
            kept.append({
                "accession": acc, "gtdb_taxonomy": tax,
                "completeness": comp, "contamination": cont,
                "genome_size": gsize, "ncbi_genome_category": cat,
                "n50": n50 if n50 is not None else "",
                "contig_count": ncontig if ncontig is not None else "",
                "is_mag": "metagenome" in cat.lower(),
                "genus": rank_from_taxonomy(tax, "g__") or "",
                "family": rank_from_taxonomy(tax, "f__") or "",
            })
    print()

    if args.one_per_genus:
        best = {}
        for rec in kept:
            g = rec["genus"] or "<unclassified>"
            if g not in best or rec["completeness"] > best[g]["completeness"]:
                best[g] = rec
        kept = sorted(best.values(), key=lambda r: -r["completeness"])

    kept.sort(key=lambda r: (-r["completeness"], r["accession"]))
    if args.limit:
        kept = kept[:args.limit]

    acc_path = os.path.join(args.out_dir, "accessions.txt")
    tsv_path = os.path.join(args.out_dir, "kept_genomes.tsv")
    with open(acc_path, "w") as f:
        f.write("\n".join(r["accession"] for r in kept) + "\n")
    with open(tsv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(kept[0].keys()) if kept else
                           ["accession"], delimiter="\t")
        w.writeheader()
        w.writerows(kept)

    mags = sum(1 for r in kept if "metagenome" in r["ncbi_genome_category"].lower())
    fams = len({r["family"] for r in kept if r["family"]})
    gens = len({r["genus"] for r in kept if r["genus"]})
    sizes = [int(r["genome_size"]) for r in kept
             if str(r["genome_size"]).isdigit()]

    print(f"\nRows scanned      : {n_rows:,}")
    print(f"Matched {want:<17}: {n_taxon:,}")
    print(f"Kept after filters: {len(kept):,}"
          f"  (completeness >= {args.min_completeness},"
          f" contamination <= {args.max_contamination}"
          f"{', reps only' if args.reps_only else ''}"
          f"{', one per genus' if args.one_per_genus else ''})")
    print(f"  families        : {fams:,}")
    print(f"  genera          : {gens:,}")
    magpct = 100 * mags / max(len(kept), 1)
    print(f"  MAG-derived     : {mags:,} ({magpct:.0f}%)")
    if magpct >= 80:
        print(f"    ^ mostly metagenome-assembled. Completeness does NOT")
        print(f"      imply contiguity -- see the contiguity block below.")
    if sizes:
        est = sum(sizes)
        print(f"  mean genome size: {sum(sizes)/len(sizes)/1e6:.2f} Mb")
        print(f"  est. download   : ~{est/1e9:.1f} GB uncompressed "
              f"(~{est/1e9/3:.1f} GB gzipped)")
    def pct(vals, q):
        if not vals:
            return None
        vals = sorted(vals)
        return vals[min(len(vals) - 1, int(q * len(vals)))]

    n50s = [r["n50"] for r in kept if isinstance(r["n50"], float)]
    ncs = [r["contig_count"] for r in kept if isinstance(r["contig_count"], float)]

    if n50s or ncs:
        print("\n--- ASSEMBLY CONTIGUITY (pick thresholds from this) ---")
        if n50s:
            print(f"  contig N50   p10={pct(n50s,.10):>12,.0f}  "
                  f"p50={pct(n50s,.50):>12,.0f}  p90={pct(n50s,.90):>12,.0f}")
        if ncs:
            print(f"  contig count p10={pct(ncs,.10):>12,.0f}  "
                  f"p50={pct(ncs,.50):>12,.0f}  p90={pct(ncs,.90):>12,.0f}")
        if n50s:
            for t in (10_000, 20_000, 50_000, 100_000):
                n = sum(1 for v in n50s if v >= t)
                print(f"    N50 >= {t:>7,}: {n:>6,} genomes "
                      f"({100*n/len(n50s):>5.1f}%)")
        print("  A fragmented assembly splits BGCs across contigs, which both")
        print("  hides real clusters and makes partial ones look novel.")
    else:
        print("\nNOTE: no N50/contig-count columns detected -- run "
              "`header --all` and pass them, or contiguity is unfiltered.")

    print(f"\nWrote {acc_path}")
    print(f"Wrote {tsv_path}")
    if not args.one_per_genus and len(kept) > 1500:
        print("\nNOTE: that is a lot of genomes for a laptop pipeline run.")
        print("Validate on a pilot set first:  --one-per-genus --out-dir pilot")


# ---------- download ----------
def cmd_download(args):
    acc_path = os.path.join(args.out_dir, "accessions.txt")
    if not os.path.exists(acc_path):
        sys.exit(f"ERROR: {acc_path} not found. Run `filter` first.")
    if shutil.which("datasets") is None:
        sys.exit("ERROR: NCBI `datasets` CLI not on PATH.\n"
                 "  conda install -c conda-forge ncbi-datasets-cli\n"
                 "or see https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/")

    with open(acc_path) as f:
        accs = [l.strip() for l in f if l.strip()]
    gdir = os.path.join(args.out_dir, "genomes")
    os.makedirs(gdir, exist_ok=True)

    have = {d for d in os.listdir(gdir)
            if os.path.isdir(os.path.join(gdir, d))}
    todo = [a for a in accs if a not in have]
    print(f"{len(accs):,} accessions, {len(have):,} already present, "
          f"{len(todo):,} to fetch (batch size {args.batch_size}).")

    for i in range(0, len(todo), args.batch_size):
        batch = todo[i:i + args.batch_size]
        bno = i // args.batch_size + 1
        nb = (len(todo) + args.batch_size - 1) // args.batch_size
        blist = os.path.join(args.out_dir, f".batch_{bno}.txt")
        zpath = os.path.join(args.out_dir, f".batch_{bno}.zip")
        with open(blist, "w") as f:
            f.write("\n".join(batch) + "\n")

        print(f"\n[batch {bno}/{nb}] {len(batch)} genomes ...")
        cmd = ["datasets", "download", "genome", "accession",
               "--inputfile", blist, "--include", "genome",
               "--no-progressbar", "--filename", zpath]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"  datasets failed (rc={r.returncode}):")
            print("  " + (r.stderr or r.stdout).strip()[:600])
            if args.stop_on_error:
                sys.exit("Stopping. Re-run to resume.")
            continue

        try:
            with zipfile.ZipFile(zpath) as z:
                members = [n for n in z.namelist()
                           if n.endswith((".fna", ".fna.gz"))]
                for n in members:
                    # ncbi_dataset/data/<ACC>/<file>.fna
                    parts = n.split("/")
                    acc = parts[2] if len(parts) > 3 else "unknown"
                    tgt = os.path.join(gdir, acc)
                    os.makedirs(tgt, exist_ok=True)
                    with z.open(n) as src, \
                            open(os.path.join(tgt, os.path.basename(n)), "wb") as dst:
                        shutil.copyfileobj(src, dst)
            print(f"  extracted {len(members)} FASTA files")
        except Exception as e:
            print(f"  extraction failed: {e}")
        finally:
            for p in (blist, zpath):
                if os.path.exists(p):
                    os.remove(p)

    got = len([d for d in os.listdir(gdir)
               if os.path.isdir(os.path.join(gdir, d))])
    print(f"\nGenome dirs in {gdir}: {got:,} / {len(accs):,}")
    if got < len(accs):
        print("Re-run `download` to retry the missing ones (it resumes).")


def main():
    ap = argparse.ArgumentParser(
        description="Build a GTDB genome set for one taxon.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--file", default=METADATA_FILE,
                    help=f"GTDB metadata path (default {METADATA_FILE})")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("metadata", help="download GTDB metadata")
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=cmd_metadata)

    p = sub.add_parser("header", help="show metadata columns")
    p.add_argument("--all", action="store_true", help="list every column")
    p.set_defaults(func=cmd_header)

    p = sub.add_parser("filter", help="filter to taxon + quality")
    p.add_argument("--taxon", default="Planctomycetota",
                   help="phylum name, or a prefixed rank like g__Gemmata")
    p.add_argument("--min-completeness", type=float, default=90.0)
    p.add_argument("--max-contamination", type=float, default=5.0)
    p.add_argument("--reps-only", action="store_true",
                   help="GTDB species representatives only")
    p.add_argument("--one-per-genus", action="store_true",
                   help="pilot mode: best genome per genus")
    p.add_argument("--limit", type=int)
    p.add_argument("--min-n50", type=float, default=0,
                   help="minimum contig N50 in bp (0 = off). Fragmented "
                        "assemblies split BGCs and fake novelty.")
    p.add_argument("--max-contigs", type=float, default=0,
                   help="maximum contig count (0 = off)")
    p.add_argument("--out-dir", default="planctomycetota")
    p.add_argument("--col-completeness")
    p.add_argument("--col-contamination")
    p.add_argument("--col-taxonomy")
    p.set_defaults(func=cmd_filter)

    p = sub.add_parser("download", help="fetch FASTAs from NCBI")
    p.add_argument("--out-dir", default="planctomycetota")
    p.add_argument("--batch-size", type=int, default=300)
    p.add_argument("--stop-on-error", action="store_true")
    p.set_defaults(func=cmd_download)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
