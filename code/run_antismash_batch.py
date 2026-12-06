#!/usr/bin/env python3
"""run_antismash_batch.py -- run antiSMASH over a GTDB genome set, resumably.

Sized for a laptop:
  * N genomes run concurrently, each antiSMASH getting a few CPUs
  * re-running skips genomes already finished
  * output is pruned by default to the gzipped JSON and the region
    GenBanks, with HTML, JavaScript and images deleted. Full output is
    about 20 MB per genome and pruned output 1-2 MB, which over 993
    genomes is the difference between 20 GB and about 2 GB.
  * the run aborts if free disk falls below a floor
  * failures are logged and the run continues

Usage
-----
  # show the plan without writing anything
  python3 run_antismash_batch.py --accessions main/accessions.txt \
      --genome-dir pilot/genomes --out-dir as_runs --dry-run

  # full run, detached so it survives closing the terminal
  nohup python3 run_antismash_batch.py --accessions main/accessions.txt \
      --genome-dir pilot/genomes --out-dir as_runs \
      --jobs 3 --cpus-each 2 > as_batch.log 2>&1 &

  # progress
  tail -f as_batch.log
  python3 run_antismash_batch.py --accessions main/accessions.txt \
      --genome-dir pilot/genomes --out-dir as_runs --status

Must be run with the antismash conda environment active.
"""
import argparse
import concurrent.futures as cf
import glob
import gzip
import json
import os
import shutil
import subprocess
import sys
import time

KEEP_SUFFIXES = (".json", ".gbk", ".gb", ".genbank")
MANIFEST = "manifest.tsv"
FAILLOG = "failures.tsv"


def human_bytes(n):
    for u in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or u == "TB":
            return f"{n:,.1f} {u}"
        n /= 1024


def free_bytes(path):
    st = os.statvfs(path)
    return st.f_bavail * st.f_frsize


def find_fasta(genome_dir, acc):
    """Locate the genomic FASTA for one accession."""
    pats = [
        os.path.join(genome_dir, acc, "*.fna"),
        os.path.join(genome_dir, acc, "*.fna.gz"),
        os.path.join(genome_dir, acc, "*.fasta"),
        os.path.join(genome_dir, acc, "**", "*.fna"),
    ]
    for p in pats:
        hits = sorted(glob.glob(p, recursive=True))
        if hits:
            return hits[0]
    return None


def is_done(out_dir, acc):
    """A genome counts as done if its pruned JSON (or raw JSON) exists."""
    d = os.path.join(out_dir, acc)
    if not os.path.isdir(d):
        return False
    if glob.glob(os.path.join(d, "*.json.gz")):
        return True
    if glob.glob(os.path.join(d, "*.json")):
        return True
    return False


def recompress_existing(out_dir):
    """Gzip any uncompressed kept files left by an earlier run."""
    n, freed = 0, 0
    for root, _, files in os.walk(out_dir):
        for fn in files:
            low = fn.lower()
            if not low.endswith(KEEP_SUFFIXES):
                continue
            fp = os.path.join(root, fn)
            try:
                with open(fp, "rb") as fi, gzip.open(fp + ".gz", "wb",
                                                     compresslevel=6) as fo:
                    shutil.copyfileobj(fi, fo)
                freed += os.path.getsize(fp) - os.path.getsize(fp + ".gz")
                os.remove(fp)
                n += 1
            except Exception:
                pass
    return n, freed


def prune_dir(d):
    """Keep JSON (gzipped) + region GenBanks. Delete everything else."""
    freed = 0
    for root, dirs, files in os.walk(d, topdown=False):
        for fn in files:
            fp = os.path.join(root, fn)
            low = fn.lower()
            keep = low.endswith(KEEP_SUFFIXES)
            # the big regions.js / *.js / html / svg / png are the bulk
            if keep:
                # Compress JSON *and* GenBank. Region .gbk files dominate the
                # pruned footprint (~10 MB/genome raw); text gzips ~4-5x.
                try:
                    with open(fp, "rb") as fi, gzip.open(fp + ".gz", "wb",
                                                         compresslevel=6) as fo:
                        shutil.copyfileobj(fi, fo)
                    freed += os.path.getsize(fp) - os.path.getsize(fp + ".gz")
                    os.remove(fp)
                except Exception:
                    pass
                continue
            try:
                freed += os.path.getsize(fp)
                os.remove(fp)
            except Exception:
                pass
        for dn in dirs:
            dp = os.path.join(root, dn)
            try:
                if not os.listdir(dp):
                    os.rmdir(dp)
            except Exception:
                pass
    return freed


def dir_size(d):
    tot = 0
    for root, _, files in os.walk(d):
        for fn in files:
            try:
                tot += os.path.getsize(os.path.join(root, fn))
            except Exception:
                pass
    return tot


def run_one(acc, fasta, out_dir, cpus_each, extra_flags, prune, timeout_s):
    """Run antiSMASH on a single genome. Returns a result dict."""
    d = os.path.join(out_dir, acc)
    t0 = time.time()
    cmd = [
        "antismash",
        "--taxon", "bacteria",
        "--genefinding-tool", "prodigal",
        "--cpus", str(cpus_each),
        "--output-dir", d,
        "--output-basename", acc,
    ] + extra_flags + [fasta]

    try:
        r = subprocess.run(cmd, capture_output=True, text=True,
                           timeout=timeout_s)
    except subprocess.TimeoutExpired:
        return {"acc": acc, "ok": False, "secs": time.time() - t0,
                "err": f"timeout after {timeout_s}s", "bytes": 0}

    if r.returncode != 0:
        tail = (r.stderr or r.stdout or "").strip().splitlines()
        return {"acc": acc, "ok": False, "secs": time.time() - t0,
                "err": " | ".join(tail[-3:])[:500], "bytes": 0}

    before = dir_size(d)
    if prune:
        prune_dir(d)
    after = dir_size(d)
    return {"acc": acc, "ok": True, "secs": time.time() - t0,
            "err": "", "bytes": after, "saved": before - after}


def cmd_status(args):
    accs = [l.strip() for l in open(args.accessions) if l.strip()]
    done = [a for a in accs if is_done(args.out_dir, a)]
    fails = {}
    fp = os.path.join(args.out_dir, FAILLOG)
    if os.path.exists(fp):
        for line in open(fp):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                fails[parts[0]] = parts[-1]
    size = dir_size(args.out_dir) if os.path.isdir(args.out_dir) else 0
    print(f"accessions : {len(accs):,}")
    print(f"done       : {len(done):,} ({100*len(done)/max(len(accs),1):.1f}%)")
    print(f"failed     : {len(fails):,}")
    print(f"remaining  : {len(accs) - len(done) - len(fails):,}")
    print(f"output size: {human_bytes(size)}")
    print(f"disk free  : {human_bytes(free_bytes(args.out_dir or '.'))}")
    if fails:
        print("\nlast few failures:")
        for a, e in list(fails.items())[-5:]:
            print(f"  {a}: {e[:160]}")


def main():
    ap = argparse.ArgumentParser(
        description="Batch antiSMASH over a genome set, resumably.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accessions", required=True,
                    help="accessions.txt from fetch_gtdb_taxon.py filter")
    ap.add_argument("--genome-dir", default="pilot/genomes",
                    help="dir holding <ACCESSION>/*.fna")
    ap.add_argument("--out-dir", default="as_runs")
    ap.add_argument("--jobs", type=int, default=3,
                    help="genomes in parallel (default 3; 8 GB RAM fits ~3)")
    ap.add_argument("--cpus-each", type=int, default=2,
                    help="--cpus passed to each antiSMASH (default 2)")
    ap.add_argument("--rre", action="store_true", default=True,
                    help="run RREFinder (default on; this is the RiPP handle)")
    ap.add_argument("--no-rre", dest="rre", action="store_false")
    ap.add_argument("--known-clusters", action="store_true", default=True,
                    help="--cb-knownclusters for novelty (default on)")
    ap.add_argument("--no-known-clusters", dest="known_clusters",
                    action="store_false")
    ap.add_argument("--no-prune", dest="prune", action="store_false",
                    default=True, help="keep full HTML output (needs ~20x disk)")
    ap.add_argument("--min-free-gb", type=float, default=3.0,
                    help="abort if free disk drops below this (default 3 GB)")
    ap.add_argument("--timeout", type=int, default=3600,
                    help="per-genome timeout in seconds (default 3600)")
    ap.add_argument("--limit", type=int, help="only process the first N pending")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--recompress", action="store_true",
                    help="gzip kept files from earlier runs, then exit")
    args = ap.parse_args()

    if args.recompress:
        n, freed = recompress_existing(args.out_dir)
        print(f"recompressed {n:,} files, reclaimed {human_bytes(freed)}")
        print(f"disk free now: {human_bytes(free_bytes(args.out_dir))}")
        return

    if args.status:
        cmd_status(args)
        return

    if shutil.which("antismash") is None:
        sys.exit("ERROR: `antismash` not on PATH. Run: conda activate antismash")

    accs = [l.strip() for l in open(args.accessions) if l.strip()]
    os.makedirs(args.out_dir, exist_ok=True)

    extra = []
    if args.rre:
        extra.append("--rre")
    if args.known_clusters:
        extra.append("--cb-knownclusters")

    # Build the work list, reporting anything missing on disk.
    pending, missing, already = [], [], 0
    for a in accs:
        if is_done(args.out_dir, a):
            already += 1
            continue
        f = find_fasta(args.genome_dir, a)
        if f is None:
            missing.append(a)
            continue
        pending.append((a, f))

    if args.limit:
        pending = pending[:args.limit]

    print(f"accessions      : {len(accs):,}")
    print(f"already done    : {already:,}")
    print(f"missing FASTA   : {len(missing):,}")
    print(f"to run          : {len(pending):,}")
    print(f"flags           : {' '.join(extra) if extra else '(none)'}")
    print(f"jobs x cpus     : {args.jobs} x {args.cpus_each}")
    print(f"prune output    : {args.prune}")
    print(f"disk free       : {human_bytes(free_bytes(args.out_dir))}")
    if missing[:5]:
        print(f"  e.g. missing: {', '.join(missing[:5])}")

    # Rough projection using the observed ~60s/genome baseline.
    if pending:
        per = 150 if extra else 60   # rre + knownclusters cost extra
        wall = len(pending) * per / max(args.jobs, 1)
        print(f"rough estimate  : ~{per}s/genome -> "
              f"~{wall/3600:.1f} h wall at {args.jobs} jobs")
        print(f"  (first few genomes will calibrate this properly)")

        # Project disk need from what completed runs actually cost.
        mp = os.path.join(args.out_dir, MANIFEST)
        sizes = []
        if os.path.exists(mp):
            for line in open(mp):
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 4 and parts[1] == "ok":
                    try:
                        sizes.append(int(parts[3]))
                    except ValueError:
                        pass
        if sizes:
            mean = sum(sizes) / len(sizes)
            need = mean * len(pending)
            have = free_bytes(args.out_dir)
            print(f"disk projection : {human_bytes(mean)}/genome observed "
                  f"-> {human_bytes(need)} needed, {human_bytes(have)} free")
            if need > have - args.min_free_gb * (1 << 30):
                print(f"  WARNING: that will hit the {args.min_free_gb} GB "
                      f"floor before finishing.")
                print(f"  Options: --recompress (gzip earlier output), "
                      f"free disk, or run in chunks with --limit.")

    if args.dry_run:
        print("\nDRY RUN -- nothing executed.")
        return
    if not pending:
        print("\nNothing to do.")
        return

    man = open(os.path.join(args.out_dir, MANIFEST), "a")
    fail = open(os.path.join(args.out_dir, FAILLOG), "a")
    n_ok = n_bad = 0
    times = []
    t_start = time.time()

    with cf.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = {}
        it = iter(pending)

        def submit_next():
            try:
                a, f = next(it)
            except StopIteration:
                return False
            futs[ex.submit(run_one, a, f, args.out_dir, args.cpus_each,
                           extra, args.prune, args.timeout)] = a
            return True

        for _ in range(args.jobs):
            if not submit_next():
                break

        while futs:
            done_set, _ = cf.wait(futs, return_when=cf.FIRST_COMPLETED)
            for fut in done_set:
                acc = futs.pop(fut)
                try:
                    res = fut.result()
                except Exception as e:
                    res = {"acc": acc, "ok": False, "secs": 0,
                           "err": f"driver error: {e}", "bytes": 0}

                if res["ok"]:
                    n_ok += 1
                    times.append(res["secs"])
                    man.write(f"{res['acc']}\tok\t{res['secs']:.1f}\t"
                              f"{res['bytes']}\n")
                    man.flush()
                else:
                    n_bad += 1
                    fail.write(f"{res['acc']}\tfail\t{res['secs']:.1f}\t"
                               f"{res['err']}\n")
                    fail.flush()

                n_tot = n_ok + n_bad
                avg = sum(times) / len(times) if times else 0
                left = len(pending) - n_tot
                eta = (left * avg / max(args.jobs, 1) / 3600) if avg else 0
                flag = "ok " if res["ok"] else "FAIL"
                print(f"[{n_tot}/{len(pending)}] {flag} {res['acc']} "
                      f"{res['secs']:.0f}s  avg={avg:.0f}s  "
                      f"eta={eta:.1f}h  free={human_bytes(free_bytes(args.out_dir))}",
                      flush=True)
                if not res["ok"]:
                    print(f"       -> {res['err'][:300]}", flush=True)

                # Disk guard: stop before filling the volume.
                if free_bytes(args.out_dir) < args.min_free_gb * (1 << 30):
                    print(f"\nABORTING: free disk below "
                          f"{args.min_free_gb} GB. Completed work is kept; "
                          f"free space and re-run to resume.", flush=True)
                    for f2 in futs:
                        f2.cancel()
                    futs.clear()
                    break

                submit_next()

    man.close()
    fail.close()
    el = time.time() - t_start
    print(f"\ndone: {n_ok:,} ok, {n_bad:,} failed, {el/3600:.2f} h wall")
    if times:
        print(f"mean per genome: {sum(times)/len(times):.0f}s")
    print(f"output: {human_bytes(dir_size(args.out_dir))} in {args.out_dir}")
    if n_bad:
        print(f"failures logged to {os.path.join(args.out_dir, FAILLOG)}")
    print("Re-run the same command to retry failures and finish any remainder.")


if __name__ == "__main__":
    main()
