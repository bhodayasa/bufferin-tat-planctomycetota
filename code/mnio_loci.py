#!/usr/bin/env python3
"""mnio_loci.py -- find precursor peptides in MNIO (DUF692) RiPP loci.

Triage found six families hitting Pfam DUF692 and eight hitting PqqD.
Neither is a precursor: DUF692/MNIO is a tailoring enzyme and PqqD is the
RiPP recognition element, also an enzyme component.

They are still informative. Characterised MNIO-RiPP operons (mbn, tgl, chr,
mov) share four parts: a short precursor peptide, one or more MNIO enzymes, a
recognition element and a transporter. antiSMASH detects the enzymes and has
no module that predicts the peptide, so every MNIO locus is a position where
a precursor is expected and where nothing reports one. That is a specific
target: find the short ORF beside the MNIO, check that it recurs across
genera, and check that it carries the cysteines every characterised MNIO
modifies.

Method
------
1. Pull every CDS translation out of the antiSMASH region GenBanks.
2. Extract the marker profiles (DUF692, PqqD, Peptidase_C39, DUF1772, YcaO)
   directly from Pfam-A.hmm, with no download and no hmmfetch index.
3. Locate those markers with hmmsearch.
4. For each MNIO locus, list the nearby short candidate ORFs with their
   cysteine content and distance to the enzyme.

Writes a locus table and a ranked precursor-candidate table. Offline
throughout.

Usage
-----
  python3 mnio_loci.py --runs as_runs \
      --candidates precursors/candidates.tsv --out-dir mnio

  # reuse the slow steps
  python3 mnio_loci.py --runs as_runs \
      --candidates precursors/candidates.tsv --out-dir mnio \
      --proteins mnio/region_proteins.faa --tbl mnio/markers.domtbl
"""
import argparse
import csv
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict

csv.field_size_limit(1 << 24)

DEFAULT_MARKERS = ["DUF692", "PqqD", "Peptidase_C39", "DUF1772", "YcaO"]
# Markers that mark a locus as worth opening. The others are context.
ANCHORS = {"DUF692"}

LOC_RE = re.compile(r"(\d+)\s*\.\.\s*(\d+)")


def die(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


# ---------- GenBank CDS extraction ----------

def parse_gbk_cds(path):
    """Yield (contig, start, end, strand, locus_tag, product, translation).

    A deliberately small GenBank reader: it only needs CDS location,
    locus_tag, product and translation, so it does not depend on
    Biopython being importable in the environment it runs from.
    """
    op = gzip.open if path.endswith(".gz") else open
    contig = os.path.basename(path)
    in_cds = False
    loc = ""
    locus = product = ""
    trans_parts = []
    in_trans = False

    def flush():
        if not trans_parts:
            return None
        m = LOC_RE.search(loc)
        if not m:
            return None
        s, e = int(m.group(1)), int(m.group(2))
        strand = "-" if "complement" in loc else "+"
        aa = "".join(trans_parts).replace(" ", "").replace('"', "")
        return (contig, s, e, strand, locus, product, aa)

    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("VERSION") or line.startswith("ACCESSION"):
                parts = line.split()
                if len(parts) > 1 and parts[1] not in (".",):
                    contig = parts[1]
                continue
            if line.startswith("     CDS "):
                rec = flush() if in_cds else None
                if rec:
                    yield rec
                in_cds, in_trans = True, False
                loc = line[21:].strip()
                locus = product = ""
                trans_parts = []
                continue
            if in_cds and line[:21].strip() == "" and not line.startswith("     "):
                pass
            if in_cds and re.match(r"^\s{5}\S", line):
                # a new feature of another type ends the CDS block
                rec = flush()
                if rec:
                    yield rec
                in_cds, in_trans = False, False
                trans_parts = []
                continue
            if not in_cds:
                continue
            st = line.strip()
            if in_trans:
                trans_parts.append(st.rstrip('"'))
                if st.endswith('"'):
                    in_trans = False
                continue
            if st.startswith("/translation="):
                val = st[len("/translation="):].lstrip('"')
                trans_parts.append(val.rstrip('"'))
                in_trans = not st.rstrip().endswith('"') or st.rstrip() == \
                    '/translation="'
                if st.count('"') >= 2:
                    in_trans = False
                continue
            if st.startswith("/locus_tag="):
                locus = st.split("=", 1)[1].strip('"')
                continue
            if st.startswith("/product="):
                product = st.split("=", 1)[1].strip('"')
                continue
            if not st.startswith("/") and loc and not trans_parts \
                    and not locus and not product:
                loc += st
    rec = flush() if in_cds else None
    if rec:
        yield rec


def extract_proteins(runs, out_faa):
    files = sorted(glob.glob(os.path.join(runs, "*", "*.region*.gbk*")))
    if not files:
        files = sorted(glob.glob(os.path.join(runs, "*", "*.gbk*")))
    if not files:
        die(f"no region GenBank files under {runs}")
    print(f"region GenBanks     : {len(files):,}", flush=True)
    n = 0
    seen = set()
    with open(out_faa, "w") as fh:
        for i, p in enumerate(files, 1):
            acc = os.path.basename(os.path.dirname(p))
            try:
                for contig, s, e, strand, locus, product, aa in parse_gbk_cds(p):
                    if len(aa) < 30:
                        continue
                    key = (acc, contig, s, e, strand)
                    if key in seen:
                        continue
                    seen.add(key)
                    name = f"{acc}|{contig}|{s}_{e}{strand}|{locus or '-'}"
                    fh.write(f">{name}\n{aa}\n")
                    n += 1
            except Exception as exc:
                print(f"  warn: {os.path.basename(p)}: {exc}", flush=True)
            if i % 200 == 0:
                print(f"  {i}/{len(files)} regions, {n:,} proteins",
                      flush=True)
    print(f"proteins extracted  : {n:,} -> {out_faa}", flush=True)
    return n


# ---------- Pfam profile grab ----------

def find_pfam(db_dir=None):
    cands = []
    if db_dir:
        cands.append(db_dir)
    else:
        try:
            out = subprocess.run(
                [sys.executable, "-c",
                 "import antismash,os;print(os.path.dirname(antismash.__file__))"],
                capture_output=True, text=True, timeout=120)
            pkg = out.stdout.strip()
            if pkg:
                cands.append(os.path.join(pkg, "databases"))
        except Exception:
            pass
        p = os.environ.get("CONDA_PREFIX")
        if p:
            cands += glob.glob(os.path.join(
                p, "lib", "python*", "site-packages", "antismash", "databases"))
        cands.append(os.path.expanduser("~/.antismash/databases"))
    for c in cands:
        hits = glob.glob(os.path.join(c, "pfam", "*", "Pfam-A.hmm"))
        hits += glob.glob(os.path.join(c, "pfam", "Pfam-A.hmm"))
        if hits:
            return hits[0]
    die("could not find Pfam-A.hmm; pass --db-dir")


def extract_profiles(pfam_hmm, names, out_hmm):
    """Stream Pfam-A.hmm and copy out only the wanted profiles."""
    want = set(names)
    found = set()
    buf = []
    name = None
    with open(pfam_hmm, "r", errors="replace") as fh, \
            open(out_hmm, "w") as out:
        for line in fh:
            buf.append(line)
            if line.startswith("NAME "):
                name = line.split(None, 1)[1].strip()
            elif line.startswith("//"):
                if name in want:
                    out.writelines(buf)
                    found.add(name)
                buf, name = [], None
                if found == want:
                    break
    missing = want - found
    print(f"profiles extracted  : {', '.join(sorted(found)) or 'none'}",
          flush=True)
    if missing:
        print(f"  not in Pfam-A     : {', '.join(sorted(missing))}",
              flush=True)
    return found


def run_hmmsearch(hmm, faa, domtbl, threads, log):
    if not shutil.which("hmmsearch"):
        die("hmmsearch not on PATH -- activate the antismash env")
    cmd = ["hmmsearch", "--domtblout", domtbl, "--cut_ga",
           "--cpu", str(threads), "-o", os.devnull, hmm, faa]
    print("  $ " + " ".join(cmd[:5]) + " ...", flush=True)
    with open(log, "a") as lf:
        lf.write("$ " + " ".join(cmd) + "\n")
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    if rc.returncode != 0:
        # --cut_ga needs GA lines; retry with an E-value if they are absent
        print("  --cut_ga failed, retrying with -E 1e-5", flush=True)
        cmd = ["hmmsearch", "--domtblout", domtbl, "-E", "1e-5",
               "--cpu", str(threads), "-o", os.devnull, hmm, faa]
        with open(log, "a") as lf:
            rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
        if rc.returncode != 0:
            die("hmmsearch failed; see the log")
    return domtbl


def parse_markers(domtbl):
    """Return {(acc, contig): [ (start, end, strand, marker, evalue) ]}."""
    loci = defaultdict(list)
    if not os.path.exists(domtbl):
        return loci
    best = {}
    with open(domtbl) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split(None, 22)
            if len(f) < 14:
                continue
            # hmmsearch domtblout: target=sequence, query=profile
            tname, qname = f[0], f[3]
            try:
                ev = float(f[6])
                score = float(f[7])
            except ValueError:
                continue
            k = (tname, qname)
            if k not in best or score > best[k][1]:
                best[k] = (ev, score)
    for (tname, marker), (ev, _score) in best.items():
        parts = tname.split("|")
        if len(parts) < 3:
            continue
        acc, contig, coord = parts[0], parts[1], parts[2]
        m = re.match(r"(\d+)_(\d+)([+-])", coord)
        if not m:
            continue
        loci[(acc, contig)].append((int(m.group(1)), int(m.group(2)),
                                    m.group(3), marker, ev))
    return loci


# ---------- candidates ----------

def load_candidates(path, wanted_keys):
    """Short ORFs, grouped by (accession, contig), for the wanted keys only."""
    by_loc = defaultdict(list)
    with open(path, newline="") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        header = next(rdr)
        ix = {c: i for i, c in enumerate(header)}
        need = ("accession", "contig", "orf_start", "orf_end", "strand",
                "len_aa", "aa", "novel_orf", "products", "region")
        for c in need:
            if c not in ix:
                die(f"{path} has no column '{c}'")
        for row in rdr:
            try:
                key = (row[ix["accession"]], row[ix["contig"]])
            except IndexError:
                continue
            if key not in wanted_keys:
                continue
            try:
                by_loc[key].append({
                    "start": int(row[ix["orf_start"]]),
                    "end": int(row[ix["orf_end"]]),
                    "strand": row[ix["strand"]],
                    "len_aa": int(row[ix["len_aa"]]),
                    "aa": row[ix["aa"]],
                    "novel": row[ix["novel_orf"]],
                    "products": row[ix["products"]],
                    "region": row[ix["region"]],
                })
            except (ValueError, IndexError):
                continue
    return by_loc


def cys_features(aa):
    pos = [i for i, c in enumerate(aa) if c == "C"]
    dyad = any(pos[j + 1] - pos[j] <= 8 for j in range(len(pos) - 1))
    return len(pos), dyad


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default="as_runs")
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--db-dir", default=None)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--markers", default=",".join(DEFAULT_MARKERS))
    ap.add_argument("--anchor", default="DUF692",
                    help="marker that defines a locus of interest")
    ap.add_argument("--window", type=int, default=10000,
                    help="bp either side of the anchor to search for ORFs")
    ap.add_argument("--max-len", type=int, default=90,
                    help="longest ORF to call a precursor candidate")
    ap.add_argument("--min-len", type=int, default=15)
    ap.add_argument("--proteins", default=None, help="reuse extracted faa")
    ap.add_argument("--tbl", default=None, help="reuse hmmsearch domtblout")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    log = os.path.join(args.out_dir, "mnio.log")
    open(log, "w").close()

    faa = args.proteins or os.path.join(args.out_dir, "region_proteins.faa")
    if args.proteins:
        print(f"using proteins      : {faa}", flush=True)
    else:
        extract_proteins(args.runs, faa)

    domtbl = args.tbl
    if domtbl:
        print(f"using hmm hits      : {domtbl}", flush=True)
    else:
        pfam = find_pfam(args.db_dir)
        print(f"Pfam-A              : {pfam}", flush=True)
        markers = [m.strip() for m in args.markers.split(",") if m.strip()]
        mhmm = os.path.join(args.out_dir, "markers.hmm")
        got = extract_profiles(pfam, markers, mhmm)
        if not got:
            die("none of the marker profiles were found in Pfam-A.hmm")
        domtbl = os.path.join(args.out_dir, "markers.domtbl")
        run_hmmsearch(mhmm, faa, domtbl, args.threads, log)

    loci = parse_markers(domtbl)
    anchor = args.anchor
    anchored = {k: v for k, v in loci.items()
                if any(mark[3] == anchor for mark in v)}
    tot_marks = sum(len(v) for v in loci.values())
    print(f"marker hits         : {tot_marks:,} in "
          f"{len(loci):,} contigs", flush=True)
    print(f"{anchor} loci       : {len(anchored):,} contigs", flush=True)
    if not anchored:
        print()
        print(f"No {anchor} hit any region protein. Either the marker is")
        print("absent from these genomes or --cut_ga was too strict. Check")
        print(f"{domtbl} before concluding anything.")
        return

    cands = load_candidates(args.candidates, set(anchored.keys()))

    loc_rows, pc_rows = [], []
    for (acc, contig), marks in sorted(anchored.items()):
        anchors = [m for m in marks if m[3] == anchor]
        others = sorted({m[3] for m in marks} - {anchor})
        for (a_s, a_e, a_strand, _m, a_ev) in anchors:
            lo, hi = a_s - args.window, a_e + args.window
            near = [c for c in cands.get((acc, contig), [])
                    if c["end"] >= lo and c["start"] <= hi]
            # drop ORFs that are just fragments of the enzyme itself
            near = [c for c in near
                    if not (c["start"] >= a_s - 30 and c["end"] <= a_e + 30)]
            short = [c for c in near
                     if args.min_len <= c["len_aa"] <= args.max_len]
            loc_rows.append({
                "accession": acc, "contig": contig,
                "anchor": anchor,
                "anchor_start": a_s, "anchor_end": a_e,
                "anchor_strand": a_strand, "anchor_evalue": a_ev,
                "co_markers": ";".join(others) or "-",
                "n_orfs_in_window": len(near),
                "n_short_orfs": len(short),
            })
            for c in short:
                ncys, dyad = cys_features(c["aa"])
                dist = 0 if (c["start"] <= a_e and c["end"] >= a_s) else \
                    min(abs(c["start"] - a_e), abs(a_s - c["end"]))
                pc_rows.append({
                    "accession": acc, "contig": contig,
                    "orf_start": c["start"], "orf_end": c["end"],
                    "strand": c["strand"], "len_aa": c["len_aa"],
                    "dist_to_anchor": dist,
                    "same_strand": int(c["strand"] == a_strand),
                    "n_cys": ncys, "cys_dyad": int(dyad),
                    "novel_orf": c["novel"],
                    "co_markers": ";".join(others) or "-",
                    "region": c["region"], "products": c["products"],
                    "aa": c["aa"],
                })

    # rank: Cys dyad, then proximity, then a precursor-like length
    def length_pref(n):
        return 0 if 20 <= n <= 70 else 1

    pc_rows.sort(key=lambda r: (-r["cys_dyad"], -min(r["n_cys"], 4),
                                length_pref(r["len_aa"]),
                                r["dist_to_anchor"]))

    lt = os.path.join(args.out_dir, "mnio_loci.tsv")
    with open(lt, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(loc_rows[0].keys()),
                           delimiter="\t")
        w.writeheader()
        w.writerows(loc_rows)

    pt = os.path.join(args.out_dir, "mnio_precursor_candidates.tsv")
    pf = os.path.join(args.out_dir, "mnio_precursor_candidates.faa")
    if pc_rows:
        with open(pt, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(pc_rows[0].keys()),
                               delimiter="\t")
            w.writeheader()
            w.writerows(pc_rows)
        with open(pf, "w") as fh:
            for i, r in enumerate(pc_rows, 1):
                fh.write(f">mnio{i:05d} {r['accession']}|{r['contig']} "
                         f"d={r['dist_to_anchor']} cys={r['n_cys']} "
                         f"dyad={r['cys_dyad']}\n{r['aa']}\n")
    else:
        open(pt, "w").write("")

    n_dyad = sum(1 for r in pc_rows if r["cys_dyad"])
    with_rre = sum(1 for r in loc_rows if "PqqD" in r["co_markers"])
    with_tr = sum(1 for r in loc_rows
                  if "Peptidase_C39" in r["co_markers"])
    print(f"{anchor} copies      : {len(loc_rows):,}")
    print(f"  with an RRE nearby: {with_rre:,}")
    print(f"  with a PCAT nearby: {with_tr:,}")
    print(f"short ORFs in window: {len(pc_rows):,}")
    print(f"  with a Cys dyad   : {n_dyad:,}  <-- the ones that matter")
    print()

    hdr = (f"{'accession':<18}{'len':>4}{'dist':>7}{'cys':>4}"
           f"{'dyad':>5}{'nov':>4}  peptide")
    print(hdr)
    for r in pc_rows[:25]:
        print(f"{r['accession']:<18}{r['len_aa']:>4}{r['dist_to_anchor']:>7}"
              f"{r['n_cys']:>4}{r['cys_dyad']:>5}{r['novel_orf']:>4}  "
              f"{r['aa'][:46]}")

    print()
    print(f"wrote {lt}")
    print(f"      {pt}")
    if pc_rows:
        print(f"      {pf}  ({len(pc_rows)} sequences)")
    print()
    print("WHAT TO DO WITH THIS")
    print("  Cluster mnio_precursor_candidates.faa the same way you")
    print("  clustered everything else. A family here means: a conserved")
    print("  short peptide, in an MNIO locus, with the Cys residues every")
    print("  characterised MNIO modifies, in a phylum nobody has mined.")
    print("  That is a defensible claim. It is still a prediction -- the")
    print("  peptide has not been seen, only inferred.")


if __name__ == "__main__":
    main()
