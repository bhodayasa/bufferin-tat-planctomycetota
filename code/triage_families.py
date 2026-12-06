#!/usr/bin/env python3
"""triage_families.py -- classify the candidate precursor families.

Clustering produces families but does not distinguish
  (a) a known RiPP precursor class, rediscovered,
  (b) an ordinary small protein, such as a ribosomal protein, a
      toxin-antitoxin component or a cold-shock protein, that is merely
      precursor-shaped, or
  (c) a family with no known homolog.
Only (a) and (c) are informative, for opposite reasons: (a) is the positive
control and (c) is the candidate list.

The classification runs offline, against databases antiSMASH has already
downloaded:

  1. CompaRiPPson, antiSMASH's RiPP precursor database built from MIBiG and
     curated literature precursors, searched with DIAMOND blastp. A hit
     identifies the family as a known precursor class.
  2. Pfam-A, searched with hmmscan. A hit to a RiPP-associated family
     supports the call; a hit to anything else usually rules it out.

No network access and no additional installation are required if antiSMASH
runs.

Pfam hits are classified by keyword match against the profile name and
description rather than against hardcoded Pfam accessions. This is
deliberate: a mistyped accession silently mislabels a family, whereas
keyword matching is auditable, since every verdict row carries the Pfam name
and description that produced it. The KNOWN_PROTEIN rows should be read
before the verdicts are relied on.

Usage
-----
  python3 triage_families.py --families fam_strict/families.tsv \
      --out-dir triage_strict

  # reuse tool output from an earlier run
  python3 triage_families.py --families fam_strict/families.tsv \
      --out-dir triage_strict \
      --cp-hits triage_strict/comparippson.tsv \
      --pfam-domtbl triage_strict/pfam.domtbl
"""
import argparse
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
from collections import Counter

csv.field_size_limit(1 << 24)

# ---------- keywords ----------

# Matched case-insensitively against Pfam profile NAME and DESCRIPTION.
# A hit here means the family sits in known RiPP biology -- supportive,
# not disqualifying.
RIPP_KEYWORDS = (
    "ripp", "lanthipeptide", "lantibiotic", "lanthionine",
    "bacteriocin", "microcin", "microviridin", "lasso peptide",
    "lassopeptide", "thiopeptide", "sactipeptide",
    "cyanobactin", "linaridin", "glycocin", "lipolanthine",
    "proteusin", "ranthipeptide", "sciff", "graspetide",
    "nif11", "nitrile hydratase leader", "nhlp",
    "precursor peptide", "leader peptide",
)

# RiPP machinery, not RiPP substrate. A family hitting one of these is
# an enzyme or an enzyme fragment: real RiPP biology, but it is not the
# peptide. Matched on profile NAME only, exactly, so an unrelated
# profile whose description happens to contain the string cannot match.
RIPP_ENZYME_NAMES = {
    "pqqd": "RiPP recognition element (RRE)",
    "duf692": "MNIO / DUF692 RiPP tailoring enzyme",
    "ycao": "YcaO azoline cyclodehydratase",
    "lant_dehydr_n": "lanthipeptide dehydratase",
    "lant_dehydr_c": "lanthipeptide dehydratase",
    "lanc_like": "lanthionine cyclase",
    "duf1772": "MNIO partner protein (ChrI-like)",
    "tfua": "TfuA thioamidation",
    "transglut_core3": "lasso cyclase",
}

# A hit to one of these is strong evidence the family is NOT a precursor.
NOT_PRECURSOR_KEYWORDS = (
    "ribosomal", "ribosome", "transposase", "integrase", "phage",
    "cold-shock", "cold shock", "antitoxin", "toxin", "transcription",
    "helicase", "polymerase", "kinase", "reductase", "oxidase",
    "transferase", "hydrolase", "atpase", "permease", "transporter",
    "chaperon", "thioredoxin", "ferredoxin", "cytochrome",
    "photosystem", "flagell", "pilin", "lipoprotein", "porin",
    "histone", "sigma factor", "anti-sigma",
)

# Uninformative on their own.
UNINFORMATIVE = re.compile(r"^(duf|upf|unchar)", re.I)


# ---------- helpers ----------

def die(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def find_db_dir(explicit=None):
    """Locate antiSMASH's downloaded databases directory."""
    if explicit:
        if not os.path.isdir(explicit):
            die(f"--db-dir {explicit} is not a directory")
        return explicit

    cands = []
    # 1. inside the installed package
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
    # 2. conda env locations and the conventional user dir
    for env in ("CONDA_PREFIX", "VIRTUAL_ENV"):
        p = os.environ.get(env)
        if p:
            cands += glob.glob(os.path.join(
                p, "lib", "python*", "site-packages", "antismash", "databases"))
    cands += [os.path.expanduser("~/.antismash/databases"),
              os.path.expanduser("~/antismash_databases"),
              "/usr/local/share/antismash"]

    for c in cands:
        if os.path.isdir(c):
            return c
    die("could not find the antiSMASH databases directory. Pass it with "
        "--db-dir. To find it: "
        "python3 -c \"import antismash,os;"
        "print(os.path.join(os.path.dirname(antismash.__file__),'databases'))\"")


def find_comparippson(db_dir):
    """Return (fasta_or_dmnd_path, is_dmnd) for the largest CompaRiPPson set."""
    root = os.path.join(db_dir, "comparippson")
    if not os.path.isdir(root):
        return None, False
    dmnds, fastas = [], []
    for dirpath, _dirnames, filenames in os.walk(root):
        for fn in filenames:
            full = os.path.join(dirpath, fn)
            if fn.endswith(".dmnd"):
                dmnds.append(full)
            elif fn.endswith((".fa", ".fasta", ".faa")):
                fastas.append(full)
    if dmnds:
        return max(dmnds, key=os.path.getsize), True
    if fastas:
        return max(fastas, key=os.path.getsize), False
    return None, False


def find_pfam(db_dir):
    hits = glob.glob(os.path.join(db_dir, "pfam", "*", "Pfam-A.hmm"))
    hits += glob.glob(os.path.join(db_dir, "pfam", "Pfam-A.hmm"))
    if not hits:
        return None
    # prefer a pressed one (hmmscan needs the .h3m companions)
    pressed = [h for h in hits if os.path.exists(h + ".h3m")]
    return (pressed or hits)[0]


def read_families(path):
    with open(path, newline="") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        rows = list(rdr)
    if not rows:
        die(f"{path} is empty -- no families to triage")
    for r in rows:
        for k in ("n_genera", "n_members", "n_genomes", "len_med"):
            try:
                r[k] = int(float(r.get(k) or 0))
            except ValueError:
                r[k] = 0
        for k in ("leader_core_ratio", "cons_leader", "cons_core"):
            try:
                r[k] = float(r.get(k) or 0)
            except ValueError:
                r[k] = 0.0
    return rows


def write_reps(rows, path):
    n = 0
    with open(path, "w") as fh:
        for r in rows:
            seq = (r.get("rep_seq") or "").strip()
            if not seq:
                continue
            fh.write(f">{r['family_id']}\n{seq}\n")
            n += 1
    return n


# ---------- external ----------

def run(cmd, log):
    print("  $ " + " ".join(cmd[:6]) + (" ..." if len(cmd) > 6 else ""),
          flush=True)
    with open(log, "a") as lf:
        lf.write("$ " + " ".join(cmd) + "\n")
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    return p.returncode


def comparippson_search(reps, db_path, is_dmnd, out_tsv, threads, log):
    if not shutil.which("diamond"):
        print("  diamond not on PATH -- skipping CompaRiPPson", flush=True)
        return False
    dmnd = db_path
    if not is_dmnd:
        dmnd = out_tsv + ".db.dmnd"
        if not os.path.exists(dmnd):
            if run(["diamond", "makedb", "--in", db_path, "-d", dmnd,
                    "--quiet"], log) != 0:
                print("  diamond makedb failed (see log)", flush=True)
                return False
    rc = run(["diamond", "blastp", "-q", reps, "-d", dmnd, "-o", out_tsv,
              "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
              "qlen", "slen", "evalue", "bitscore", "stitle",
              "--max-target-seqs", "5", "--evalue", "1",
              "--sensitive", "--threads", str(threads), "--quiet"], log)
    if rc != 0:
        print("  diamond blastp failed (see log)", flush=True)
        return False
    return True


def pfam_search(reps, hmm, out_domtbl, threads, log):
    if not shutil.which("hmmscan"):
        print("  hmmscan not on PATH -- skipping Pfam", flush=True)
        return False
    rc = run(["hmmscan", "--domtblout", out_domtbl, "-E", "10",
              "--domE", "10", "--cpu", str(threads), "-o", os.devnull,
              hmm, reps], log)
    if rc != 0:
        print("  hmmscan failed (see log)", flush=True)
        return False
    return True


# ---------- parsing ----------

def parse_cp(path, min_id, min_cov):
    """Best CompaRiPPson hit per family, subject to identity/coverage."""
    best = {}
    if not path or not os.path.exists(path):
        return best
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            q, s, pid, alen, qlen, slen = f[0], f[1], f[2], f[3], f[4], f[5]
            title = f[8] if len(f) > 8 else s
            try:
                pid = float(pid); alen = int(alen)
                qlen = int(qlen); slen = int(slen)
                ev = float(f[6]); bits = float(f[7])
            except ValueError:
                continue
            if qlen <= 0 or slen <= 0:
                continue
            qcov = alen / qlen
            scov = alen / slen
            if pid < min_id or min(qcov, scov) < min_cov:
                continue
            prev = best.get(q)
            if prev is None or bits > prev["bits"]:
                best[q] = {"subject": s, "title": title, "pident": pid,
                           "qcov": round(qcov, 2), "scov": round(scov, 2),
                           "evalue": ev, "bits": bits}
    return best


def parse_domtbl(path):
    """Best Pfam domain per family from an hmmscan --domtblout file."""
    best = {}
    if not path or not os.path.exists(path):
        return best
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split(None, 22)
            if len(f) < 23:
                continue
            tname, tacc, qname = f[0], f[1], f[3]
            try:
                full_e = float(f[6])
                dom_e = float(f[11])
                score = float(f[13])
            except ValueError:
                continue
            desc = f[22].rstrip("\n")
            prev = best.get(qname)
            if prev is None or score > prev["score"]:
                best[qname] = {"pfam": tname, "pfam_acc": tacc,
                               "desc": desc, "evalue": full_e,
                               "dom_evalue": dom_e, "score": score}
    return best


# ---------- verdicts ----------

def kw_hit(text, keywords):
    """Whole-word match. Substring matching produced false positives:
    'barrel' contains 'rre', so Enolase_C looked like an RRE hit."""
    t = " " + re.sub(r"[^a-z0-9]+", " ", (text or "").lower()) + " "
    for k in keywords:
        kk = re.sub(r"[^a-z0-9]+", " ", k.lower()).strip()
        if f" {kk} " in t:
            return k
    return ""


def verdict_for(fam, cp, pf, args):
    """Return (verdict, reason)."""
    if cp:
        return ("KNOWN_RIPP",
                f"CompaRiPPson {cp['pident']:.0f}% id to {cp['subject']}")

    if pf and pf["evalue"] <= args.pfam_evalue:
        ename = RIPP_ENZYME_NAMES.get(pf["pfam"].strip().lower())
        if ename:
            return ("RIPP_ENZYME",
                    f"Pfam {pf['pfam']} (E={pf['evalue']:.1g}) = {ename}")
        blob = f"{pf['pfam']} {pf['desc']}"
        rk = kw_hit(blob, RIPP_KEYWORDS)
        if rk:
            return ("RIPP_PFAM",
                    f"Pfam {pf['pfam']} (E={pf['evalue']:.1g}) matches "
                    f"RiPP keyword '{rk}'")
        nk = kw_hit(blob, NOT_PRECURSOR_KEYWORDS)
        if nk:
            return ("KNOWN_PROTEIN",
                    f"Pfam {pf['pfam']} (E={pf['evalue']:.1g}) '{nk}'")
        if UNINFORMATIVE.match(pf["pfam"]):
            return ("UNCLEAR_DUF",
                    f"Pfam {pf['pfam']} (E={pf['evalue']:.1g}) "
                    "uncharacterized family")
        return ("KNOWN_PROTEIN",
                f"Pfam {pf['pfam']} (E={pf['evalue']:.1g}) {pf['desc'][:40]}")

    # nothing confident
    if (fam["n_genera"] >= args.cand_min_genera
            and fam["leader_core_ratio"] >= args.cand_min_ratio):
        return ("CANDIDATE",
                f"no homolog; {fam['n_genera']} genera, "
                f"ratio {fam['leader_core_ratio']:.2f}")
    return ("NO_HOMOLOGY_WEAK",
            f"no homolog; {fam['n_genera']} genera, "
            f"ratio {fam['leader_core_ratio']:.2f} below threshold")


# ---------- main ----------

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families", required=True,
                    help="families.tsv from cluster_precursors.py")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--db-dir", default=None,
                    help="antiSMASH databases dir (auto-discovered)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--cp-hits", default=None,
                    help="reuse a saved CompaRiPPson diamond output")
    ap.add_argument("--pfam-domtbl", default=None,
                    help="reuse a saved hmmscan --domtblout file")
    ap.add_argument("--skip-comparippson", action="store_true")
    ap.add_argument("--skip-pfam", action="store_true")
    ap.add_argument("--min-cp-id", type=float, default=45.0,
                    help="min %% identity for a CompaRiPPson hit to count")
    ap.add_argument("--min-cp-cov", type=float, default=0.5,
                    help="min two-sided coverage for a CompaRiPPson hit")
    ap.add_argument("--pfam-evalue", type=float, default=1e-4,
                    help="max full-sequence E-value for a Pfam call")
    ap.add_argument("--cand-min-genera", type=int, default=5)
    ap.add_argument("--cand-min-ratio", type=float, default=1.2)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    log = os.path.join(args.out_dir, "triage.log")
    open(log, "w").close()

    fams = read_families(args.families)
    reps = os.path.join(args.out_dir, "reps.faa")
    n = write_reps(fams, reps)
    print(f"families            : {len(fams):,}")
    print(f"representatives     : {n:,} -> {reps}", flush=True)
    if n == 0:
        die("no rep_seq values in the families file")

    # ---------- CompaRiPPson ----------
    cp_path = args.cp_hits
    if cp_path:
        print(f"using saved CP hits : {cp_path}", flush=True)
    elif not args.skip_comparippson:
        db_dir = find_db_dir(args.db_dir)
        print(f"antiSMASH databases : {db_dir}", flush=True)
        cp_db, is_dmnd = find_comparippson(db_dir)
        if cp_db:
            print(f"CompaRiPPson        : {os.path.basename(cp_db)}",
                  flush=True)
            out = os.path.join(args.out_dir, "comparippson.tsv")
            if comparippson_search(reps, cp_db, is_dmnd, out,
                                   args.threads, log):
                cp_path = out
        else:
            print("CompaRiPPson        : not found under the databases dir",
                  flush=True)

    # ---------- Pfam ----------
    pf_path = args.pfam_domtbl
    if pf_path:
        print(f"using saved Pfam    : {pf_path}", flush=True)
    elif not args.skip_pfam:
        db_dir = find_db_dir(args.db_dir)
        hmm = find_pfam(db_dir)
        if hmm:
            print(f"Pfam-A              : {hmm}", flush=True)
            out = os.path.join(args.out_dir, "pfam.domtbl")
            if pfam_search(reps, hmm, out, args.threads, log):
                pf_path = out
        else:
            print("Pfam-A              : not found under the databases dir",
                  flush=True)

    cp_best = parse_cp(cp_path, args.min_cp_id, args.min_cp_cov)
    pf_best = parse_domtbl(pf_path)
    print(f"CompaRiPPson hits   : {len(cp_best):,} families "
          f"(id>={args.min_cp_id}, cov>={args.min_cp_cov})")
    print(f"Pfam best-domain    : {len(pf_best):,} families with any hit",
          flush=True)

    if not cp_path and not pf_path:
        print()
        print("Neither check ran. Triage is the whole point of this step, so")
        print("do not read the table below as evidence of anything. Find the")
        print("databases dir and pass --db-dir.")

    # ---------- verdicts ----------
    out_rows = []
    for f in fams:
        fid = f["family_id"]
        cp = cp_best.get(fid)
        pf = pf_best.get(fid)
        v, why = verdict_for(f, cp, pf, args)
        out_rows.append({
            "family_id": fid,
            "verdict": v,
            "reason": why,
            "n_genera": f["n_genera"],
            "n_members": f["n_members"],
            "n_genomes": f["n_genomes"],
            "len_med": f["len_med"],
            "cons_leader": f["cons_leader"],
            "leader_core_ratio": f["leader_core_ratio"],
            "pct_novel_orf": f.get("pct_novel_orf", ""),
            "top_products": f.get("top_products", ""),
            "example_genera": f.get("example_genera", ""),
            "cp_subject": cp["subject"] if cp else "",
            "cp_pident": cp["pident"] if cp else "",
            "cp_title": (cp["title"][:80] if cp else ""),
            "pfam": pf["pfam"] if pf else "",
            "pfam_acc": pf["pfam_acc"] if pf else "",
            "pfam_evalue": pf["evalue"] if pf else "",
            "pfam_desc": (pf["desc"][:80] if pf else ""),
            "rep_seq": f.get("rep_seq", ""),
        })

    order = {"KNOWN_RIPP": 0, "RIPP_PFAM": 1, "CANDIDATE": 2,
             "RIPP_ENZYME": 3, "UNCLEAR_DUF": 4,
             "NO_HOMOLOGY_WEAK": 5, "KNOWN_PROTEIN": 6}
    out_rows.sort(key=lambda r: (order.get(r["verdict"], 9),
                                 -r["n_genera"],
                                 -(r["leader_core_ratio"] or 0)))

    tsv = os.path.join(args.out_dir, "triage.tsv")
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()),
                           delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    shortlist = [r for r in out_rows
                 if r["verdict"] in ("CANDIDATE", "RIPP_PFAM")]
    sl_faa = os.path.join(args.out_dir, "shortlist.faa")
    with open(sl_faa, "w") as fh:
        for r in shortlist:
            fh.write(f">{r['family_id']} {r['verdict']} "
                     f"genera={r['n_genera']} "
                     f"ratio={r['leader_core_ratio']}\n{r['rep_seq']}\n")

    # ---------- report ----------
    counts = Counter(r["verdict"] for r in out_rows)
    print()
    print("VERDICTS")
    for k in ("KNOWN_RIPP", "RIPP_PFAM", "CANDIDATE", "RIPP_ENZYME",
              "UNCLEAR_DUF", "NO_HOMOLOGY_WEAK", "KNOWN_PROTEIN"):
        print(f"  {k:<18} {counts.get(k, 0):>6,}")

    print()
    hdr = (f"{'family':<11}{'verdict':<18}{'gen':>4}{'mem':>5}"
           f"{'len':>5}{'ratio':>7}  {'evidence'}")
    print(hdr)
    for r in out_rows[:30]:
        print(f"{r['family_id']:<11}{r['verdict']:<18}"
              f"{r['n_genera']:>4}{r['n_members']:>5}{r['len_med']:>5}"
              f"{(r['leader_core_ratio'] or 0):>7.3f}  {r['reason'][:52]}")

    print()
    print(f"wrote {tsv}")
    print(f"      {sl_faa}  ({len(shortlist)} sequences)")
    print(f"      {log}")
    print()
    print("HOW TO READ THIS")
    print("  KNOWN_RIPP        rediscovery. Not novel, but it is your proof")
    print("                    the pipeline finds real precursors. You want")
    print("                    a handful of these; zero means the search is")
    print("                    not finding precursors at all.")
    print("  RIPP_PFAM         known RiPP-related domain, no precursor match")
    print("                    in CompaRiPPson. The most interesting class:")
    print("                    right biology, unrecognised peptide.")
    print("  CANDIDATE         no homolog anywhere, broad across genera,")
    print("                    precursor-shaped conservation. Check each by")
    print("                    hand before claiming anything.")
    print("  RIPP_ENZYME       a RiPP enzyme or enzyme fragment (RRE,")
    print("                    MNIO, cyclase). NOT the peptide -- but it")
    print("                    marks a locus where a precursor should be,")
    print("                    and nothing predicts it. Feed these loci to")
    print("                    mnio_loci.py.")
    print("  KNOWN_PROTEIN     explained by an ordinary protein family.")
    print("                    Read a few of these rows -- the keyword")
    print("                    rules are auditable and can be wrong.")
    print()
    print("A CANDIDATE is a hypothesis, not a discovery. The claim it")
    print("supports is 'unannotated conserved peptide family in a RiPP")
    print("locus', which is honest and publishable. 'New molecule' needs")
    print("chemistry no computation can supply.")


if __name__ == "__main__":
    main()
