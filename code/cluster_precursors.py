#!/usr/bin/env python3
"""cluster_precursors.py -- group candidate precursor ORFs into families.

Clustering replaced composition scoring because the recovery test showed the
ORF search finds 83% of antiSMASH's precursors but composition scoring ranks
them near the 35th percentile, close to random. Composition does not separate
precursors from other cysteine-rich short ORFs.

Conservation does. A spurious ORF occurs in one genome, whereas a real
precursor family recurs across genera and shows the RiPP architecture: a
conserved N-terminal leader with a variable C-terminal core, the leader being
the enzyme recognition handle and the core the diversified part.

Pipeline:
  1. collapse identical peptides
  2. all-against-all DIAMOND blastp, or reuse a saved hits file
  3. single-linkage clustering over hits above the identity and coverage
     cutoffs
  4. per-family statistics: genera, families, members, leader and core
     conservation
  5. keep and rank families spanning at least N genera

Requires diamond on PATH; it ships with the antismash environment.

Usage
-----
  python3 cluster_precursors.py --candidates precursors/candidates.tsv \
      --out-dir families --threads 4

  # re-cluster from saved hits, without re-running DIAMOND
  python3 cluster_precursors.py --candidates precursors/candidates.tsv \
      --out-dir families --hits families/hits.tsv
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 * 1024 * 1024)


# ---------- union-find ----------
class DSU:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        root = x
        while self.p[root] != root:
            root = self.p[root]
        while self.p[x] != root:
            self.p[x], x = root, self.p[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


# Only the columns clustering uses. 720k full rows as dicts would cost
# several GB; six fields keeps it under ~1 GB.
KEEP = ("accession", "genus", "family", "aa", "novel_orf", "products")


def load_candidates(path):
    rows = []
    with open(path) as fh:
        rdr = csv.reader(fh, delimiter="\t")
        header = next(rdr)
        idx = {c: header.index(c) for c in KEEP if c in header}
        if "aa" not in idx:
            sys.exit(f"{path} has no 'aa' column")
        for f in rdr:
            try:
                aa = f[idx["aa"]]
            except IndexError:
                continue
            if not aa:
                continue
            rows.append({c: (f[i] if i < len(f) else "")
                         for c, i in idx.items()})
    return rows


def conservation_profile(seqs, leader_frac=0.55):
    """Left-anchored per-position conservation, split leader vs core.

    Real precursor families: conserved leader, variable core -> ratio > 1.
    Housekeeping-protein families: uniformly conserved -> ratio ~ 1.
    """
    if len(seqs) < 2:
        return "", "", ""
    L = min(len(s) for s in seqs)
    if L < 10:
        return "", "", ""
    cons = []
    for i in range(L):
        col = Counter(s[i] for s in seqs)
        cons.append(col.most_common(1)[0][1] / len(seqs))
    split = max(1, int(L * leader_frac))
    c_lead = sum(cons[:split]) / split
    rest = cons[split:]
    c_core = (sum(rest) / len(rest)) if rest else 0.0
    ratio = c_lead / max(c_core, 0.01)
    return round(c_lead, 3), round(c_core, 3), round(ratio, 3)


def run_diamond(faa, out_tsv, threads, min_id, max_targets):
    if shutil.which("diamond") is None:
        sys.exit("ERROR: `diamond` not on PATH. Activate the antismash env, "
                 "or pass --hits with a saved DIAMOND output.")
    db = out_tsv + ".dmnd"
    print("  diamond makedb ...", flush=True)
    r = subprocess.run(["diamond", "makedb", "--in", faa, "-d", db,
                        "--quiet"], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"diamond makedb failed:\n{r.stderr[:800]}")
    print("  diamond blastp (all-vs-all) ...", flush=True)
    cmd = ["diamond", "blastp", "-d", db, "-q", faa, "-o", out_tsv,
           "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
           "qlen", "slen", "evalue",
           "--threads", str(threads), "--quiet",
           "--max-target-seqs", str(max_targets),
           "--id", str(min_id),
           "--masking", "0",          # short peptides: do not mask
           "--comp-based-stats", "0",
           "--evalue", "1e-3"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"diamond blastp failed:\n{r.stderr[:800]}")
    for p in (db, db + ".dmnd"):
        if os.path.exists(p):
            try:
                os.remove(p)
            except OSError:
                pass


def main():
    ap = argparse.ArgumentParser(
        description="Cluster candidate precursors into conserved families.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", default="precursors/candidates.tsv")
    ap.add_argument("--metadata", default="main/kept_genomes.tsv",
                    help="kept_genomes.tsv -- supplies genus/family per "
                         "accession. find_precursors.py leaves those columns "
                         "empty, so without this every family has 0 genera "
                         "and nothing survives the filter.")
    ap.add_argument("--out-dir", default="families")
    ap.add_argument("--hits", help="existing DIAMOND outfmt6 file; skips "
                                   "running DIAMOND")
    ap.add_argument("--min-id", type=float, default=40.0,
                    help="percent identity cutoff (default 40)")
    ap.add_argument("--min-cov", type=float, default=0.6,
                    help="min aligned fraction of BOTH peptides (default 0.6)")
    ap.add_argument("--min-genera", type=int, default=3,
                    help="families must span at least this many genera")
    ap.add_argument("--min-members", type=int, default=3)
    ap.add_argument("--linkage", choices=("greedy", "single"),
                    default="greedy",
                    help="greedy (default) avoids the transitive chaining "
                         "that makes single-linkage produce huge "
                         "pseudo-families on short peptides")
    ap.add_argument("--min-cons-leader", type=float, default=0.5,
                    help="minimum leader-position conservation (default 0.5). "
                         "Random is ~0.05-0.10; a real family is 0.6+.")
    ap.add_argument("--max-targets", type=int, default=50,
                    help="DIAMOND --max-target-seqs (default 50). Single-"
                         "linkage needs only enough edges to connect a "
                         "family; 500 on ~500k peptides makes a multi-GB "
                         "hits file for no benefit.")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    if not os.path.exists(args.candidates):
        sys.exit(f"{args.candidates} not found -- run find_precursors.py first")
    os.makedirs(args.out_dir, exist_ok=True)

    rows = load_candidates(args.candidates)
    if not rows:
        sys.exit("no candidates with sequences")
    print(f"candidate ORFs      : {len(rows):,}")

    # Join taxonomy by accession. Without this n_genera is 0 everywhere.
    tax = {}
    if args.metadata and os.path.exists(args.metadata):
        with open(args.metadata) as fh:
            for m in csv.DictReader(fh, delimiter="\t"):
                acc = m.get("accession", "")
                if acc:
                    tax[acc] = (m.get("genus", ""), m.get("family", ""))
        n_hit = 0
        for r in rows:
            g, f = tax.get(r.get("accession", ""), ("", ""))
            if g or f:
                n_hit += 1
            if not r.get("genus"):
                r["genus"] = g
            if not r.get("family"):
                r["family"] = f
        print(f"taxonomy joined     : {n_hit:,} / {len(rows):,} candidates "
              f"({len(tax):,} genomes in metadata)")
        if n_hit == 0:
            print("  WARNING: no accession matched the metadata. Check that")
            print("  --metadata points at the kept_genomes.tsv for this set.")
    else:
        print(f"taxonomy            : NOT JOINED "
              f"({args.metadata} not found)")
        print("  Every family will show 0 genera and be filtered out.")
        print("  Pass --metadata main/kept_genomes.tsv")

    # dedupe identical peptides; cluster representatives, expand later
    by_seq = defaultdict(list)
    for r in rows:
        by_seq[r["aa"]].append(r)
    seqs = sorted(by_seq)
    print(f"unique peptides     : {len(seqs):,} "
          f"({100*len(seqs)/len(rows):.1f}% of ORFs)")

    sid = {s: f"p{i}" for i, s in enumerate(seqs)}
    faa = os.path.join(args.out_dir, "unique.faa")
    with open(faa, "w") as fh:
        for s in seqs:
            fh.write(f">{sid[s]}\n{s}\n")

    hits_path = args.hits or os.path.join(args.out_dir, "hits.tsv")
    if not args.hits:
        est_gb = len(seqs) * args.max_targets * 60 / 1e9
        print(f"  all-vs-all on {len(seqs):,} peptides, "
              f"max {args.max_targets} targets each")
        print(f"  rough hits-file size: ~{est_gb:.1f} GB")
        if est_gb > 8:
            print("  WARNING: that is large. Consider --max-targets 20, or "
                  "pre-filter candidates (--min-score on find_precursors).")
        run_diamond(faa, hits_path, args.threads, args.min_id,
                    args.max_targets)
    else:
        print(f"using saved hits    : {hits_path}")

    # Read the edges once, applying identity + two-sided coverage.
    adj = defaultdict(list)
    n_hit = n_kept = 0
    with open(hits_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            q, s_ = f[0], f[1]
            n_hit += 1
            if q == s_:
                continue
            try:
                pid = float(f[2]); alen = float(f[3])
                qlen = float(f[4]); slen = float(f[5])
            except ValueError:
                continue
            if pid < args.min_id:
                continue
            if (alen / max(qlen, 1) < args.min_cov
                    or alen / max(slen, 1) < args.min_cov):
                continue
            adj[q].append(s_)
            n_kept += 1
    print(f"alignments read     : {n_hit:,}")
    print(f"  passing cutoffs   : {n_kept:,} "
          f"(id>={args.min_id}, cov>={args.min_cov} both sides)")

    id_of = {v: k for k, v in sid.items()}

    if args.linkage == "single":
        # Kept for comparison. On short peptides this chains badly: A~B and
        # B~C merge A with C even when unrelated, producing thousand-member
        # "families" with ~random conservation.
        dsu = DSU()
        for s in seqs:
            dsu.find(sid[s])
        for q, nbrs in adj.items():
            for s_ in nbrs:
                dsu.union(q, s_)
        groups = defaultdict(list)
        for s in seqs:
            groups[dsu.find(sid[s])].append(s)
    else:
        # Greedy, CD-HIT style: longest unassigned peptide becomes a
        # representative and claims its direct neighbours only. No
        # transitive merging, so no chains.
        assigned = {}
        groups = defaultdict(list)
        order = sorted(seqs, key=len, reverse=True)
        for s in order:
            pid_ = sid[s]
            if pid_ in assigned:
                continue
            assigned[pid_] = pid_
            groups[pid_].append(s)
            for nb in adj.get(pid_, ()):
                if nb not in assigned:
                    assigned[nb] = pid_
                    nbseq = id_of.get(nb)
                    if nbseq is not None:
                        groups[pid_].append(nbseq)

    fams = groups
    print(f"clusters ({args.linkage:<6}) : {len(fams):,}")

    out = []
    for root, member_seqs in fams.items():
        members = [r for s in member_seqs for r in by_seq[s]]
        genera = {m.get("genus", "") for m in members} - {""}
        families_tax = {m.get("family", "") for m in members} - {""}
        accs = {m.get("accession", "") for m in members}
        if len(genera) < args.min_genera or len(members) < args.min_members:
            continue
        lens = sorted(len(s) for s in member_seqs)
        novel = sum(1 for m in members if m.get("novel_orf") == "1")
        prods = Counter(p for m in members
                        for p in (m.get("products") or "").split(";") if p)
        c_lead, c_core, ratio = conservation_profile(member_seqs)
        # A real family is conserved. Low leader conservation means the
        # cluster is an artefact, whatever its genus breadth.
        if isinstance(c_lead, float) and c_lead < args.min_cons_leader:
            continue
        rep = max(member_seqs, key=len)
        out.append({
            "family_id": root,
            "n_members": len(members),
            "n_unique_seqs": len(member_seqs),
            "n_genera": len(genera),
            "n_tax_families": len(families_tax),
            "n_genomes": len(accs),
            "pct_novel_orf": round(100 * novel / max(len(members), 1), 1),
            "len_min": lens[0], "len_med": lens[len(lens)//2],
            "len_max": lens[-1],
            "cons_leader": c_lead, "cons_core": c_core,
            "leader_core_ratio": ratio,
            "top_products": ";".join(f"{k}({v})"
                                     for k, v in prods.most_common(3)),
            "example_genera": ";".join(sorted(genera)[:5]),
            "rep_seq": rep,
        })

    # rank: cross-genus breadth first, then the leader/core signature
    out.sort(key=lambda d: (-d["n_genera"],
                            -(d["leader_core_ratio"] or 0),
                            -d["n_members"]))

    fam_path = os.path.join(args.out_dir, "families.tsv")
    if out:
        cols = list(out[0].keys())
        with open(fam_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(out)
        rep_path = os.path.join(args.out_dir, "family_reps.faa")
        with open(rep_path, "w") as fh:
            for d in out:
                fh.write(f">{d['family_id']} genera={d['n_genera']} "
                         f"members={d['n_members']} "
                         f"ratio={d['leader_core_ratio']}\n{d['rep_seq']}\n")
    else:
        open(fam_path, "w").write("")
        rep_path = ""

    # diagnostics on the unfiltered clusters, so "0 families" is explainable
    gsizes, gen_counts = [], []
    for root, member_seqs in fams.items():
        members = [r for s in member_seqs for r in by_seq[s]]
        gsizes.append(len(members))
        gen_counts.append(len({m.get("genus", "") for m in members} - {""}))
    if gsizes:
        gsizes.sort(); gen_counts.sort()
        print(f"cluster size        : med {gsizes[len(gsizes)//2]}, "
              f"max {gsizes[-1]}")
        print(f"genera per cluster  : med {gen_counts[len(gen_counts)//2]}, "
              f"max {gen_counts[-1]}")
        for t in (2, 3, 5, 10):
            k = sum(1 for x in gen_counts if x >= t)
            print(f"  clusters with >={t} genera: {k:,}")

    # conservation distribution across multi-member clusters
    cons_vals = []
    for root, member_seqs in fams.items():
        if len(member_seqs) < 2:
            continue
        cl, _cc, _r = conservation_profile(member_seqs)
        if isinstance(cl, float):
            cons_vals.append(cl)
    if cons_vals:
        cons_vals.sort()
        print(f"leader conservation : med "
              f"{cons_vals[len(cons_vals)//2]:.3f}, max {cons_vals[-1]:.3f} "
              f"(random ~0.05-0.10)")
        for t in (0.3, 0.5, 0.7, 0.9):
            k = sum(1 for x in cons_vals if x >= t)
            print(f"  clusters with leader cons >={t}: {k:,}")

    print(f"\nfamilies: >={args.min_genera} genera AND leader "
          f"conservation >={args.min_cons_leader}: {len(out):,}")
    if out:
        print(f"\n{'family':<10} {'gen':>4} {'mem':>5} {'gnm':>5} "
              f"{'len':>5} {'lead':>6} {'core':>6} {'ratio':>6} "
              f"{'%novel':>7}  products")
        for d in out[:25]:
            print(f"{d['family_id']:<10} {d['n_genera']:>4} "
                  f"{d['n_members']:>5} {d['n_genomes']:>5} "
                  f"{d['len_med']:>5} {str(d['cons_leader']):>6} "
                  f"{str(d['cons_core']):>6} "
                  f"{str(d['leader_core_ratio']):>6} "
                  f"{d['pct_novel_orf']:>7}  {d['top_products'][:40]}")
        print(f"\nwrote {fam_path}")
        if rep_path:
            print(f"      {rep_path}")
        print("\nHOW TO READ leader_core_ratio:")
        print("  > ~1.3  conserved leader, variable core -- the RiPP")
        print("          signature, and what you want")
        print("  ~ 1.0  uniformly conserved -- more likely an ordinary")
        print("          small protein family than a precursor")
        print("  < 1.0  conserved core, variable leader -- not a precursor")
        print("\nBreadth across genera says a family is real. The ratio says")
        print("it is a PRECURSOR. Both are needed; neither is proof.")
    else:
        print("Nothing survived. Loosen --min-genera/--min-members, or the")
        print("identity cutoff, and re-run with --hits to skip DIAMOND.")


if __name__ == "__main__":
    main()
