#!/usr/bin/env python3
"""Non-independence of the 98 Planctomycetota Buf2 precursors.

This script replaces an earlier phylogenetically corrected analysis that was
withdrawn. That analysis mapped the Tat/Sec character onto a neighbour-joining
tree built from the deposited sequences and reported a corrected enrichment.
It is not reported here, for a reason that cannot be engineered away with the
data in this deposit:

  The only sequence available for every precursor is the first 70 residues,
  which is largely the signal peptide itself. A distance matrix built from
  those residues is a distance matrix built from the feature being classified.
  Sequences that share a twin-arginine signal are necessarily closer in that
  metric, so any clade structure it produces is partly manufactured by the
  character mapped onto it. A corrected p value computed that way is neither
  conservative nor anti-conservative; it is uninterpretable.

What this script does instead is measure how much redundancy is present,
under two groupings, and report the Tat share under each. These are
descriptive. They are not significance tests, and no corrected p value is
derived from them: grouping 1 is confounded with the character as described
above, and grouping 2 resolves only a quarter of the set.

  1. Sequence clusters. Single-linkage clustering of pairwise
     Smith-Waterman percent identity at several thresholds.
  2. Source-organism taxonomy. Named genus where NCBI gives one.

Outputs data/tables/independence.json.
"""
import os, sys, json, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import defaultdict
from _paths import SEQS, SIGNALP, TABLES

# ---------- inputs ----------
def read_fasta(p):
    d, k = {}, None
    for line in open(p):
        line = line.rstrip("\n")
        if line.startswith(">"):
            k = line[1:].split()[0]; d[k] = ""
        elif k:
            d[k] += line.strip()
    return d

def read_tsv(p):
    rows, hdr = [], None
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if hdr is None:
            hdr = f; continue
        if len(f) == len(hdr):
            rows.append(dict(zip(hdr, f)))
    return rows

seqs  = read_fasta(SEQS + "planct_buf2_auth.faa")
calls = {r["id"]: r["signalp_class"] for r in read_tsv(SIGNALP + "signalp_planct_buf2_98.tsv")}
meta  = {r["id"]: r for r in read_tsv(TABLES + "metadata.tsv")}

ids = sorted(k for k in seqs if k in calls)
TAT = {"TAT", "TATLIPO"}
route = {i: ("Tat" if calls[i] in TAT else "Sec") for i in ids}
n_tat = sum(1 for i in ids if route[i] == "Tat")
print(f"sequences: {len(ids)}   Tat: {n_tat}   Sec: {len(ids)-n_tat}")
assert len(ids) == 98, len(ids)

# ---------- Smith-Waterman percent identity ----------
B62 = {}
_aa = "ARNDCQEGHILKMFPSTWYV"
_m = """4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
for a, row in zip(_aa, _m.strip().split("\n")):
    for b, v in zip(_aa, row.split()):
        B62[(a, b)] = int(v)

GO, GE = 11, 1
def sw_identity(s, t):
    """Smith-Waterman (affine 11/1, BLOSUM62). Returns percent identity over
    the aligned columns of the optimal local alignment."""
    n, m = len(s), len(t)
    H = [[0]*(m+1) for _ in range(n+1)]
    E = [[0]*(m+1) for _ in range(n+1)]
    F = [[0]*(m+1) for _ in range(n+1)]
    P = [[0]*(m+1) for _ in range(n+1)]   # 0 stop 1 diag 2 up(gap in t) 3 left
    best, bi, bj = 0, 0, 0
    for i in range(1, n+1):
        si = s[i-1]
        for j in range(1, m+1):
            E[i][j] = max(H[i][j-1] - GO, E[i][j-1] - GE)
            F[i][j] = max(H[i-1][j] - GO, F[i-1][j] - GE)
            d = H[i-1][j-1] + B62.get((si, t[j-1]), -4)
            h = max(0, d, E[i][j], F[i][j])
            H[i][j] = h
            P[i][j] = 0 if h == 0 else (1 if h == d else (3 if h == E[i][j] else 2))
            if h > best: best, bi, bj = h, i, j
    if best == 0: return 0.0
    i, j, idt, cols = bi, bj, 0, 0
    while i > 0 and j > 0 and P[i][j] != 0:
        p = P[i][j]
        if p == 1:
            cols += 1
            if s[i-1] == t[j-1]: idt += 1
            i -= 1; j -= 1
        elif p == 3:
            cols += 1; j -= 1
        else:
            cols += 1; i -= 1
    return 100.0 * idt / cols if cols else 0.0

print("computing pairwise identities ...")
ident = {}
for a in range(len(ids)):
    for b in range(a+1, len(ids)):
        ident[(a, b)] = sw_identity(seqs[ids[a]], seqs[ids[b]])
vals = sorted(ident.values())
med = vals[len(vals)//2]
print(f"  {len(vals)} pairs   median identity {med:.1f}%   max {vals[-1]:.1f}%")

# ---------- single-linkage clustering ----------
def clusters_at(thr):
    parent = list(range(len(ids)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for (a, b), v in ident.items():
        if v >= thr:
            ra, rb = find(a), find(b)
            if ra != rb: parent[ra] = rb
    g = defaultdict(list)
    for k in range(len(ids)): g[find(k)].append(ids[k])
    return list(g.values())

seq_rows = []
for thr in (50, 60, 70, 80, 90):
    cl = clusters_at(thr)
    # Three counting rules, because the count depends on which rule is used and
    # the "any" rule is upward-biased: a cluster holding one Tat and nine Sec
    # counts as Tat. All three are reported so the bias is visible.
    tat_any  = sum(1 for c in cl if any(route[i] == "Tat" for i in c))
    tat_maj  = sum(1 for c in cl if sum(route[i] == "Tat" for i in c) * 2 > len(c))
    tat_all  = sum(1 for c in cl if all(route[i] == "Tat" for i in c))
    pure = sum(1 for c in cl if len({route[i] for i in c}) == 1)
    sizes = sorted((len(c) for c in cl), reverse=True)
    assert sum(sizes) == 98
    seq_rows.append(dict(threshold=thr, n_clusters=len(cl),
                         clusters_with_tat=tat_any, clusters_majority_tat=tat_maj,
                         clusters_all_tat=tat_all,
                         share_any=round(100*tat_any/len(cl), 1),
                         share_majority=round(100*tat_maj/len(cl), 1),
                         share_all=round(100*tat_all/len(cl), 1),
                         single_state_clusters=pure, largest=sizes[0], sizes=sizes))
    print(f"  >={thr:3d}% identity: {len(cl):3d} clusters, largest {sizes[0]:2d}; "
          f"Tat share any {100*tat_any/len(cl):5.1f}%  majority {100*tat_maj/len(cl):5.1f}%  "
          f"all {100*tat_all/len(cl):5.1f}%  (sizes sum {sum(sizes)})")

# ---------- taxonomy grouping ----------
RANK = re.compile(r"(aceae|ales|ineae|etes|etia|aerae|ota|bacteria|bacterium)$")
def genus(org):
    o = org.replace("unclassified ", "").strip()
    if not o: return None
    t = o.split()[0]
    if RANK.search(t) or not t[:1].isupper(): return None
    return t

gen = defaultdict(list)
unresolved = []
for i in ids:
    g = genus(meta[i]["organism"]) if i in meta else None
    (gen[g] if g else unresolved).append(i) if g else unresolved.append(i)

named_ids = [i for g in gen for i in gen[g]]
assert len(named_ids) + len(unresolved) == 98
tax = dict(
    n_named_genera=len(gen),
    precursors_in_named_genera=len(named_ids),
    tat_in_named_genera=sum(1 for i in named_ids if route[i] == "Tat"),
    genera_all_tat=sum(1 for g in gen if all(route[i] == "Tat" for i in gen[g])),
    unresolved_precursors=len(unresolved),
    tat_among_unresolved=sum(1 for i in unresolved if route[i] == "Tat"),
)
print(f"\ntaxonomy: {tax['n_named_genera']} named genera covering "
      f"{tax['precursors_in_named_genera']} precursors "
      f"({tax['tat_in_named_genera']} Tat); "
      f"{tax['unresolved_precursors']} precursors have no genus-level name "
      f"({tax['tat_among_unresolved']} Tat)")

out = dict(
    n=len(ids), n_tat=n_tat, n_sec=len(ids)-n_tat,
    pairwise=dict(n_pairs=len(vals), median_identity=round(med, 2),
                  max_identity=round(vals[-1], 2),
                  min_identity=round(vals[0], 2)),
    sequence_clusters=seq_rows,
    taxonomy=tax,
    tip_share=round(100*n_tat/len(ids), 1),
    note=("Descriptive only. Sequence clusters are computed from the 70-residue "
          "deposited N-termini, which largely consist of the signal peptide that "
          "determines the Tat/Sec call, so cluster structure is confounded with "
          "the character. No corrected significance test is derived from either "
          "grouping."),
)
with open(TABLES + "independence.json", "w") as f:
    json.dump(out, f, indent=1)
print("\nwrote independence.json")
