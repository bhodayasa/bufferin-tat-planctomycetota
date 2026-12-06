#!/usr/bin/env python3
"""motif_scan.py -- test whether a shared motif exceeds a composition null.

In 225 cysteine-rich peptides of about 60 residues, some k-mers are shared
between genomes by chance, and the more skewed the composition the more often
that happens. An observation that CKGQGGC appears in three genomes is
therefore not evidence on its own: a set rich in cysteine, glycine and lysine
will produce k-mers rich in cysteine, glycine and lysine.

So the shared k-mers are compared against an empirical null built by
shuffling the residues within each peptide. Shuffling preserves each
peptide's own amino-acid composition and length exactly and destroys only the
order. A motif is reported only if it is shared across more genomes than
shuffling produces.

The peptides sharing each significant motif are also grouped, so the
alignment can be inspected directly rather than through the p value alone.

Usage
-----
  python3 motif_scan.py --candidates mnio_filt/candidates.tsv \
      --metadata main/kept_genomes.tsv --out-dir motifs
"""
import argparse
import csv
import gzip
import os
import random
from collections import Counter, defaultdict

csv.field_size_limit(1 << 24)


def load_candidates(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = []
    for r in rows:
        aa = (r.get("aa") or "").strip().upper()
        acc = (r.get("accession") or "").strip()
        if len(aa) < 12 or not acc:
            continue
        out.append({
            "acc": acc, "aa": aa,
            "contig": r.get("contig", ""),
            "frame_class": r.get("frame_class", ""),
            "dist": r.get("dist_to_anchor", ""),
            "cys_core": r.get("cys_core", ""),
        })
    return out


def load_taxonomy(path):
    """accession -> (genus, family). Tolerates gzip and column variation."""
    tax = {}
    if not path or not os.path.exists(path):
        return tax
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        try:
            header = next(rdr)
        except StopIteration:
            return tax
        ix = {c.strip().lower(): i for i, c in enumerate(header)}
        acc_i = next((ix[c] for c in ("accession", "acc", "assembly")
                      if c in ix), 0)
        gen_i = ix.get("genus")
        fam_i = ix.get("family")
        tax_i = ix.get("gtdb_taxonomy")
        for row in rdr:
            if len(row) <= acc_i:
                continue
            acc = row[acc_i].strip()
            for pre in ("RS_", "GB_"):
                if acc.startswith(pre):
                    acc = acc[len(pre):]
            genus = fam = ""
            if gen_i is not None and len(row) > gen_i:
                genus = row[gen_i].strip()
            if fam_i is not None and len(row) > fam_i:
                fam = row[fam_i].strip()
            if (not genus or not fam) and tax_i is not None \
                    and len(row) > tax_i:
                for part in row[tax_i].split(";"):
                    part = part.strip()
                    if part.startswith("g__") and not genus:
                        genus = part[3:]
                    elif part.startswith("f__") and not fam:
                        fam = part[3:]
            tax[acc] = (genus, fam)
    return tax


def informative(kmer, min_distinct, max_single_frac):
    c = Counter(kmer)
    if len(c) < min_distinct:
        return False
    if max(c.values()) / len(kmer) > max_single_frac:
        return False
    return True


def count_kmers(peps, k, min_distinct, max_single_frac, by="acc"):
    """kmer -> set of group keys (accessions or genera)."""
    hits = defaultdict(set)
    for p in peps:
        aa, key = p["aa"], p[by]
        if not key:
            continue
        seen = set()
        for i in range(len(aa) - k + 1):
            km = aa[i:i + k]
            if km in seen:
                continue
            seen.add(km)
            if not informative(km, min_distinct, max_single_frac):
                continue
            hits[km].add(key)
    return hits


def null_distribution(peps, k, min_distinct, max_single_frac, by,
                      n_shuffle, rng):
    """For each shuffle, the best 'shared across N groups' a k-mer gets."""
    best = []
    shadow = [{"aa": p["aa"], "acc": p["acc"], "genus": p.get("genus", "")}
              for p in peps]
    for _ in range(n_shuffle):
        for s, p in zip(shadow, peps):
            chars = list(p["aa"])
            rng.shuffle(chars)
            s["aa"] = "".join(chars)
        hits = count_kmers(shadow, k, min_distinct, max_single_frac, by)
        best.append(max((len(v) for v in hits.values()), default=0))
    return best


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--k", default="6,7,8")
    ap.add_argument("--group-by", choices=["acc", "genus"], default="acc")
    ap.add_argument("--min-groups", type=int, default=2)
    ap.add_argument("--min-distinct", type=int, default=4,
                    help="min distinct residues for a k-mer to count")
    ap.add_argument("--max-single-frac", type=float, default=0.5,
                    help="reject a k-mer dominated by one residue")
    ap.add_argument("--shuffles", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    rng = random.Random(args.seed)

    peps = load_candidates(args.candidates)
    tax = load_taxonomy(args.metadata)
    for p in peps:
        g, f = tax.get(p["acc"], ("", ""))
        p["genus"], p["family"] = g, f
    n_tax = sum(1 for p in peps if p["genus"])
    print(f"peptides            : {len(peps):,}")
    print(f"genomes             : {len({p['acc'] for p in peps}):,}")
    if tax:
        print(f"taxonomy joined     : {n_tax:,}/{len(peps):,} "
              f"({len({p['genus'] for p in peps if p['genus']}):,} genera)")
    elif args.group_by == "genus":
        print("no taxonomy loaded -- falling back to grouping by genome")
        args.group_by = "acc"
    print(f"grouping by         : "
          f"{'genus' if args.group_by == 'genus' else 'genome'}")
    print(f"shuffles per k      : {args.shuffles}", flush=True)

    ks = [int(x) for x in args.k.split(",") if x.strip()]
    all_sig = []
    for k in ks:
        obs = count_kmers(peps, k, args.min_distinct,
                          args.max_single_frac, args.group_by)
        if not obs:
            print(f"\nk={k}: no informative k-mers")
            continue
        null = null_distribution(peps, k, args.min_distinct,
                                 args.max_single_frac, args.group_by,
                                 args.shuffles, rng)
        nmax = max(null) if null else 0
        nmean = sum(null) / len(null) if null else 0.0
        obs_max = max(len(v) for v in obs.values())
        print(f"\nk={k}")
        print(f"  informative k-mers  : {len(obs):,}")
        print(f"  observed best spread: {obs_max} groups")
        print(f"  shuffled best spread: mean {nmean:.2f}, max {nmax}")

        # a motif is significant if shuffling never reached its spread
        thresh = max(args.min_groups, nmax + 1)
        sig = {km: v for km, v in obs.items() if len(v) >= thresh}
        p_emp = (sum(1 for b in null if b >= obs_max) + 1) / (len(null) + 1)
        print(f"  significance cut    : >= {thresh} groups "
              f"(empirical p for the best observed motif: {p_emp:.3g})")
        print(f"  motifs above cut    : {len(sig):,}")
        for km, v in sorted(sig.items(), key=lambda kv: -len(kv[1]))[:12]:
            print(f"    {km:<10} {len(v)} groups  "
                  f"{', '.join(sorted(v)[:4])}"
                  f"{' ...' if len(v) > 4 else ''}")
        for km, v in sig.items():
            all_sig.append((k, km, v))

    if not all_sig:
        print()
        print("No motif beat the shuffled null. That is a real answer:")
        print("the shared Cys patterns in this set are explained by the")
        print("peptides' own composition. Report it that way -- it is the")
        print("honest outcome and it is still worth a sentence in a paper.")
        print()
        print("It does not rule out a real family: shuffling within each")
        print("peptide is a strict null for a set this small. A weaker")
        print("but still useful check is whether any motif recurs across")
        print("GENERA rather than genomes (--group-by genus).")
        return

    # group peptides that share a significant motif
    pep_motifs = defaultdict(set)
    for k, km, _v in all_sig:
        for i, p in enumerate(peps):
            if km in p["aa"]:
                pep_motifs[i].add(km)

    # single-linkage over shared motifs, which is fine at this scale
    parent = {i: i for i in pep_motifs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    by_motif = defaultdict(list)
    for i, ms in pep_motifs.items():
        for m in ms:
            by_motif[m].append(i)
    for members in by_motif.values():
        r0 = find(members[0])
        for m in members[1:]:
            parent[find(m)] = r0

    groups = defaultdict(list)
    for i in pep_motifs:
        groups[find(i)].append(i)

    rows = []
    print()
    print("MOTIF GROUPS")
    for gi, (root, idxs) in enumerate(
            sorted(groups.items(), key=lambda kv: -len(kv[1])), 1):
        accs = {peps[i]["acc"] for i in idxs}
        gen = {peps[i]["genus"] for i in idxs if peps[i]["genus"]}
        motifs = set()
        for i in idxs:
            motifs |= pep_motifs[i]
        print(f"\n  group {gi}: {len(idxs)} peptides, {len(accs)} genomes, "
              f"{len(gen) or '?'} genera")
        print(f"    motifs: {', '.join(sorted(motifs)[:6])}"
              f"{' ...' if len(motifs) > 6 else ''}")
        for i in sorted(idxs, key=lambda j: -len(peps[j]["aa"])):
            p = peps[i]
            print(f"    {p['acc']:<18}{p['genus'][:14]:<15}"
                  f"{p['frame_class']:<11}{p['aa']}")
            rows.append({
                "group": gi, "accession": p["acc"], "genus": p["genus"],
                "family": p.get("family", ""), "contig": p["contig"],
                "frame_class": p["frame_class"],
                "dist_to_anchor": p["dist"], "cys_core": p["cys_core"],
                "len_aa": len(p["aa"]),
                "motifs": ";".join(sorted(pep_motifs[i])),
                "aa": p["aa"],
            })

    out = os.path.join(args.out_dir, "motif_groups.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()),
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print()
    print(f"wrote {out}")
    print()
    print("WHAT THIS DOES AND DOES NOT SHOW")
    print("  Beating the shuffled null means the ORDER of residues is")
    print("  shared, not just the composition. That is evidence of common")
    print("  ancestry or common function.")
    print("  It does NOT show the peptide is made, modified, or exported.")
    print("  The claim it supports is: a conserved peptide motif recurring")
    print("  in MNIO loci across multiple genomes. Check the group against")
    print("  NCBI nr by hand before you write it down -- a BLAST hit to a")
    print("  characterised protein would end the story quickly, and it is")
    print("  better to find that out yourself than in review.")


if __name__ == "__main__":
    main()
