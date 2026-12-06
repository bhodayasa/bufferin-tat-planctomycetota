#!/usr/bin/env python3
"""tat_machinery.py -- check that the genomes encode a Tat translocase.

A Tat signal peptide is only meaningful if the cell has the machinery to read
it. If a large share of Planctomycetota genomes lacked TatC, the signals
would be vestigial and the result would not stand.

Searches Pfam TatA_B_E (PF02416) and TatC (PF00902) against the proteomes
from the previous step and reports the fraction of genomes carrying each.
TatC present in a large majority supports the result; TatC largely absent
would not.

Writes tat_machinery.tsv and tat_machinery.txt.
"""
import os, sys, glob, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ov_lib import log, which, run, find_pfam, extract_profiles

WANT = {"TATA_B_E": "TatA/B/E", "PF02416": "TatA/B/E",
        "TATC": "TatC",         "PF00902": "TatC"}

def main():
    if which("hmmsearch") is None:
        log("PHASE 2 SKIPPED: hmmsearch not on PATH (conda activate antismash)")
        return 2
    pfam = find_pfam()
    if pfam is None:
        log("PHASE 2 SKIPPED: could not locate Pfam-A.hmm")
        return 2
    faas = sorted(glob.glob("proteomes/*.faa"))
    if not faas:
        log("PHASE 2 SKIPPED: no proteomes/ yet (phase 1 must run first)")
        return 2
    log(f"PHASE 2  proteomes: {len(faas):,}   Pfam: {pfam}")

    os.makedirs("tatmach", exist_ok=True)
    hmm = "tatmach/tat.hmm"
    found = extract_profiles(pfam, WANT.keys(), hmm)
    log(f"         profiles extracted: {sorted(found)}")
    if not found:
        log("PHASE 2 FAILED: neither TatA_B_E nor TatC found in Pfam-A.")
        return 1

    # one combined FASTA keyed by genome, so a single hmmsearch does the lot
    comb = "tatmach/all_proteomes.faa"
    if not os.path.isfile(comb):
        with open(comb, "w") as out:
            for f in faas:
                acc = os.path.basename(f)[:-4]
                for ln in open(f):
                    if ln.startswith(">"):
                        out.write(f">{acc}|{ln[1:].split()[0]}\n")
                    else:
                        out.write(ln)
        log("         combined FASTA written")

    dom = "tatmach/tat.domtbl"
    if not os.path.isfile(dom):
        log("         hmmsearch running (--cut_ga) ...")
        r = run(["hmmsearch", "--domtblout", dom, "--cut_ga", "--cpu", "4",
                 "-o", os.devnull, hmm, comb])
        if r.returncode != 0:
            log("         --cut_ga failed, retrying with -E 1e-5")
            r = run(["hmmsearch", "--domtblout", dom, "-E", "1e-5", "--cpu", "4",
                     "-o", os.devnull, hmm, comb])
            if r.returncode != 0:
                log("PHASE 2 FAILED: " + (r.stderr or "")[:300])
                return 1

    hits = collections.defaultdict(set)   # genome -> {TatC, TatA/B/E}
    for ln in open(dom):
        if ln.startswith("#"):
            continue
        p = ln.split()
        target, query = p[0], p[3]
        fam = WANT.get(query.upper()) or WANT.get(p[4].upper().split(".")[0])
        if fam is None:
            continue
        hits[target.split("|")[0]].add(fam)

    n = len(faas)
    genomes = [os.path.basename(f)[:-4] for f in faas]
    tatc = sum(1 for g in genomes if "TatC" in hits.get(g, ()))
    tata = sum(1 for g in genomes if "TatA/B/E" in hits.get(g, ()))
    both = sum(1 for g in genomes if {"TatC", "TatA/B/E"} <= hits.get(g, set()))
    neither = n - sum(1 for g in genomes if hits.get(g))

    with open("tat_machinery.tsv", "w") as fh:
        fh.write("genome\ttatC\ttatA_B_E\n")
        for g in genomes:
            h = hits.get(g, set())
            fh.write(f"{g}\t{int('TatC' in h)}\t{int('TatA/B/E' in h)}\n")

    lines = [
        "PHASE 2 - Tat machinery in Planctomycetota genomes",
        f"  genomes searched        : {n:,}",
        f"  with TatC   (PF00902)   : {tatc:,} ({100*tatc/n:.1f}%)",
        f"  with TatA/B/E (PF02416) : {tata:,} ({100*tata/n:.1f}%)",
        f"  with both               : {both:,} ({100*both/n:.1f}%)",
        f"  with neither            : {neither:,} ({100*neither/n:.1f}%)",
        "",
    ]
    if tatc / n >= 0.80:
        lines.append("  VERDICT: PASS. The machinery is there, so a Tat signal")
        lines.append("  on a bufferin is readable by the cell.")
    elif tatc / n >= 0.50:
        lines.append("  VERDICT: PARTIAL. Tat is common but not universal. The")
        lines.append("  claim must be restricted to genomes that encode TatC,")
        lines.append("  and phase 4 should be re-run on that subset only.")
    else:
        lines.append("  VERDICT: FAIL. Most of these genomes cannot run Tat.")
        lines.append("  A Tat-like signal peptide in a cell with no translocase")
        lines.append("  is not evidence of Tat export. STOP and rethink before")
        lines.append("  showing anyone the 8.8x figure.")
    txt = "\n".join(lines)
    open("tat_machinery.txt", "w").write(txt + "\n")
    log(txt)
    return 0

if __name__ == "__main__":
    sys.exit(main())
