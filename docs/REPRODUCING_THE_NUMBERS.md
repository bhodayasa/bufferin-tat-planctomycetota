# Reproducing the numbers in the preprint from these files

Eight sections. The first two cover points where a direct read of the deposited
tables will not give the published figure; both of those are deliberate and
reproducible. The remaining six document material that was withdrawn, numbers
that are hardcoded and cannot be rechecked, and the figure renumbering.

## 1. The other-phyla comparison set is 990, not 1,000

`data/signalp/signalp_buf2_other_sample.tsv` holds 1,000 rows and 43 Tat
calls (4.30%). The preprint reports 33 of 990 (3.33%).

Ten of the 1,000 sampled sequences are also members of the 98-sequence
Planctomycetota Buf2 set, so leaving them in would put Planctomycetota
sequences on both sides of the taxon comparison. All ten are Tat-assigned.
They are listed in `data/tables/planctomycetota_overlap_excluded.tsv`.

To reproduce:

    python3 - <<'PY'
    import csv
    B = "data/signalp/"
    p98 = {r["id"] for r in csv.DictReader(open(B+"signalp_planct_buf2_98.tsv"), delimiter="\t")}
    oth = list(csv.DictReader(open(B+"signalp_buf2_other_sample.tsv"), delimiter="\t"))
    keep = [r for r in oth if r["id"] not in p98]
    tat = sum(r["route"].upper() == "TAT" for r in keep)
    print(tat, "/", len(keep))        # 33 / 990
    PY

## 2. The deposited FASTA files are 70-residue truncations

Every sequence in the five analysis FASTA files (`planct_buf2_auth.faa`,
`buf2_other_sample_1000.faa`, `acido_buf2.faa`, `verruco_buf2.faa`,
`pvc_combined.faa`) is the first 70 residues of its precursor, which is the window the signal-peptide analysis uses. Full lengths
are in `data/tables/metadata.tsv` (Planctomycetota range 88–198, median 148).
SignalP 6.0 therefore **cannot be re-run from this deposit** to reproduce
69/98; the per-sequence calls in `data/signalp/` are deposited instead.

## 3. A background and a null were withdrawn during review

Earlier drafts reported a third secretome background (Pseudomonadota, 14/150)
and a composition-matched null said to be the comparison sequences with residue
order shuffled. Independent review established that the sequences in
`data/sequences/WITHDRAWN_cp_background_1000_NOT_a_shuffled_null.faa` are not a shuffle of any set used here
— 994 of 1,000 begin with methionine and their compositions match nothing in
the comparison sets — and that the Tat count among its signal-peptide-bearing
members (14 of 150) is numerically identical to that third background, which
the provenance records cannot now separate. Both were removed from the
manuscript. `WITHDRAWN_signalp_cp_background_NOT_a_shuffled_null.tsv` is retained for transparency, not as a
control. Note also that the 1.4% figure quoted in earlier drafts was Tat over
all 1,000 rows, 850 of which carry no signal peptide; on the same basis as
every other arm it is 14/150 = 9.3%, which is at background — and is numerically
identical to the withdrawn third background.

## 4. The surviving phylum secretome backgrounds are summary-level only

The preprint cites Planctomycetota 13/171 (7.60%) and Acidobacteriota 37/377
(9.81%); a third, Pseudomonadota 14/150, was withdrawn (section 3). The per-sequence SignalP calls
for these three sets were not retained; only the counts, which are recorded
in `docs/analysis_record.md` and `docs/RESULTS_COMPLETE_2026-11-27.md`.

`data/signalp/WITHDRAWN_signalp_cp_background_NOT_a_shuffled_null.tsv` is the withdrawn null described in
section 3. It is not one of the phylum backgrounds and is not used as a control.

Anyone re-deriving the backgrounds should draw fresh size-matched samples
and run SignalP 6.0 with the settings in the Methods (organism: Other,
short output, fast mode).

## 5. What runs directly from this deposit

    python3 code/run_all.py

runs everything in order and writes the combined output to `docs/run_all_output.txt`.
Individually:

    python3 code/analysis_lineage_permutation_bootstrap.py   # counts, permutation null, bootstrap CIs
    python3 code/analysis_logo_profiles_architecture.py      # logo matrices, profiles, architecture
    python3 code/analysis_hregion.py                         # p = 4.7e-20 and the 7/9/11/13 sweep
    python3 code/analysis_independence.py                    # redundancy clustering, descriptive only
    python3 code/analysis_cregion.py                         # the failed c-region test
    python3 code/make_figure1.py                             # figures/figure1.png and .pdf
    python3 code/f1.py, f2.py, f3.py, f4.py, f567.py        # figures/full_paper/fig1-7
                                                            # (f4.py writes fig5; f567.py writes fig4, fig6, fig7)

Requires numpy, scipy and matplotlib. The seven full-paper PNGs regenerate
bit-identically; the PDFs differ only in the creation timestamp Matplotlib
embeds. The remaining scripts in `code/` are earlier pipeline stages, kept for
reference; they need inputs and external tools that are not deposited here.


## 6. The phylogenetic correction was withdrawn after this file was first written

Earlier versions of the manuscript reported a "phylogenetically corrected"
enrichment of 7.31-fold (5 of 9 Fitch units, p = 2.5e-4), computed by mapping the
binary Tat/Sec character onto a neighbour-joining tree of Poisson-corrected
Smith-Waterman distances over the deposited N-termini.

That figure is withdrawn, for two separate reasons.

1. **It is circular.** The deposited sequences are 70-residue truncations
   consisting largely of the signal peptide that determines the Tat/Sec call. A
   distance matrix over those residues is a distance matrix over the character
   being mapped, so the clade structure is partly manufactured by the character.
   The resulting p value is neither conservative nor anti-conservative; it is
   uninterpretable.

2. **The published unit sizes were wrong.** The sizes reported as
   "62, 26, 2, 2, 1, 1, 1, 1, 1" sum to 97, not 98, and cannot accommodate
   5 Tat units holding 69 tips. Independent re-runs of the clustering recover a
   different partition, and the corrected p value is highly sensitive to the
   topology. The code that produced the published partition is not in this
   deposit and the number could not be reproduced.

No corrected significance test replaces it. `code/analysis_independence.py`
measures the redundancy instead, by single-linkage clustering of pairwise
Smith-Waterman identity at five thresholds and by source-organism taxonomy, and
writes `data/tables/independence.json`. Those groupings are descriptive only, and
the script says so in its own docstring: the sequence clustering carries the same
confound described above, and the taxonomy grouping resolves only 25 of the 98
precursors because 73 source assemblies carry no genus-level name.

What survives is narrower than an earlier draft of this file claimed. Collapsing
each cluster to one observation gives a Tat share that depends on the threshold
and on how a mixed cluster is counted. At thresholds of 70% and above the share
stays near the 70.4% of the raw tip counts under all three counting rules
(71.9-81.5% counting any cluster containing a Tat call, 70.0-75.9% by majority,
68.5-70.8% requiring every member to be Tat). At the 60% threshold there are only
five clusters and the share falls to 60.0%, or 40.0% under the strictest rule, so
the coarsest grouping does not support the claim and is also the least stable.
The number of independent evolutionary origins is not recoverable from these data.

## 7. Five numbers in the paper are not reproducible from this deposit

The per-sequence data behind each of these was not retained, so none can be
rechecked by a reader. All five are declared in the manuscript's Reproducibility
statement.

1. **The two secretome backgrounds** (13/171 Planctomycetota, 37/377
   Acidobacteriota) are hardcoded counts in
   `analysis_lineage_permutation_bootstrap.py` and in the manuscript.
2. **The TatC and TatA/B/E phylum frequencies** (1,187/1,219 = 97.4%; 96.6%)
   appear only in the manuscript and in these docs; no deposited script
   computes them.
3. **The MNIO locus counts** (16 of 19) are hardcoded in
   `analysis_lineage_permutation_bootstrap.py`. No locus-neighbourhood data is
   deposited: `metadata.tsv` has no MNIO-adjacency column.
4. **The genome-matched Tat-machinery result** — 96 of the 98 precursors mapping
   to 100 distinct assemblies, with TatC found in 36 of the 36 that could be
   retrieved. No assembly-accession table is deposited, and `metadata.tsv` has
   no assembly column.
5. **TatP's 6 of 98.** The regular expression used was not recorded, so this is
   not even derivable.

Five further numbers are derivable from the deposited files but are **not**
produced by `python3 code/run_all.py`: the overlap-removed arm (20 of 889 and
the 31.30-fold contrast), the original-sets contrast (58/87 against 43/1,000 and
the 15.50-fold figure, derivable via `data/tables/late_additions.tsv`), the
h-region AUC, the isolate-versus-MAG *p* annotated on Figure 4B, and the
within-phylum c-region *p* annotated on Figure 7A. The last two are written as
text in `code/f567.py` (lines 60 and 142) rather than computed there; the counts
behind both are computed and printed. Apart from those two annotations and the
five hardcoded numbers listed above, everything in Tables 1, 2, 3, 5 and 6 and in
all seven figures is computed from the deposited sequence and SignalP files by
`run_all.py`.

## 8. Figure file names now match the manuscript's figure numbers

In earlier versions `figures/full_paper/figN.png` did not correspond to
"Figure N" in the manuscript. It now does, for N = 1..7. The helical-wheel
figure (formerly fig8, produced by a script named f8.py) was cut from the paper
along with the two cartoon panels of the old Figure 2; both the figure and the
script have been removed from the deposit rather than left orphaned.
