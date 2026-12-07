# Twin-arginine signal peptides on bufferin-2 precursors in Planctomycetota

Data, code and analysis record supporting the preprint:

> Bhoda Y. *Bufferin-2 precursors in Planctomycetota are predicted to carry twin-arginine signal
> peptides, departing from the Sec-dependent export described for the family.*
> bioRxiv [DOI to be assigned].

Archived with a DOI at Zenodo: [doi:10.5281/zenodo.24912717](https://doi.org/10.5281/zenodo.24912717).

**Author:** Yash Bhoda, The Woodlands High School, The Woodlands, Texas, USA — ORCID [0009-0009-5461-1791](https://orcid.org/0009-0009-5461-1791)
**Contact:** yash.r.bhoda@gmail.com
**Licence:** code MIT, data and documents CC BY 4.0

---

## Summary

Bufferins are copper-chelating RiPP metallophores. Published descriptions of the
family report Sec-dependent signal peptides on their precursors. This deposit
supports the finding that in Planctomycetota, 69 of 98 bufferin-2 precursors are
instead predicted twin-arginine translocation substrates (70.4%), against 7.6%
of a random Planctomycetota secretome, while the same family in other phyla is
Tat-depleted at 3.3%.

**This is a prediction from sequence, not a demonstration of export.** No protein
was localised and no cell was cultured.

| Arm | n | Tat | % |
|---|---|---|---|
| Buf2 Planctomycetota | 98 | 69 | 70.4 |
| Buf2 Acidobacteriota | 83 | 17 | 20.5 |
| Buf2 Verrucomicrobiota | 49 | 4 | 8.2 |
| Buf2 other phyla | 990 | 33 | 3.3 |
| Buf1 other phyla | 1000 | 13 | 1.3 |
| background Planctomycetota | 171 | 13 | 7.6 |
| background Acidobacteriota | 377 | 37 | 9.8 |

Cultured isolates are 22 of 22 Tat and metagenome-assembled genomes 47 of 76,
Fisher exact p = 1.5e-4. The effect is strongest where assembly quality is
highest, which is the opposite of the direction an assembly artefact would
produce.

## Layout

```
data/sequences/       protein FASTA for every arm whose sequences were retained
                      (the Buf1 comparison arm has SignalP calls but no retained FASTA)
data/signalp/         SignalP 6.0 route and class assignments per arm
data/tables/          host metadata (isolate/MAG flag; no assembly accessions),
                      motif annotations, and the JSON written by the analyses
code/                 genome-mining pipeline and downstream analysis
figures/              standalone summary figure (figure1.png/.pdf), not a manuscript figure
figures/full_paper/   the manuscript's seven figures, PNG and vector PDF
docs/                 full analysis record, including a test that failed
```

| File | Contents |
|---|---|
| `data/sequences/planct_buf2_auth.faa` | the 98 Planctomycetota Buf2 precursors |
| `data/signalp/signalp_planct_buf2_98.tsv` | per-sequence SignalP class and route |
| `data/tables/metadata.tsv` | host organism, family, length, cassette count, isolate flag |
| `code/find_precursors.py` | six-frame ORF recovery from cluster regions |
| `code/analysis_hregion.py` | h-region hydrophobicity test (confirmed) |
| `code/analysis_cregion.py` | c-region charge test (did not confirm) |
| `docs/analysis_record.md` | complete record: every number, control and error |
| `docs/REPRODUCING_THE_NUMBERS.md` | what `run_all.py` computes, and what it does not |

## Reproducing

    python3 code/run_all.py

Requires Python 3 with NumPy, SciPy and Matplotlib. This runs the five analyses,
the standalone summary figure, then the five full-paper figure scripts, in order,
and writes their combined output to `docs/run_all_output.txt`. Every path is
resolved relative to this package, so it runs from any working directory.

Two limits apply before anything is re-run:

* The deposited FASTA files are 70-residue N-terminal truncations, so SignalP
  cannot be re-run from them. SignalP 6.0 is also not redistributable and must
  be obtained separately from DTU. Its per-sequence calls are deposited instead,
  so every downstream analysis runs without it.
* A secretome background and a composition-matched null reported in earlier
  drafts were withdrawn during independent review.

Both points are set out in `docs/REPRODUCING_THE_NUMBERS.md`, together with the
five numbers that are hardcoded rather than computed, the five that are
derivable from the deposited files but not produced by `run_all.py`, and the two
places where a direct read of the tables differs from the published figure: the
990 against 1,000 comparison set, and the summary-level phylum backgrounds.

The remaining scripts in `code/` are earlier pipeline stages — antiSMASH
parsing, genome fetching, HMM searches, clustering and triage. They need inputs
and tools that are not part of this deposit and are included for reference
rather than for re-running.

## Analysis and figure scripts

| Script | Produces |
|---|---|
| `analysis_lineage_permutation_bootstrap.py` | per-genus breakdown, 50,000-draw label-permutation null, bootstrap confidence intervals for every contrast, MNIO co-occurrence → `data/tables/stats.json` |
| `analysis_logo_profiles_architecture.py` | position-weight logo matrices, averaged hydropathy profiles with bootstrap bands, n/h/c architecture → `data/tables/seq.json` |
| `analysis_hregion.py` | h-region hydrophobicity and n-region length tests |
| `analysis_cregion.py` | cleavage-site region composition |
| `analysis_independence.py` | sequence-redundancy clustering and taxonomy tabulation → `data/tables/independence.json`. No figure and no significance test. |
| `make_figure1.py` | the standalone summary figure, `figures/figure1.*` |
| `f1.py`, `f2.py`, `f3.py`, `f4.py`, `f567.py`, `style.py` | the manuscript's seven figures, in `figures/full_paper/`. `f4.py` writes fig5; `f567.py` writes fig4, fig6 and fig7. |

Each figure script reads only `stats.json` and `seq.json` plus the deposited
sequence and SignalP tables.

## A negative result is included deliberately

`docs/C_REGION_2026-11-27.md` records a prediction that was stated in advance,
tested, and not confirmed. It is deposited at the same level of detail as the
results that held. `docs/analysis_record.md` likewise records three rounds of a
taxonomic misassignment bug, a control-set error, and an earlier claim that was
withdrawn; the phylogenetic correction once used to justify that withdrawal has
itself since been withdrawn as uninterpretable.
