

> **SUPERSEDED IN PART.** This file is a working record kept for provenance. Three
> things in it are withdrawn and are NOT claims of the final manuscript:
> (1) the composition-matched null, which is not a shuffled set;
> (2) the Pseudomonadota secretome background (14/150), which cannot be separated
>     from that file, and every figure computed against it;
> (3) the phylogenetic correction by Fitch parsimony (9 units, 5 Tat, 7.31-fold,
>     p = 2.5e-4) and the "one dominant clade" reading, which are uninterpretable
>     because the tree was built from the signal peptides being classified, and
>     whose published unit sizes sum to 97 of 98 tips.
> Any statement below that relies on any of the three — including kill-condition
> verdicts about a single-clade artifact, "five independent origins", and the
> cassette result's collapse "under Fitch parsimony" — is superseded. See
> REPRODUCING_THE_NUMBERS.md sections 3, 4, 6 and 7, and the manuscript.

> **Note added 30 November 2026.** A working record kept as the project ran.
> Where it disagrees with the manuscript, the
> manuscript is current: a third secretome background and a composition-matched
> null recorded here were withdrawn during independent review (see
> `REPRODUCING_THE_NUMBERS.md` section 3), so references below to *three*
> backgrounds should read as two.

# Complete results — Tat export of bufferin-2 precursors in Planctomycetota
Compiled 2026-11-27. Every number, control, error and gap from the whole project.

---

## 1. The claim

The bufferin papers and the 2025 MNIO review describe bufferin precursors as
Sec-exported and treat that as a defining feature of the family. In
Planctomycetota they are not. 69 of 98 Buf2 precursors carry Tat signal
peptides, against 7.60% of a random Planctomycetota secretome. Outside
Planctomycetota the same family is 96.7% Sec, so the published claim holds
everywhere it was tested.

This is a prediction from sequence. No protein was localised and no cell was
grown.

---

## 2. Primary numbers

All SignalP 6.0, organism Other, short output, fast mode. Tat share is among
signal-peptide-bearing proteins; every bufferin arm was 100% signal-bearing.

| Arm | n | Tat | % |
|---|---|---|---|
| Buf2 Planctomycetota | 98 | 69 | **70.41** |
| Buf2 Acidobacteriota | 83 | 17 | 20.48 |
| Buf2 Verrucomicrobiota | 49 | 4 | 8.16 |
| Buf2 other phyla | 990 | 33 | 3.33 |
| Buf1 other phyla | 1000 | 13 | 1.30 |
| background Planctomycetota | 171 | 13 | 7.60 |
| background Pseudomonadota | 150 | 14 | 9.33 |
| background Acidobacteriota | 377 | 37 | 9.81 |

Subclass within the 98: Tat/SPI 35, Tat/SPII 34, Sec/SPII 20, Sec/SPI 9.
54 of 98 (55%) are predicted lipoproteins, against about 16% for Buf2 overall
as reported in the 2025 review.

### Contrasts

- Taxon fold: **21.1x** (95% CI 14.8–30.3, p = 7.1e-60)
- Against its own phylum background: **9.3x** (p = 1.9e-27)
- Outside Planctomycetota the family is Tat-*depleted*: 0.36x (p = 0.0029)
- The three phylum backgrounds are mutually indistinguishable (all pairwise p > 0.5)
- Acidobacteriota: 2.09x (CI 1.24–3.52, p = 0.0129)
- MNIO co-occurrence: 16/19 vs 16.0%, fold 5.27, p = 1.9e-10
- Host breadth: 5 of 6 orders [NOT REPORTED in the manuscript; no valid test, the orders are not independent] (breadth, not origin count — HGT not excluded)

---

## 3. Kill conditions — eight tested

1. SignalP calls them Sec — **No.** 69/98 Tat, zero "Other".
2. Already published — **No.** See section 6.
3. Tat machinery absent — **No.** TatC in 1,187/1,219 genomes (97.4%), TatA/B/E 96.6%.
4. Single-clade artifact — **No.** 9 independent units, 5 Tat.
5. Host proteome is Tat-rich — **No.** Three backgrounds, all 7.6–9.8%.
6. Property of the family not the clade — **No, and reversed.** Tat-depleted elsewhere.
7. PVC-wide rather than Planctomycetota-specific — **No.** Verrucomicrobiota at background.
8. The twin-arginine is incidental — **Partly met only.** The h-region test
   confirms (section 4), the c-region test does not (section 5).

### Isolate vs MAG — the strongest control

| Source | n | Tat | % |
|---|---|---|---|
| **Cultured isolates** | 22 | **22** | **100.0** |
| MAGs | 76 | 47 | 61.8 |

Fisher exact p = 0.000153. Isolates vs phylum background: 13.2x, p = 3.0e-20.
Across ~17 genera. If assembly artifacts drove the signal, complete genomes
would show fewer Tat calls; they show more, all of them. Implies the 29 Sec
calls may be the artifacts — every one is in a MAG.

### Genome-matched Tat machinery

The 98 proteins map to 100 source assemblies via NCBI Identical Protein Groups.
Of the assemblies checkable, **TatC was found in 36/36**. About 64 MAG source
assemblies could not be checked. 2 proteins have no assembly link.

---

## 4. Second axis: h-region hydrophobicity — CONFIRMED

Because the regex `RR.F` reproduces SignalP on all 98 with 100% concordance
(69 hit, 29 miss, zero disagreements), SignalP's call on this set is
motif-driven — so any other property of the signal peptide is an axis SignalP
did not use.

Tat h-regions are less hydrophobic than Sec h-regions, and this is causal:
Cristobal, de Gier, Nielsen & von Heijne (1999) converted the TorA Tat signal
peptide into a Sec-targeting one purely by raising h-region hydrophobicity.

Max mean Kyte-Doolittle over a sliding 9-residue window, first 40 residues:

| Group | n | h-region KD | p vs other-phyla Sec |
|---|---|---|---|
| Planctomycetota Buf2, Tat | 69 | **1.961** | 4.7e-20 |
| Planctomycetota Buf2, Sec | 29 | 2.275 | 0.948 (ns) |
| other-phyla Buf2, Tat | 33 | 2.068 | 1.1e-05 |
| other-phyla Buf2, Sec | 957 | 2.278 | — |

**The decisive control:** Planctomycetota *Sec* signal peptides are
indistinguishable from Sec signal peptides of the same family in every other
phylum — difference 0.004 KD units, p = 0.948. A phylum-wide compositional or
GC effect would have shifted that arm too. It did not move at all.

The effect runs *against* the selection bias: the regex requires a hydrophobic
F at RR+3, at the n/h boundary, which biases measured hydrophobicity upward.
Robust across windows 7, 9, 11, 13 (diff -0.41 to -0.32, all p < 1e-19).

Corroborative but entangled with the motif, so not counted: n-region length,
Planct Tat 16.4 vs Planct Sec 8.9 vs other-phyla Sec 10.2 (p = 2.5e-29).

---

## 5. Third axis: c-region charge — DID NOT CONFIRM

| Group | n | c-region net charge | % charge >= +2 |
|---|---|---|---|
| Planctomycetota Buf2, Tat | 69 | **-0.087** | 0.0% |
| Planctomycetota Buf2, Sec | 29 | +0.069 | 0.0% |
| other-phyla Buf2, Tat | 33 | +0.091 | 3.0% |
| other-phyla Buf2, Sec | 957 | -0.096 | 0.2% |

Planct Tat vs Planct Sec: diff -0.156, p = 0.747, **wrong direction**.
Positive control (other-phyla Tat vs Sec): +0.187, p = 0.018, **confirms**.
So the method detects the signature where it exists and did not find it here.
None of the 69 reaches the +2 charge the literature describes.

The proxy is weak and unstable — with no cleavage sites available, the c-region
was approximated as 8 residues after the h-region, and the sign of the effect
flips between a 5-residue window (p = 0.0002) and a 12-residue window
(p = 0.692). 54 of 98 are predicted lipoproteins, which end in a lipobox rather
than a conventional c-region.

**Standing:** one biophysical axis supports the assignment, a second is
inconclusive. The "two independent axes agree" framing of 24 November is retired.

---

## 6. Novelty — established positively, not by absence

- **Leprevost et al., PNAS 2024** states the opposite. Its own distribution
  survey lists the retrieved sequences as widely distributed through
  Pseudomonadota, Terrabacteria, Myxococcota, Fibrobacteres/Chlorobi/
  Bacterioidetes and Planctomycetes/Verrucomicrobia — so the authors held
  Planctomycetota sequences and never broke signal-peptide class out by phylum.
- **2025 MNIO review (PMC12452194)** says precursors of most MNIO-modified RiPPs
  carry N-terminal Sec-dependent signal peptides, calls that a rare feature
  among bacterial RiPPs, and says the signal peptide directs the precursor to
  the Sec machinery. It predicts signal peptides with **SignalP 6** — the same
  tool — and reports Sec only, pooled across taxa rather than split by phylum.
  **Tat and twin-arginine appear nowhere in it.** Planctomycetota and PVC are
  never mentioned; the only trace is a figure legend with an AlphaFold model of
  a TIGR04222 protein from *Pirellula staleyi*. Both halves of the article were
  checked.
  92% of published Buf2 precursors carry the cassette, 98% of NCBI BufA2
  entries do, and three sequences are byte-identical to published entries.

---

## 7. Errors found and corrected (kept in the record)

- **Dereplication is not phylogenetic correction.** A cassette association at
  p = 1.1e-04 collapsed to p = 0.902 under Fitch parsimony. Withdrawn.
- **Taxonomy misclassification, three rounds.** Final fix replaced the genus
  pattern with authoritative NCBI name sets (29 Planctomycetota, 18
  Verrucomicrobiota, 24 Acidobacteriota). Independently reproduced today by ID
  intersection: exactly 10 sequences moved, all Tat, giving 33/990 = 3.33%.
- **Control-set mismatch.** `gene_exact:napA` returned P0AE22 = AphA, an acid
  phosphatase, not NapA. Caught by a length check (237 aa vs ~828 expected).
  Real NapA is P33937, Tat at likelihood 1.00. Validation stands at 15/15 and 10/10.
- **The first claim collapsed entirely.** The "new family" was Buf2, already
  published. Database absence was treated as novelty. That was the root error.
- **SPI/SPII subclass discrepancy, unresolved.** Two SignalP runs disagree on
  lipoprotein subclass for 6 of the 10 overlapping sequences while agreeing on
  route for all 10. The Tat total of 69 is unaffected; the 35/34 split may be
  off by up to 6.
- **TatP 1.0 matched only 6/98** — its regex requires a second hydrophobic
  position and these are R-R-x-F-[polar]. Not cited as independent confirmation.
  [SUPERSEDED: the manuscript retracts this explanation; a pattern requiring the
  canonical ordering matches 0 of 98, and the rule TatP actually applied was not
  recorded.]

---

## 8. What is NOT established

- Whether Tat export is functionally required. Prediction only.
- Why. Copper loading before export is a guess.
- Whether the Acidobacteriota signal represents independent origins.
- The c-region question, now open rather than unasked.
- DUF2063 partner check (needs hmmsearch + Pfam-A).
- Tat machinery in the ~64 MAG source assemblies.
- The 2 proteins with no assembly link.
- No phylogenetic analysis on the Acidobacteriota arm.

---

## 9. What remains runnable

1. **Re-run SignalP 6.0 on the 98 with cleavage sites preserved.** Highest value.
   Converts section 5 from a failed proxy into a real test that can fail properly.
2. DUF2063 check — blocked, needs Pfam-A and network.
3. MAG Tat machinery — blocked, needs downloads.
4. **[DONE 2026-11-27 — resolved, but not as hoped; see analysis_record.md.] Open the P. limnophila supplementary PDF and search for `Plim_3266`.**
   Ten seconds, and it is the only route to experimental evidence without a lab.
   WP_013111510.1 = Plim_3266 = D5STQ0, 153 aa, predicted signal peptide 1-42.
   File: `41467_2017_BFncomms14853_MOESM2888_ESM.pdf` (Nat Commun 8:14853).
   PXD005738 is a PARTIAL submission, so PRIDE has no protein list to query.
5. The *tat* knockout or RR→KK in a live strain. Not computational — but
   **gene deletion is published and working in P. limnophila**, which carries
   Plim_3266. Other candidates: *Blastopirellula marina*, *Gimesia* spp.,
   *Frigoriglobus tundricola*.

---

## 10. Files

The data, code and figures behind every number above are deposited under
`data/`, `code/` and `figures/`. Working notes cited earlier in this record
(`TAT_HYPOTHESIS.md`, `HARDENING_2026-11-22.md`, `BGC_INTEGRITY.md`,
`acido_background_v2.md`, `tat_machinery_genome_matched.md` and the outreach
audit) were superseded by this file and by `analysis_record.md`, and are not
deposited.
