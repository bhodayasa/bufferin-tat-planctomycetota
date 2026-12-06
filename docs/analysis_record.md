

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

> **Note added 30 November 2026.** This is a working record kept as the project
> ran, and parts of it were superseded. Where it disagrees with the manuscript,
> the manuscript is current — in particular the
> Acidobacteriota background, given here as 18/185, was later redrawn as 37/377.
> The composition-matched null described here was withdrawn during review; see
> `REPRODUCING_THE_NUMBERS.md` section 3.

# Tat export of bufferin-2 precursors in Planctomycetota

Last rewritten 2026-11-22. Supersedes the 2026-11-21 version. Every number
below is SignalP 6.0 unless stated otherwise; the motif rule is retained only
as a historical note.

---

## The claim

**In Planctomycetota, bufferin-2 (Buf2 / BufA2 / Buf_6_12Cys) precursors are
exported through the twin-arginine translocation pathway rather than Sec. The
same protein family is a Sec substrate in every other phylum examined.**

One sentence for a title or abstract:

> Bufferin-2 precursors in Planctomycetota are exported through the
> twin-arginine pathway rather than Sec — 70.4% Tat versus 7.6% of the
> background secretome — a route preference absent from the same family in
> Verrucomicrobiota, Pseudomonadota and every other phylum tested, where
> bufferins are Sec substrates.

---

## Numbers (final, 2026-11-22)

Tat share **among signal-peptide-bearing proteins**. Every bufferin arm is
100% signal-bearing (zero "Other" calls), so this is purely a question of
which route, never whether exported.

| Arm | n | Tat | Tat % |
|---|---|---|---|
| Buf2 Planctomycetota | 98 | 69 | **70.41%** |
| Buf2 Acidobacteriota | 83 | 17 | 20.48% |
| Buf2 Verrucomicrobiota | 49 | 4 | 8.16% |
| Buf2 all other phyla | 990 | 33 | 3.33% |
| Buf1 other phyla | 1000 | 13 | 1.30% |
| background, Planctomycetota | 171 | 13 | 7.60% |
| background, Pseudomonadota | 150 | 14 | 9.33% |
| background, Acidobacteriota | 185 | 18 | 9.73% |

### Family against its own phylum background

| Comparison | Fold | 95% CI | p |
|---|---|---|---|
| Planctomycetota Buf2 vs Planctomycetota background | **9.26** | 5.41–15.86 | 1.9e-27 |
| Acidobacteriota Buf2 vs Acidobacteriota background | 2.11 | 1.14–3.88 | 0.019 |
| Verrucomicrobiota Buf2 vs pooled background | 0.92 | 0.34–2.44 | 1.0 |
| other-phyla Buf2 vs Pseudomonadota background | **0.36** | 0.20–0.65 | 0.0029 |

### Headline contrasts

| Comparison | Fold | 95% CI | p |
|---|---|---|---|
| Planctomycetota Buf2 vs other-phyla Buf2 | **21.12** | 14.75–30.25 | 7.1e-60 |
| Planctomycetota Buf2 vs Verrucomicrobiota Buf2 | 8.62 | 3.34–22.25 | 1.7e-13 |
| Planctomycetota Buf2 vs Acidobacteriota Buf2 | 3.44 | 2.21–5.35 | 1.8e-11 |
| Acidobacteriota Buf2 vs other-phyla Buf2 | 6.14 | 3.58–10.55 | 3.2e-08 |

### The three phylum backgrounds are statistically identical

7.60% vs 9.33% p=0.69; 7.60% vs 9.73% p=0.57; 9.33% vs 9.73% p=1.00.

This matters twice. It shows the ~8–10% Tat share of the secretome is a stable
bacterial baseline rather than something peculiar to one phylum, so the
Planctomycetota 70% is not an artifact of a Tat-heavy host proteome. And it
means the Verrucomicrobiota result can be read against pooled background
without a phylum-matched control of its own.

---

## Kill conditions — eight tested, seven clean, one partly met

Written before the work, each tested:

1. **SignalP calls them Sec.** No. 69/98 Tat, and zero "Other".
2. **Already published.** No paper describes Tat export of bufferins. The
   phylum-level fact is published (see Prior art) and is cited, not claimed.
3. **Tat machinery absent from the host genomes.** No. Phylum-wide, TatC in
   1,187/1,219 genomes (97.4%), TatA/B/E in 1,178 (96.6%).
4. **Single-clade artifact.** No. 9 independent units, 5 of them Tat.
5. **Host proteome is Tat-rich.** No. Three phylum backgrounds, all ~8–10%.
6. **Property of the family, not the clade.** No — and it is the reverse.
   Outside Planctomycetota bufferins are Tat-*depleted* (0.36x background).
7. **PVC-superphylum-wide rather than Planctomycetota-specific.** No.
   Verrucomicrobiota, the sister phylum, sits at background.
8. **The twin-arginine is incidental — these are Sec signal peptides carrying a
   coincidental RR.** Survived, but only on one axis. Their h-regions are
   significantly less hydrophobic than Sec signal peptides of the same family
   (p = 4.7e-20), which is the Sec-avoidance property, and the phylum-level
   confound is excluded at p = 0.95. The companion c-region charge test, run
   2026-11-27, did NOT confirm — see below. This condition is therefore partly
   met, not cleanly survived.

### Genome-matched Tat machinery (2026-11-22)

The 98 Buf2 proteins map to 100 source assemblies via NCBI Identical Protein
Groups (96/98 mapped; VIP08994.1 and WP_145055123.1 have no assembly link).

- 19 of those assemblies are in the local GTDB set: **19/19 have TatC**, 18/19
  have TatA/B/E.
- 17 further source genomes are named isolate species (RefSeq GCF): **17/17
  have an annotated TatC**.
- **36 of 36 source genomes that could be checked are TatC-positive.**

The remaining 64 are MAGs with generic labels ("Planctomycetota bacterium")
and are not in the local set. Checking them needs genome downloads, which the
network allowlist blocks from this environment. Not a gap in the claim —
the phylum-wide rate is 97.4% and every checkable source genome is positive —
but it is a gap in completeness, and it should be stated as such.

---

## Sec-avoidance test — second independent axis (2026-11-24)

A *tat* knockout cannot be simulated, and RR->KK in silico is circular: the
regex `RR.F` reproduces SignalP on all 98 sequences, so removing the RR
collapses the call by construction. But that same fact means **every other
property of the signal peptide is an axis SignalP did not use.**

The h-region of Tat signal peptides is generally less hydrophobic than that of
Sec signal peptides, and this is causal rather than correlative: Cristobal, de
Gier, Nielsen & von Heijne (1999) converted the TorA Tat signal peptide into a
Sec-targeting signal peptide purely by raising its h-region hydrophobicity.
Reduced hydrophobicity is the Sec-avoidance property. This matters because the
twin-arginine motif alone is **not** sufficient evidence of Tat export — twin
arginines are compatible with Sec, and Tat recognition can occur without them
when hydrophobicity is raised.

Prediction stated before running: genuine Tat substrates should show *less*
hydrophobic h-regions than Sec bufferins. Note the regex requires a hydrophobic
F at RR+3, at the n/h boundary, so motif selection biases the measurement
**upward** — a downward result runs against the selection bias.

Max mean Kyte-Doolittle over a sliding 9-residue window, first 40 residues:

| Group | n | h-region KD | p vs other-phyla Sec |
|---|---|---|---|
| Planctomycetota Buf2, Tat | 69 | **1.961** | 4.7e-20 |
| Planctomycetota Buf2, Sec | 29 | 2.275 | 0.948 (ns) |
| other-phyla Buf2, Tat | 33 | 2.068 | 1.1e-05 |
| other-phyla Buf2, Sec | 957 | 2.278 | — |

**The control that carries the weight:** Planctomycetota *Sec* signal peptides
are indistinguishable from Sec signal peptides of the same family in every other
phylum — difference 0.004 KD units, p = 0.948. A phylum-wide compositional or GC
effect would have shifted that arm too. It is not shifted at all, so the effect
is confined to the Tat-called sequences.

Positive control passes: Tat bufferins outside Planctomycetota also show the
signature (p = 1.1e-05), so the method detects it where it is already expected.
Planctomycetota Tat signals are indistinguishable from Tat signals elsewhere
(p = 0.062) — ordinary Tat signal peptides, not Planctomycetota oddities.

Robust across window sizes 7, 9, 11, 13 (diff -0.41 to -0.32, all p < 1e-19).

Corroborative but **partly entangled** with the motif, so not counted as a clean
third axis: n-region length, Planct Tat 16.4 vs Planct Sec 8.9 vs other-phyla
Sec 10.2 (p = 2.5e-29). Direction matches the canonical longer Tat n-region, but
the RR must sit in the n-region, so the two are not independent.

This moves the claim from "one predictor says Tat, driven by a motif" to "two
mechanistically distinct sequence properties agree, one of them a known causal
determinant of pathway choice, with the leading confound excluded." It does not
make it a demonstration.

Detail: `SEC_AVOIDANCE_2026-11-24.md`.

### c-region charge — RUN 2026-11-27, did NOT confirm

The third axis was run and it failed. Planctomycetota Tat c-regions are not more
positive than Sec: -0.087 vs +0.069 against the Planctomycetota Sec arm, p = 0.747
in the wrong direction, and none of the 69 reaches the +2 charge the literature
describes. The positive control did confirm (other-phyla Tat vs Sec, +0.187,
p = 0.018), so the method detects the signature where it exists and did not find
it here.

The proxy is weak: with no cleavage sites in the retained SignalP output, the
c-region was approximated as 8 residues after the h-region, and the sign of the
effect flips between a 5-residue and a 12-residue window. 54 of 98 are predicted
lipoproteins, which end in a lipobox rather than a conventional c-region, so the
proxy likely measures something different in this arm than in the comparison arms.

This does not touch the primary claim — the enrichment, the eight kill conditions,
genome-matched TatC, or the h-region result (p = 4.7e-20, control p = 0.948). It
does retire the "two independent axes agree" framing: a third axis was available,
was run, and did not agree. Correct statement: one biophysical axis supports the
assignment, a second is inconclusive.

Re-running SignalP with cleavage sites preserved is now the highest-value
remaining computation. Detail: `C_REGION_2026-11-27.md`.

---

## Isolate vs MAG control (2026-11-27) — the strongest control in the project

The standing weakness was that the set is MAG-heavy: fragmentary assemblies can
produce truncated or mis-called N-termini, which could manufacture signal-peptide
calls. The `isolate` flag in the roster splits the 98 cleanly.

| Source | n | Tat | % |
|---|---|---|---|
| **Cultured isolates** | 22 | **22** | **100.0** |
| MAGs | 76 | 47 | 61.8 |

Fisher exact, isolates vs MAGs: **p = 0.000153**.
Isolates against the Planctomycetota background (13/171 = 7.60%): **13.2x,
p = 3.0e-20**.

**The direction is what matters.** If assembly artifacts were driving the Tat
signal, the complete verified genomes would carry FEWER Tat calls. They carry
more — every single one. This also implies the 29 Sec calls may themselves be
the artifacts, all of them being in MAGs.

The 22 isolates span roughly 17 genera: *Aureliella*, *Blastopirellula* (3),
*Bremerella* (2), *Frigoriglobus*, *Fuerstiella*, *Gimesia* (3), *Kolteria*,
*Lignipirellula*, *Pirellula*, *Planctomicrobium*, *Planctomyces* (2),
*Planctopirus*, *Polystyrenella*, *Roseimaritima*, *Symmachiella*, *Tautonia*.
Not one clade.

Caveat: cultured Planctomycetota are a biased sample of the phylum, weighted
toward Pirellulaceae and Planctomycetaceae. 17 genera mitigates this; it does
not remove it.

---

## Experimental evidence: the route checked, and where it stands (2026-11-27)

*Planctopirus limnophila* carries one of the 98: **WP_013111510.1 = Plim_3266 =
UniProt D5STQ0**, 153 aa, annotated only "Uncharacterized protein", with a
predicted signal peptide spanning **residues 1-42**. A 42-residue signal peptide
is long, consistent with the canonical Tat architecture. No subcellular
localization is annotated. SignalP calls it Tat here.

This organism matters for three reasons at once: it carries the protein, it is a
cultured isolate, and **published methods exist for gene deletion in it**
(Boedeker et al., Nat Commun 2017). The *tat* knockout is therefore tractable
rather than hypothetical.

That same paper reports a cell-envelope proteome: 24 outer membrane, 24
extracellular, 34 periplasmic, 366 cytoplasmic membrane and 399
unknown-localization proteins. **If Plim_3266 appears in the periplasmic or
extracellular fraction, that is published experimental evidence that a bufferin
is exported** — not evidence of route, since Sec substrates are also cleaved and
also reach the periplasm, but it would convert "predicted signal peptide" into
"observed mature protein in the right compartment".

**Check completed 2026-11-27. Resolved, but not as hoped.**

Supplementary Table 2 was reached and read in full (pages 26-27). It is **not**
the complete proteome. Its own legend reads: "List of typical Gram-negative
proteins identified by our proteomic approach compared to our secretion pathway
prediction (SECPATH, Supplementary Fig. 6) and to the computational analysis by
Speth et al. 2012. Localization prediction was achieved with PSORTB 3.0." It is a
curated table of secretion-system and typical Gram-negative proteins, roughly 40
rows, identified by **GenBank accession (ADG...), not by Plim locus tag** - so the
search term `Plim_3266` would never have matched even had the protein been listed.

The 24 extracellular and 34 periplasmic proteins quoted in the main text are
counts only. **Their identities were never published.** Plim_3266's detection
status therefore cannot be determined from the paper, and the question is closed
at this source.

### What the table did yield: Tat machinery observed as protein

| Accession | Annotation | Localisation (PSORTb 3.0) | SECPATH |
|---|---|---|---|
| ADG68547.1 | **TatA** | Cytoplasmic membrane | + |
| ADG68503.1 | **TatC** | Cytoplasmic membrane | + |

Both were **detected by mass spectrometry** in the *P. limnophila* membrane
fraction, alongside SecA (ADG68194.1), SecY (ADG66345.1), SecD/F (ADG67183.1)
and YidC (ADG67540.1).

This upgrades kill condition 3. Tat machinery in the host genomes was previously
established by HMM search - TatC in 97.4% of 1,219 genomes, 36/36 genome-matched
source assemblies. It is now **experimentally confirmed at the protein level, by
mass spectrometry, in a cultured Planctomycetota isolate that carries one of the
98 precursors** (Plim_3266). The translocase is not merely encoded; it is
expressed and present in the membrane.

Supplementary Figure 6 of the same paper maps TatA, TatB, TatC, TatD and TatE
across *P. limnophila*, *Gemmata obscuriglobus* and *Rhodopirellula baltica*,
with a separate shading for proteome verification.

The only remaining route to detecting the bufferin itself is re-searching the raw
spectra in PXD005738 against the P. limnophila proteome. That is a real project,
not a quick check, and it needs mass-spectrometry search software this environment
does not have.

---

## Phylogenetic independence

The 98 are not 98 independent observations. Pairwise Smith-Waterman
(BLOSUM62, affine 11/1), Poisson-corrected distances, neighbour-joining,
Fitch parsimony on the binary Tat/Sec character. Transition count verified
two ways — Fitch down-pass, and explicit ancestral-state reconstruction
counting edges where parent != child — same answer.

- **8 transitions, 9 independent units**
- **5 of 9 units are Tat**
- unit sizes: TAT 62, SEC 26, TAT 2, TAT 2, TAT 1, TAT 1, SEC 1, SEC 1, SEC 1
- unit-level fold against the 7.60% background: 7.31  [WITHDRAWN -- see REPRODUCING_THE_NUMBERS.md section 6; this partition sums to 97 of 98 tips and the tree is circular with the mapped character]
- one-sided binomial P(>=5 of 9 | p=0.0760) = **0.0002**
- permutation, 2000 label shuffles: random labels need **25.2** transitions
  against the observed 8; P(random <= observed) = 0.0005

Two readings, both honest:

- **Descriptive** — 70.41% vs 7.60%, p = 1.9e-27. Does not depend on the tree.
  Publishable as it stands.
- **Evolutionary** — five independent origins of Tat export, p = 0.0002.
  Defensible, with one caveat that must be stated: one unit holds 62 of the 69
  Tat tips, so this is one dominant clade plus four small corroborating units,
  not five equal-weight events.

---

## Second finding — Acidobacteriota, provisional no longer

Acidobacteriota Buf2 run at 20.48% Tat: **2.11x their own phylum background**
(p = 0.019) and 6.14x the other-phyla Buf2 rate (p = 3.2e-08), but 3.44x below
Planctomycetota (p = 1.8e-11).

The matched background was built the same way as the others — uniform random
sample across 30 Acidobacteriota reference proteomes from UniProt, 34 proteins
each, no pre-filtering, SignalP defining the signal-bearing denominator — so
the 2.11x is against the right denominator and the earlier caveat is
discharged.

Read it as a second, weaker, probably partial shift toward Tat in a phylum
unrelated to Planctomycetota. It is worth a paragraph, not a title. It has not
had the phylogenetic-independence treatment, so do not call it independent
origins yet.

---

## Prior art — RESOLVED 2026-11-20

The phylum-level fact is published, and has been since 2003.

Glöckner et al. 2003, PNAS 100:8298-8303 (doi 10.1073/pnas.1431443100), the
*Rhodopirellula baltica* / *Pirellula* sp. strain 1 genome paper, reports 135
Tat signal peptides against 1,271 genes with predicted signal peptides —
10.6% of the secretome, 18.9 per megabase — and states this is the highest
number of all genomes they investigated. Their method: proteins containing
twin arginines plus two additional amino acids of the SRRXFLK consensus.
Restated in review: Fuerst & Sagulenko, Front Microbiol 2012, "Keys to
Eukaryality", which calls *R. baltica*'s Tat signal count exceptional.

Consequences:

1. "Planctomycetota are Tat-rich" is NOT a finding. It is 23 years old, in
   PNAS, and must be cited, not rediscovered.
2. 10.6% is the published anchor for the background rate. The first
   measurement of 30.1% was the loose regex over-calling, exactly as warned by
   Dilks et al. 2003, J Bacteriol (PMC142874): identifying Tat signals "by
   using merely the twin-arginine motif followed by multiple hydrophobic amino
   acids ... has been shown to drastically overestimate" the number of
   Tat-secreted proteins. That is a description of the method used.
3. Precedent exists for the claim shape: Widdick et al. 2006, PNAS, "The
   twin-arginine translocation pathway is a major route of protein export in
   *Streptomyces coelicolor*." A comparison between Planctomycetota and a
   well-studied Tat-using genus such as *Streptomyces* was not run.
4. **No contradiction with Glöckner.** They count Tat signals per megabase;
   this work counts Tat as a fraction of signal peptides. Different
   denominators. Our independent Planctomycetota background, 7.60%,
   reproduces their 10.6% to within sampling error — which is a validation of
   the denominator. [SUPERSEDED: the manuscript treats this as an unexplained
   discrepancy between two incommensurable instruments, not a corroboration.]

No paper found describing Tat export of bufferins specifically. That kill
condition stays clear.

---

## Taxonomy: three rounds of the same bug, now closed

1. **2026-11-20.** `tat_prepare.py` matched the literal string
   "Planctomycet". Most named Planctomycetota genera do not contain it, so 20
   were filed as controls. Patched with a genus list.
2. **2026-11-22 (overnight).** The genus list was still missing Planctomyces,
   Bremerella, Fuerstiella, Planctomicrobium, Tautonia, Polystyrenella,
   Rosistilla, Aureliella — 12 sequences, 11 of them Buf2. All 10 with SignalP
   calls were Tat; they had been diluting both arms.
3. **2026-11-22 (PVC job).** The list would still have missed every
   Verrucomicrobiota label used in the sister-phylum test (Opitutae,
   Opitutaceae, Limisphaerales, Methylacidiphilales, Cephaloticoccus,
   Nibricoccus, Phragmitibacter, Roseimicrobium, Lacunisphaera,
   Chthoniobacter, Prosthecobacter).

**Closed by replacing pattern-matching with authoritative NCBI taxonomy.** 406
distinct organism names resolved via E-utilities, 392 with taxids, 0 request
errors. Authoritative Buf2 split: other 1162, Planctomycetota 98,
Acidobacteriota 83, Verrucomicrobiota 49. The hand list's final state agrees
with authority at 98 — but only after three patches, and it was never
trustworthy for phyla it had not been patched for. Use the resolved table.

---

## What is NOT established

- Whether Tat export is *functionally required* for bufferin maturation.
  Prediction only, now from two independent sequence axes rather than one, but
  still prediction: no protein was localised and no cell was grown. Converging
  predictions are not a demonstration. A *tat* knockout, or RR->KK in a live
  strain, answers it. That requires a wet lab.
- The c-region charge test, which is available and could fail (see above).
- Why. Bufferins bind copper; Tat exports folded, cofactor-loaded substrates.
  Cofactor loading before export is the obvious hypothesis and is **untested**.
- Whether the Acidobacteriota signal represents independent origins.
- The ~64 MAG source genomes whose Tat machinery could not be checked.
- Anything about the 2 proteins with no assembly link.

---

## Retired

The calibrated motif rule is retired as a measurement instrument. Its
calibration against 1,087 SignalP labels: precision 0.730, recall 0.915,
specificity 0.976, MCC 0.804, with a measured **2.33% false-positive floor
that is composition-dependent** — floor-correcting Buf1 gave an impossible
negative rate, which is what proved the floor varies with composition. It is
kept in the record for one reason: its *relative* measurements were right.
Motif-rule taxon fold 15.29 and family fold 2.32 against SignalP's 21.12 and
2.56. The floor shifted the levels, not the contrasts.

---


## Lessons that are load-bearing

**You can only exclude what you can test.** An untestable alternative is
written UNTESTED and blocks the claim until resolved. Every method gets a
positive control before its output is believed. A cross-group comparison gets
a within-group background before the fold-change is quoted.

**Dereplication is not phylogenetic correction.** Clustering at 70–80%
identity removes near-duplicates and leaves deep phylogenetic correlation
untouched. A cassette-architecture association that looked solid at p=1.1e-04
after dereplication collapsed to p=0.902 once Fitch parsimony counted the
actual transitions: it was one deep split sampled 83 times.

**String matching on taxonomy fails silently and repeatedly.** Three rounds
here; before that, truncating email domains at ".edu". Resolve against an
authority or do not resolve.

---

## Open items

1. Re-run SignalP 6.0 with cleavage sites retained, so the c-region test rests
   on observed boundaries rather than a fixed window.
2. Phylogenetic-independence analysis for the Acidobacteriota arm.
3. The ~64 unchecked MAG source genomes, if a download path opens up.
4. The decisive experiment: a *tat* deletion, or a twin-arginine to twin-lysine
   substitution, in a Planctomycetota strain carrying a *buf* cluster.

## Files in this deposit

- `data/signalp/signalp_planct_buf2_98.tsv` — Planctomycetota Buf2, 98 labelled
- `data/signalp/signalp_pvc.tsv` — Verrucomicrobiota + Acidobacteriota, 132 rows
- `data/signalp/signalp_buf2_other_sample.tsv`, `signalp_buf1_sample.tsv` — 1000 each
- `data/signalp/WITHDRAWN_signalp_cp_background_NOT_a_shuffled_null.tsv` — the withdrawn null, retained for transparency only (see `REPRODUCING_THE_NUMBERS.md` section 3)
- `data/sequences/planct_buf2_auth.faa` (98), `verruco_buf2.faa` (49), `acido_buf2.faa` (83)
- `data/tables/metadata.tsv`, `motif_table_98.tsv`, `planctomycetota_overlap_excluded.tsv`
- `data/tables/stats.json`, `seq.json` — written by the two analysis scripts
- `docs/TAT_MACHINERY_2026-11-22.md` — per-genome TatC / TatA_B_E over 1,219 genomes

Working notes referenced earlier in this record (`OVERNIGHT_2026-11-22.md`,
`PVC_TEST.md`, `SIGNALP_CROSS_PHYLUM.md`, `TAT_HYPOTHESIS.md`,
`BGC_INTEGRITY.md`, `HARDENING_2026-11-22.md`, `acido_background_v2.md`) were
superseded by `RESULTS_COMPLETE_2026-11-27.md` and are not deposited. Paths of
the form `tat/...` are the original working layout; the deposited equivalents
are under `data/signalp/` and `data/sequences/`.
