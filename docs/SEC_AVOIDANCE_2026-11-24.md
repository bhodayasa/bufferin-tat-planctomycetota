# In-silico Sec-avoidance test — 2026-11-24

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
> Where anything in this file disagrees with the manuscript, the manuscript is
> current. In particular, this file may still describe the h-region and n-region
> axes as independent of the classifier; the manuscript withdraws that, reporting
> an AUC of 0.72 for h-region hydrophobicity alone and treating both axes as
> internal consistency checks.


## Why this test exists

A *tat* knockout cannot be simulated. Export is a physical event in a living cell.
The RR->KK substitution also cannot be simulated usefully here: the three-character
regex `RR.F` reproduces SignalP 6.0 on all 98 Planctomycetota sequences with 100%
concordance, so removing the RR would collapse the Tat call by construction. That
tests SignalP, not the bacteria.

But the same fact creates an opening. **Because SignalP's call on this set is
motif-driven, every other property of the signal peptide is an axis SignalP did not
use.** One such axis is mechanistically grounded and experimentally established:

- The h-region of Tat signal peptides is generally less hydrophobic than that of
  Sec signal peptides, and the n-region is often significantly longer.
- This is causal, not correlative. Cristobal, de Gier, Nielsen & von Heijne (1999)
  converted the TorA Tat signal peptide into a *Sec*-targeting signal peptide purely
  by raising its h-region hydrophobicity. Beyond the twin-arginine motif, overall
  hydrophobicity governs Tat-versus-Sec targeting.
- Reduced hydrophobicity is what prevents capture by SecYEG — the "Sec-avoidance"
  property.

This matters because the twin-arginine motif alone is **not** sufficient evidence of
Tat export: twin arginines are compatible with the Sec pathway, and Tat recognition
can occur without them if hydrophobicity is raised. So motif-only evidence was
genuinely weak. This test addresses that directly.

## Prediction, stated before running

If the 69 Planctomycetota Buf2 precursors are genuine Tat substrates, their h-regions
should be measurably **less** hydrophobic than Sec signal peptides of the same protein
family. If the RR is incidental and these are Sec signals carrying a coincidental
motif, they should be **indistinguishable** from the Sec bufferins.

Note the direction. The regex requires a hydrophobic F at RR+3, which sits at the
n/h boundary, so motif-based selection biases measured h-region hydrophobicity
**upward**. A downward result runs against the selection bias.

## Method

Max mean Kyte-Doolittle hydrophobicity over a sliding 9-residue window within the
first 40 residues (h-region core); n-region taken as everything preceding that
window. Groups by SignalP route, which both independent SignalP runs agreed on for
all 10 sequences present in both files. The 10 sequences reclassified by the
taxonomy fix were removed from the other-phyla arm by ID intersection — this
independently reproduces the 33/990 = 3.33% figure exactly.

## Result

| Group | n | h-region KD (mean) | median | sd |
|---|---|---|---|---|
| Planctomycetota Buf2, Tat | 69 | **1.961** | 1.956 | 0.256 |
| Planctomycetota Buf2, Sec | 29 | 2.275 | 2.289 | 0.304 |
| other-phyla Buf2, Tat | 33 | 2.068 | 2.078 | 0.267 |
| other-phyla Buf2, Sec | 957 | 2.278 | 2.278 | 0.244 |

Sec-avoidance test (Mann-Whitney, one-sided, "Tat less hydrophobic"):

| Comparison | diff | p | rank-biserial |
|---|---|---|---|
| Planct Tat vs Planct Sec | -0.314 | 2.3e-06 | +0.589 |
| Planct Tat vs other-phyla Sec | -0.318 | 4.7e-20 | +0.655 |
| other-phyla Tat vs other-phyla Sec (positive control) | -0.211 | 1.1e-05 | +0.433 |

**The prediction held, in the direction specified, against the selection bias.**

### The control that carries the weight

| Comparison | diff | p (two-sided) |
|---|---|---|
| Planct **Sec** vs other-phyla **Sec** | **-0.004** | **0.948** |
| Planct Tat vs other-phyla Tat | -0.107 | 0.062 |

Planctomycetota Sec signal peptides are indistinguishable from Sec signal peptides
of the same family in every other phylum — difference 0.004 KD units, p = 0.95.

This excludes the obvious confound. If Planctomycetota simply had less hydrophobic
signal peptides as a phylum — a compositional, GC, or proteome-wide effect — the
Planctomycetota Sec arm would be shifted too. It is not shifted at all. The effect
is confined to the Tat-called sequences.

And Planctomycetota Tat signals are statistically indistinguishable from Tat signals
elsewhere: they look like ordinary Tat signal peptides, not like Planctomycetota
oddities.

### Second feature: n-region length

| Group | n-region length (mean) | median |
|---|---|---|
| Planctomycetota Tat | 16.38 | 15.0 |
| Planctomycetota Sec | 8.93 | 8.0 |
| other-phyla Tat | 12.52 | 11.0 |
| other-phyla Sec | 10.20 | 10.0 |

Planct Tat vs other-phyla Sec: p = 2.5e-29. Direction matches the canonical Tat
architecture (longer n-region). **Partly entangled with the motif** — the RR must
sit in the n-region — so this is corroborative, not independent. Reported with that
caveat rather than counted as a second clean axis.

### Robustness

| window | Tat | Sec | diff | p |
|---|---|---|---|---|
| 7 | 2.052 | 2.458 | -0.406 | 1.6e-23 |
| 9 | 1.961 | 2.278 | -0.318 | 4.7e-20 |
| 11 | 1.896 | 2.239 | -0.344 | 2.3e-21 |
| 13 | 1.706 | 2.071 | -0.366 | 8.6e-27 |

Not an artifact of window choice.

## What this establishes

The 69 sequences do not merely *contain* a twin-arginine. Their signal peptides carry
the independent biophysical architecture of Tat signal peptides — the reduced
h-region hydrophobicity that constitutes the Sec-avoidance property — and the
phylum-level compositional explanation is excluded by a control that came out at
p = 0.95.

The claim moves from "one predictor says Tat, driven by a motif" to "two
mechanistically distinct properties of the sequence agree, one of them a known
causal determinant of pathway choice, with the leading confound ruled out."

## What this does NOT establish

It is still a prediction. No protein was localised, no cell was grown. Converging
predictions are not a demonstration, and a second computational axis cannot become
an experiment however well it behaves.

The *tat* knockout, or RR->KK in a live Planctomycetota strain carrying a buf
cluster, remains the only thing that would settle it. Candidate cultured isolates:
*Planctopirus limnophila*, *Blastopirellula marina*, *Gimesia* spp.,
*Frigoriglobus tundricola*.

## One further in-silico test, not yet run

The **c-region charge** is a third independent determinant — positively charged
residues immediately before the cleavage site are a major specificity signal for
Tat, separate from both the motif and h-region hydrophobicity. It could not be
measured here because the SignalP output retained in this environment does not
carry per-sequence cleavage-site positions. Re-running SignalP with cleavage sites
preserved would allow it, and it could fail independently of everything above.

## Bookkeeping discrepancy found

For 6 of the 10 sequences present in both files, the two SignalP runs disagree on
the SPI/SPII subclass (lipoprotein or not) while agreeing on the route. The headline
Tat count of 69 is unaffected; the Tat/SPI 35 vs Tat/SPII 34 split may be off by up
to 6. Recorded rather than silently reconciled.
