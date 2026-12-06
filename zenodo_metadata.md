# Zenodo upload fields

**Resource type:** Dataset

**Title:**
Twin-arginine signal peptides on bufferin-2 precursors in Planctomycetota: data and code

**Authors:** Bhoda, Yash — The Woodlands High School, The Woodlands, Texas, USA — ORCID: 0009-0009-5461-1791

**Description:**
Data, code and analysis record supporting the finding that bufferin-2 precursors in
Planctomycetota predominantly carry predicted twin-arginine (Tat) signal peptides
(69 of 98, 70.4%), against 7.6% of a random Planctomycetota secretome, while the
same protein family in other phyla is Tat-depleted (3.3%). Published descriptions
of the bufferin family report Sec-dependent export. These 98 are not 98 independent
observations, and this study cannot say how many there are: the only sequence
available for every precursor is its first 70 residues, largely the signal peptide
being classified, so any tree built from it is circular, and 73 of the 98 source
assemblies carry no genus-level name. An earlier version of this work reported a
phylogenetically corrected enrichment of 7.3-fold; that figure is withdrawn and no
corrected p value replaces it. Collapsing redundant sequences at identity thresholds
of 70% and above leaves the cluster-level Tat share near the tip proportion under
every counting rule, so fine-scale redundancy does not explain the enrichment; the
coarsest grouping, five clusters at 60% identity, gives 60.0% and settles nothing.
The number of independent origins is not recoverable here.

Includes protein sequence sets for every analysis arm (70-residue N-termini),
SignalP 6.0 outputs, host metadata with the isolate/MAG flag, the genome-mining
pipeline, the downstream analysis and figure code, all seven figures of the
manuscript, the full manuscript, and a complete analysis record including one
prediction that was tested and not confirmed, two controls withdrawn, and a
withdrawn phylogenetic correction. `python3 code/run_all.py` runs the eleven
analysis and figure scripts end to end. Five quantities in the manuscript are
hardcoded and cannot be rechecked from this deposit: the two secretome
backgrounds (13/171 and 37/377), the TatC and TatA/B/E phylum frequencies, the
MNIO locus counts (16 of 19), the genome-matched Tat-machinery result (36 of 36
retrieved assemblies, of 100), and TatP's 6 of 98. Each is declared in the
manuscript and in docs/REPRODUCING_THE_NUMBERS.md. The eleven precursors added
after the initial survey of 87 **are** identified, in data/tables/late_additions.tsv,
so the 58-of-87 figure can be reconstructed. This is a prediction from
sequence, not a demonstration of export.

**Licence:** MIT (code); CC BY 4.0 (data and documents)

**Keywords:** bufferin; RiPP; twin-arginine translocation; Tat; Sec; Planctomycetota;
MNIO; DUF692; signal peptide; comparative genomics; genome mining

**Related identifiers:**
- "is supplement to" — bioRxiv preprint DOI [add once posted]
- "references" — ProteomeXchange PXD005738 (third-party data cited in the analysis, not produced here)

**Version:** 1.2.0

**Notes:** SignalP 6.0 is not redistributable and must be obtained from DTU. Its
outputs are included so all downstream analyses can be reproduced without it.
