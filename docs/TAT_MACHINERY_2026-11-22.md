# Genome-matched Tat machinery check — 98 Buf2 source genomes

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


Date 2026-11-22. This is kill condition #3 at genome resolution rather than
phylum resolution.

## Mapping

The 98 Planctomycetota Buf2 protein accessions were mapped to source assemblies
via NCBI Identical Protein Groups (efetch db=protein rettype=ipg, 4 batches of
25, 0 request errors).

    queried                      98
    mapped to an assembly        96
    unmapped                      2   VIP08994.1, WP_145055123.1
    distinct source assemblies  100   (72 GCA, 28 GCF)

## Checked

**19 assemblies present in the local GTDB set** (tat_machinery.tsv,
hmmsearch --cut_ga against PF00902 TatC and PF02416 TatA_B_E):

    with TatC        19 / 19   (100%)
    with TatA/B/E    18 / 19   (GCA_019347905.1 lacks TatA/B/E)

**17 further source genomes are named isolate species** (RefSeq GCF). NCBI
protein counts for "<species>"[Organism] AND tatC:

    Planctopirus limnophila DSM 3776   Fuerstiella marisgermanici
    Planctomicrobium piriforme         Blastopirellula marina
    Bremerella cremea                  Tautonia sociabilis
    Bremerella volcania                Gimesia aquarii
    Polystyrenella longa               Gimesia chilikensis
    Aureliella helgolandensis          Rosistilla ulvae
    Gimesia alba                       Roseimaritima multifibrata
    Symmachiella dynata                Blastopirellula retiformator
    Frigoriglobus tundricola

    with an annotated TatC   17 / 17   (100%)

**Total: 36 of 36 source genomes that could be checked carry TatC.**

## Not checked

Exactly 64 source assemblies are MAGs carrying generic organism labels
("Planctomycetota bacterium", "Planctomycetaceae bacterium") and are absent
from the local genome set. Checking them requires downloading the assemblies.
That is currently impossible from any scripted path: network access to NCBI is
blocked, and `[Assembly]` is not a queryable field in NCBI's protein index, so
the question cannot be answered by search either.

This is a completeness gap, not a hole in the claim. The phylum-wide rate is
1,187/1,219 genomes (97.4%) with TatC, and every source genome that could be
checked individually is positive. State it that way rather than implying all 98
were verified.
