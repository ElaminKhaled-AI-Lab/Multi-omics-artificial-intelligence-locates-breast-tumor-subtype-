# G8 Arm 0 calibration duplexes — stage 43_duplex_arm0_a1

Artifact digest (sha256[:16] of the JSON body): `d42854a4843cd9d3`
Filter stack: **a1**  — amended after reading the pre-registered stack's attrition table, so this stack is **post-hoc** (refusal 59).

These are **designed candidate duplexes**. Nothing here has been synthesised, transfected or assayed, no activity is predicted, and no sequence or patent search has been run — on novelty the only available sentence is *we did not search*.

## Amendments in this stack

**A1.1 — defect repair, correct independently of the outcome**

- change: the seed-complement count stops being an admission rule and becomes a ranking key only
- reason: Anderson 2008 (PMID 18367722) establishes that a LOW seed complement frequency yields fewer off-targets - an ordering, not a threshold - and refusal 58 already forbids comparing this background's counts to any published threshold or percentile, because the count here runs over whole transcripts rather than 3' untranslated regions. There was therefore never a licensed cut to impose, and the median of this background is an arbitrary line. It removed 20 of 26, 9 of 10 and 4 of 10 of the sites that had survived everything else.

**A1.2 — defect repair, correct independently of the outcome**

- change: the differential-AU proxy stops being an admission rule and becomes a reported metric
- reason: The stack admitted on three criteria - A or U at target position 19, G or C at position 1, and an AU excess in the terminal five bases - which are three expressions of ONE requirement, the 5'-antisense asymmetry of Schwarz 2003 and Khvorova 2003. The third is explicitly a compositional proxy for the same quantity as the first two and carries no independent information, so admitting on all three counted one requirement three times and multiplied the rejection. This is refusal 23's pattern inside a filter stack.

**A1.3 — RELAXATION, post-hoc**

- change: the specificity rules are split by the biotype of the matched locus: admission requires zero OTHER protein-coding genes, while matches to pseudogene, lncRNA and other non-coding loci are recorded by name, biotype and count instead of excluding the site
- reason: Each of the three calibration genes carries processed pseudogenes with near-identical sequence, and in the prereg run those matches removed every site that reached the specificity stage for RPL9. A match to a processed pseudogene is a different kind of risk from a match to a second protein-coding locus: it cannot produce a protein-level off-target, and whether it can consume RISC at all depends on whether that pseudogene is transcribed in HCC1937, which is measurable and has NOT been measured. This is a genuine loosening of the pre-registered rule, it is labelled post-hoc, and it converts an exclusion into an obligation: every recorded non-coding match must be checked against HCC1937 expression before a plate is run.

**A1.4 — RELAXATION, post-hoc**

- change: the search space gains a second tier: if the coding sequence window yields fewer than N_PRIMARY admissible sites, the whole scaffold transcript is searched, and the tier reached is recorded
- reason: The coding-sequence restriction follows the sequence-space conventions of Birmingham 2007 (PMID 17853862), whose body was not read, so its strength here is a convention (refusal 57). The isoform-completeness requirement, which is the rule that actually protects against knocking down only some isoforms, is unchanged in either tier. This is a relaxation and is labelled post-hoc.

## RPL9 (ENSG00000163682)

- status: **design_failed_insufficient_admissible_sites**
- scaffold `ENST00000645496.2`, 2420 nt; the longest protein_coding transcript of this gene whose longest open reading frame translates EXACTLY to reviewed UniProt entry P32969 (192 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold, and a gene with no such isoform would have stopped this stage (exit 5).
- isoforms: 15 total, 7 protein-coding
- space tier **A**, isoform tier **2**, 7 admissible of 483 examined

### Attrition

| space | isoform | examined | admissible | removed by |
|---|---|---:|---:|---|
| A | 1 | 483 | 0 | gc_window 154, no_homopolymer_run 82, no_inverted_repeat 71, asym_guide_5p_weak 69, asym_sense_5p_strong 64, isoform_complete 25, unique_19mer 14, no_16mer_other_gene 4 |
| A | 2 | 483 | 7 | gc_window 154, no_homopolymer_run 82, no_inverted_repeat 71, asym_guide_5p_weak 69, asym_sense_5p_strong 64, unique_19mer 28, no_16mer_other_gene 8 |

| id | role | site | guide 5'→3' | GC | seed-comp count | non-coding matches |
|---|---|---|---|---:|---:|---|
| ARM0-RPL9-01 | primary | 315–333 | `AAGGCUGAGUUCUACAUUG`+dTdT | 0.421 | 273235 | AC243919.1, RPL9P14, RPL9P7 |
| ARM0-RPL9-02 | primary | 498–516 | `AUUCUCCUGGAUAACAACG`+dTdT | 0.421 | 271389 | AC243919.1, RPL9P14, RPL9P2, RPL9P7 |

## RPS14 (ENSG00000164587)

- status: **designed**
- scaffold `ENST00000401695.8`, 2314 nt; the longest protein_coding transcript of this gene whose longest open reading frame translates EXACTLY to reviewed UniProt entry P62263 (151 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold, and a gene with no such isoform would have stopped this stage (exit 5).
- isoforms: 8 total, 5 protein-coding
- space tier **A**, isoform tier **1**, 15 admissible of 360 examined

### Attrition

| space | isoform | examined | admissible | removed by |
|---|---|---:|---:|---|
| A | 1 | 360 | 15 | gc_window 255, asym_sense_5p_strong 29, asym_guide_5p_weak 27, no_homopolymer_run 17, no_inverted_repeat 14, no_16mer_other_gene 3 |

| id | role | site | guide 5'→3' | GC | seed-comp count | non-coding matches |
|---|---|---|---|---:|---:|---|
| ARM0-RPS14-01 | primary | 346–364 | `UGGUUUCCUUGCCAGAAAG`+dTdT | 0.474 | 125510 | none |
| ARM0-RPS14-02 | primary | 295–313 | `AUGCAAAGAUAUGGCAGAC`+dTdT | 0.421 | 140492 | AL031727.1, AL365357.1, AL591846.1 |
| ARM0-RPS14-03 | primary | 506–524 | `UUGGUCCUAUUUCCUCCUG`+dTdT | 0.474 | 119722 | AC093106.1, AL031727.1, AL121835.1, AL365357.1, RPS14P8 |

## ALDOA (ENSG00000149925)

- status: **design_failed_insufficient_admissible_sites**
- scaffold `ENST00000412304.6`, 1603 nt; the longest protein_coding transcript of this gene whose longest open reading frame translates EXACTLY to reviewed UniProt entry P04075 (364 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold, and a gene with no such isoform would have stopped this stage (exit 5).
- isoforms: 19 total, 13 protein-coding
- space tier **B**, isoform tier **2**, 0 admissible of 1585 examined

### Attrition

| space | isoform | examined | admissible | removed by |
|---|---|---:|---:|---|
| A | 1 | 999 | 0 | gc_window 878, no_homopolymer_run 41, asym_guide_5p_weak 32, asym_sense_5p_strong 23, isoform_complete 18, no_inverted_repeat 7 |
| A | 2 | 999 | 0 | gc_window 878, no_homopolymer_run 41, asym_guide_5p_weak 32, asym_sense_5p_strong 23, isoform_complete 9, unique_19mer 9, no_inverted_repeat 7 |
| B | 2 | 1585 | 0 | gc_window 1370, asym_guide_5p_weak 72, no_homopolymer_run 50, asym_sense_5p_strong 44, isoform_complete 27, unique_19mer 13, no_inverted_repeat 9 |

## Non-targeting control

- guide `UUAACGCAUCCAACGUAUC`+dTdT, GC 0.421
- pseudo-random 19-mers from Python random.Random(43); the first candidate, at attempt 28, satisfying every compositional rule, a seed-complement count below the 10th percentile of all 4096 hexamers in this background, and zero 19-nt and zero 16-nt matches to ANY transcript, coding or not.
- Zero exact matches is not zero off-target activity, and a designed control is not a validated one. A commercially validated non-targeting control must be run alongside this sequence, never instead of it.

## Chemistry

Unmodified ribonucleotides, with 2'-deoxythymidine 3' overhangs. No 2'-O-methyl or 2'-fluoro patterning is specified. Arm 0's job is to estimate the residual standard deviation of the phenotype assay; a modification pattern is a second factor and would be confounded with sequence identity in an arm this size, which is the defect pre-registration record 26 found in Arm A. Chemistry patterning is deferred to the arm that can vary it against a fixed sequence set.

## Before any bench work

- short-tandem-repeat authentication of the working HCC1937 vial
- RT-qPCR reference genes validated in HCC1937
- a validated immunoblot antibody for each calibration target
- expression of every recorded non-coding matching locus in HCC1937 (gap G17)
- the Arm 0 pre-registration of G8 section 7, written and timestamped before the first plate

