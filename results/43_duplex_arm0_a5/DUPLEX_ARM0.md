# G8 Arm 0 calibration duplexes — stage 43_duplex_arm0_a5

Artifact digest (sha256[:16] of the JSON body): `285ad383e3f7b77c`
Filter stack: **a5**  — amended after reading the pre-registered stack's attrition table, so this stack is **post-hoc** (refusal 59).

These are **designed candidate duplexes**. Nothing here has been synthesised, transfected or assayed, no activity is predicted, and no sequence or patent search has been run — on novelty the only available sentence is *we did not search*.

## Amendments in this stack

**A1.1 — defect repair, correct independently of the outcome**

- change: the seed-complement count stops being an admission rule and becomes a ranking key only
- reason: Anderson 2008 (PMID 18367722) establishes that a LOW seed complement frequency yields fewer off-targets - an ordering, not a threshold - and refusal 58 already forbids comparing this background's counts to any published threshold or percentile, because the count here runs over whole transcripts rather than 3' untranslated regions. There was therefore never a licensed cut to impose, and the median of this background is an arbitrary line. It removed 20 of 26, 9 of 10 and 4 of 5 of the sites that had survived everything else.

**A1.2 — defect repair, correct independently of the outcome**

- change: the differential-AU proxy stops being an admission rule and becomes a reported metric
- reason: The stack admitted on three criteria - A or U at target position 19, G or C at position 1, and an AU excess in the terminal five bases - which are three expressions of ONE requirement, the 5'-antisense asymmetry of Schwarz 2003 and Khvorova 2003. The third is explicitly a compositional proxy for the same quantity as the first two and carries no independent information, so admitting on all three counted one requirement three times and multiplied the rejection. This is refusal 23's pattern inside a filter stack.

**A1.3 — RELAXATION, post-hoc**

- change: the specificity rules are split by the biotype of the matched locus: admission requires zero OTHER protein-coding genes, while matches to pseudogene, lncRNA and other non-coding loci are recorded by name, biotype and count instead of excluding the site
- reason: Each of the three calibration genes carries processed pseudogenes with near-identical sequence, and in the prereg run those matches removed every site that reached the specificity stage for RPL9. A match to a processed pseudogene is a different kind of risk from a match to a second protein-coding locus: it cannot produce a protein-level off-target, and whether it can consume RISC at all depends on whether that pseudogene is transcribed in HCC1937, which is measurable and has NOT been measured. This is a genuine loosening of the pre-registered rule, it is labelled post-hoc, and it converts an exclusion into an obligation: every recorded non-coding match must be checked against HCC1937 expression before a plate is run.

**A1.4 — RELAXATION, post-hoc**

- change: the search space gains a second tier: if the coding sequence window yields fewer than N_PRIMARY admissible sites, the whole scaffold transcript is searched, and the tier reached is recorded
- reason: The coding-sequence restriction follows the sequence-space conventions of Birmingham 2007 (PMID 17853862), whose body was not read, so its strength here is a convention (refusal 57). The isoform-completeness requirement, which is the rule that actually protects against knocking down only some isoforms, is unchanged in either tier. This is a relaxation and is labelled post-hoc.

**A2.1 — defect repair, correct independently of the outcome**

- change: the tier-escalation test and the site selector both now work on the number of candidates separated by at least 50 nt, which is the stated requirement, instead of the raw admissible count
- reason: Stacks prereg and a1 escalated the search space when the raw admissible count fell below N_PRIMARY, and selected by walking the rank order. For RPL9 stack a1 found 7 admissible sites, so no escalation was triggered, and then the rank-ordered walk returned only 2 that were far enough apart - a FAIL produced by testing a different quantity from the one required, not by the sequence. The selector is also replaced: scanning in position order is optimal for a one-dimensional minimum-gap constraint, so the maximum number of separable sites is now computed, reported as `max_separated_sites_available`, and used when the rank-ordered walk returns fewer. Which rule was used is recorded per gene. No admission criterion changes.

**A2.2 — reporting addition, no criterion changes**

- change: every attempt records the GC-fraction distribution of the sites it examined, with the count inside the window
- reason: The GC window removed 878 of 999 sites for ALDOA in space tier A and 1370 of 1585 in tier B - 86 % of the whole search space, and the sole reason ALDOA is undesignable. That window is an unsourced convention (refusal 57): retrieval of the body of Reynolds 2004 (PMID 14758366) and Birmingham 2007 (PMID 17853862) was ATTEMPTED on 2026-11-25 and PubMed Central holds full text for neither. A gene excluded by a convention must be excluded visibly, so the distribution is published rather than the window being widened to an equally unsourced number.

**A3.1 — defect repair, correct independently of the outcome**

- change: where the isoform tier's requirement set reduces to the scaffold transcript alone, `isoform_complete` records NOT_APPLIED_vacuous_at_this_tier instead of true, and every duplex carries its measured isoform coverage
- reason: For RPL9 no protein-coding isoform other than the scaffold reaches half the scaffold's 2420 nt, so at isoform tier 2 the requirement set is the scaffold itself and the criterion is a tautology - yet stacks prereg, a1 and a2 all recorded `isoform_complete: true` for it. That is refusal 23's pattern for the third time in this stage: a criterion with only one possible answer, counted as a pass. The danger is concrete, not formal: stack a2's RPL9 sites all lie beyond the stop codon at 771, in the 3' untranslated region, which the shorter isoforms need not share, so a tautological criterion could have shipped a duplex silencing one isoform of seven while the record said it was isoform-complete.

**A3.2 — defect repair; it changes which sites are selected**

- change: measured isoform coverage, descending, becomes the first ranking key, ahead of the non-coding match count and the seed-complement count
- reason: The isoform tiers were a proxy for the number of protein-coding isoforms a site occurs in, and a broken one. Ranking on the measured number is the direct form of the same requirement. This changes selection and is recorded as doing so; it admits nothing that was not already admissible, and it loosens no criterion.

**A3.3 — defect repair, provenance**

- change: the code digest is computed once at the start of the run rather than when the artifact is written
- reason: The digest was taken at write time, so an edit landing mid-run would record a digest the executed code never had - worse than the dangling digest refusal 60 was written about, because it looks resolvable and is wrong.

**A3.4 — enforcement of refusal 60**

- change: the stage copies its own source into its own output directory as it writes the artifact
- reason: Stack a1's instrument was lost because freezing it depended on the operator remembering. Instrument and result are now inseparable, and the freeze cannot be forgotten.

**A4.1 — defect repair, correct independently of the outcome**

- change: a matched locus counts as a protein-coding hit only when the match occurs in one of its PROTEIN_CODING TRANSCRIPTS, instead of whenever the gene has any protein-coding transcript anywhere
- reason: Amendment A1.3 split the specificity rule by biotype so that a processed-pseudogene match would be recorded rather than exclude a site. The implementation attributed the biotype at GENE level while the match is a TRANSCRIPT-level fact, so a match inside a non-coding transcript of a gene that happens also to have coding transcripts was treated as a second coding target. The consequence was measured and is large: ALL 18 of RPL9's full-coverage sites that survive the compositional rules were rejected, every one of them on the single gene TIPIN, and the match sits in `ENST00000561773.1`, biotype processed_transcript - an RPL9 processed-pseudogene sequence inside the TIPIN locus's annotation. That is exactly the case A1.3 was written to tolerate, defeated by attributing the biotype one level too high. Silencing a non-coding transcript of TIPIN cannot lower TIPIN protein, which is what the rule exists to prevent, so the repair is correct whatever it does to the yield. Such matches remain RECORDED and still carry gap G17's obligation.

**A5.1 — defect repair; it reverses a published conclusion of this stage**

- change: a locus is treated as the TARGET ITSELF, not as an off-target, when it both contains the target's entire coding sequence and carries a protein-coding transcript whose longest open reading frame translates exactly to the target's reviewed UniProt protein. Such loci are listed as `duplicate_annotations_of_the_target`.
- reason: Found by an adversarial review of this stage and then verified directly. ALDOA's sites were being excluded on the locus AC093512.2 (ENSG00000285043), which carries TWO protein-coding transcripts - ENST00000338110.10 and ENST00000566897.6 - whose longest ORF translates EXACTLY to ALDOA's reviewed entry P04075, 364 aa. It is a duplicate annotation of the same protein, so the specificity rule was excluding the target on itself: a rule that could only ever reject, which is refusal 23's pattern a FIFTH time in this stage. Silencing a duplicate annotation of the target is not an off-target effect; it is the intended effect, recorded twice by the annotation. The repair is correct whatever it does to the yield, and what it does is reverse this stage's published claim that ALDOA is undesignable.

## RPL9 (ENSG00000163682)

- status: **designed**
- scaffold `ENST00000645496.2`, 2420 nt; the longest protein_coding transcript of this gene whose longest open reading frame translates EXACTLY to reviewed UniProt entry P32969 (192 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold, and a gene with no such isoform would have stopped this stage (exit 5).
- isoforms: 15 total, 7 protein-coding
- space tier **A**, isoform tier **1**, 16 admissible of 483 examined, of which 4 can be separated by 50 nt (selector: rank_greedy)

### Attrition, in the order the rules are applied

| space | isoform | examined | admissible | separable | GC median (in window) | removed by |
|---|---|---:|---:|---:|---|---|
| A | 1 | 483 | 16 | 4 | 0.421 (329/483) | gc_window 154, no_homopolymer_run 82, no_inverted_repeat 71, asym_guide_5p_weak 69, asym_sense_5p_strong 64, isoform_complete 25, no_16mer_other_gene 2 |

| id | role | site | guide 5'→3' | GC | isoform coverage | seed-comp count | non-coding matches |
|---|---|---|---|---:|---:|---:|---|
| ARM0-RPL9-01 | primary | 399–417 | `ACUACAAAUAGUCCGAACG`+dTdT | 0.421 | 7 of 7 | 67599 | AC243919.1, RPL9P25, RPL9P32, RPL9P7, TIPIN |
| ARM0-RPL9-02 | primary | 652–670 | `AAGCCGCUGAAUUUGAAAC`+dTdT | 0.421 | 7 of 7 | 76407 | AC243919.1, RPL9P18, RPL9P21, RPL9P25, RPL9P28, RPL9P7, TIPIN |
| ARM0-RPL9-03 | primary | 720–738 | `AGAGACAUAGAUACCAUCC`+dTdT | 0.421 | 7 of 7 | 125582 | AC010469.1, AC243919.1, AL954705.1, RPL9P16, RPL9P18, RPL9P25, RPL9P3, RPL9P32, RPL9P6, RPL9P7, TIPIN |
| ARM0-RPL9-04 | reserve | 602–620 | `UCAUCUUUCUGGGCUUGAG`+dTdT | 0.474 | 7 of 7 | 219782 | AC005377.1, AC008716.1, AC013356.1, AC079193.1, AC243919.1, AL163973.1, RPL9P14, RPL9P16, RPL9P18, RPL9P25, RPL9P28, RPL9P3, RPL9P31, RPL9P32, RPL9P7, SNHG14, TIPIN |

## RPS14 (ENSG00000164587)

- status: **designed**
- scaffold `ENST00000401695.8`, 2314 nt; the longest protein_coding transcript of this gene whose longest open reading frame translates EXACTLY to reviewed UniProt entry P62263 (151 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold, and a gene with no such isoform would have stopped this stage (exit 5).
- isoforms: 8 total, 5 protein-coding
- space tier **A**, isoform tier **1**, 15 admissible of 360 examined, of which 3 can be separated by 50 nt (selector: rank_greedy)

### Attrition, in the order the rules are applied

| space | isoform | examined | admissible | separable | GC median (in window) | removed by |
|---|---|---:|---:|---:|---|---|
| A | 1 | 360 | 15 | 3 | 0.579 (105/360) | gc_window 255, asym_sense_5p_strong 29, asym_guide_5p_weak 27, no_homopolymer_run 17, no_inverted_repeat 14, no_16mer_other_gene 3 |

| id | role | site | guide 5'→3' | GC | isoform coverage | seed-comp count | non-coding matches |
|---|---|---|---|---:|---:|---:|---|
| ARM0-RPS14-01 | primary | 346–364 | `UGGUUUCCUUGCCAGAAAG`+dTdT | 0.474 | 5 of 5 | 125510 | none |
| ARM0-RPS14-02 | primary | 295–313 | `AUGCAAAGAUAUGGCAGAC`+dTdT | 0.421 | 5 of 5 | 140492 | AL031727.1, AL365357.1, AL591846.1 |
| ARM0-RPS14-03 | primary | 506–524 | `UUGGUCCUAUUUCCUCCUG`+dTdT | 0.474 | 5 of 5 | 119722 | AC093106.1, AL031727.1, AL121835.1, AL365357.1, RPS14P8 |

## ALDOA (ENSG00000149925)

- status: **designed**
- scaffold `ENST00000412304.6`, 1603 nt; the longest protein_coding transcript of this gene whose longest open reading frame translates EXACTLY to reviewed UniProt entry P04075 (364 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold, and a gene with no such isoform would have stopped this stage (exit 5).
- isoforms: 19 total, 13 protein-coding
- space tier **A**, isoform tier **2**, 8 admissible of 999 examined, of which 4 can be separated by 50 nt (selector: position_greedy_for_cardinality)

### Attrition, in the order the rules are applied

| space | isoform | examined | admissible | separable | GC median (in window) | removed by |
|---|---|---:|---:|---:|---|---|
| A | 1 | 999 | 0 | 0 | 0.579 (121/999) | gc_window 878, no_homopolymer_run 41, asym_guide_5p_weak 32, asym_sense_5p_strong 23, isoform_complete 18, no_inverted_repeat 7 |
| A | 2 | 999 | 8 | 4 | 0.579 (121/999) | gc_window 878, no_homopolymer_run 41, asym_guide_5p_weak 32, asym_sense_5p_strong 23, isoform_complete 9, no_inverted_repeat 7, unique_19mer 1 |

| id | role | site | guide 5'→3' | GC | isoform coverage | seed-comp count | non-coding matches |
|---|---|---|---|---:|---:|---:|---|
| ARM0-ALDOA-01 | primary | 536–554 | `UCAUGGAAGAGGAUGACAC`+dTdT | 0.474 | 12 of 13 | 121441 | ALDOAP1 |
| ARM0-ALDOA-02 | primary | 593–611 | `UUGGAUUUGAUAACUUGGG`+dTdT | 0.368 | 12 of 13 | 102995 | ALDOAP1 |
| ARM0-ALDOA-03 | primary | 753–771 | `AAUCUUCAGCACACAACGC`+dTdT | 0.474 | 11 of 13 | 208994 | none |
| ARM0-ALDOA-04 | reserve | 813–831 | `AUAACGGGCCAGAACAUUG`+dTdT | 0.474 | 9 of 13 | 12475 | none |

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

