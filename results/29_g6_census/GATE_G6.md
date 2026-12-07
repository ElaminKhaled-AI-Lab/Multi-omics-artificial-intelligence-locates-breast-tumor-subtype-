# Gate G6 - the prior-art census, with a protocol whose power is measured

**Verdict: PASS - SCOPED.** Run 2026-11-22T07:47:50Z. Criteria fixed before execution at
`preregistration/record-21.md`. Stages 29, 29b, 29c, 29d.

90 queries executed and logged verbatim;
182 records title-screened from the citation
neighbourhood of the two anchor papers.

## Why this gate needed controls at all

A census returns a hit or nothing. **Nothing is an absence of evidence**, and
reading it as *novel* is exactly what refusal 28 forbids. The programme has
direct evidence that its old protocol could not retrieve prior art it was not
already looking for - it missed Krill-Burger 2023 and that cost three claims.
Pre-registration record 13 blamed the vocabulary. Measured here, the vocabulary was a symptom.

## G6-0 protocol power: 3 of 3, after one recorded amendment

| control | target | retrieved | records | rank |
|---|---|---|---:|---:|
| **P1** | Krill-Burger 2023 Genome Biol 24:192 | YES | 1 | 1 |
| **P2** | Hart & Moffat 2016 BAGEL, BMC Bioinformatics 17:164 | YES | 1 | 1 |
| **P3** | McFarland 2018 DEMETER2, Nat Commun 9:4610 | YES | 1 | 1 |

**The amendment, on the record.** The first protocol retrieved 0 of 3 controls. Amended to (a) describe the mechanism in plain words rather than the programme's jargon and (b) keep the term count low enough that PubMed's implicit AND does not annihilate the query. No negative finding from the pre-amendment protocol is cited.

**The mechanism, measured.** Stripping the amended P1 query one term at a time:

| terms | records | target in top 5 |
|---:|---:|---|
| 3 | 336 | False |
| 4 | 189 | False |
| 5 | 94 | False |
| 6 | 19 | False |
| 7 | 3 | True |
| 8 | 2 | True |
| 9 | 2 | True |
| 10 | 2 | True |
| 11 | 1 | True |

A query containing exactly the right words goes from **336 records to 1** as
terms are added, because PubMed ANDs them. The old census's zeros were not
evidence about the literature; they were evidence about the query. **Refusal 24
is necessary and was not sufficient.**

## G6-N specificity: cleared by reading, not by a zero

Stage 29's decoy returned 0 records and the criterion looked passed. **It was
vacuous**: the same run returned 0 for 14 of 18 claim queries. Stage 29b re-ran
every claim and the decoy as yield-matched ladders:

| terms | C1 | C2 | C3 | C4 | C5 | **N1 decoy** |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 13845 | 106 | 3 | 275 | 1892 | **11** |
| 4 | 2129 | 6 | 0 | 92 | 54 | **0** |
| 5 | 145 | 1 | 0 | 1 | 6 | **0** |
| 6 | 6 | 0 | 0 | 0 | 2 | **0** |
| 7 | 0 | 0 | 0 | 0 | 0 | **0** |
| 8 | 0 | 0 | 0 | 0 | 0 | **0** |

The decoy reaches **11 records**, in the same range as
the claims. All 11 were read; none concerns a screen contrast. **A hit count is
never an adjudication** - which is the whole reason pre-registration record 21 ruling 4 requires
the read.

## G6-2 the adjudication: 0 published, 4 partial, 1 no prior art found

| claim | state | rests on |
|---|---|---|
| **C1** | **PARTIAL** | Dempster JM et al, Jaiswal A et al |
| **C2** | **PARTIAL** | Krill-Burger JM et al, Vinceti A et al, Dempster JM et al |
| **C3** | **NO PRIOR ART FOUND** | Krill-Burger JM et al |
| **C4** | **PARTIAL** | eLife 2019 - forking paths for data exclusions; retrieved as C4-1, Int J Psychol 2024 - multiverse tutorial; retrieved as C4-2, NeuroImage 2022 - pitfalls in post hoc analyses; retrieved as C4-5 |
| **C5** | **PARTIAL** | Dempster JM et al, Krill-Burger JM et al |

**NO PRIOR ART FOUND is not NOVEL.** The sentence Paper 1 may write is *we did
not find this measured in the literature retrieved by the protocol in Methods*,
and the protocol goes in the Methods so a reader can beat it.

### C1 - PARTIAL

*Claim as written:* Entry on a union-of-dependencies gene set inflates the median |contrast| by +59 % (0.4053 -> 0.6438) over an outcome-blind rule matched on counts.

The general phenomenon - selecting on the outcome and then measuring the outcome's components - is textbook selection bias and this programme claims no credit for it. The question the census asks is whether the INSTANCE is published: does anyone report that restricting a CRISPR-RNAi comparison to a union-of-hits gene set inflates the between-screen difference, and by how much? Dempster 2019 is the closest retrieved work and it does not: it compares two CRISPR datasets, finds them highly concordant, and attributes the batch effects it does find to the reagent library and the assay length. Jaiswal 2017 analyses the consistency of two shRNA screens and attributes the inconsistency to seed-mediated off-target effects, not to gene-set selection. Neither quantifies a selection effect on the comparison.

**May be claimed:** the MEASURED SIZE of the effect in this design, against a matched outcome-blind rule, reported in magnitude as well as rank - with the explicit statement that the mechanism is standard selection bias, not a discovery

**Forbidden:** any phrasing that presents selection-on-the-outcome as a new insight

*Nearest retrieved work:*

- Dempster JM et al. Nat Commun 2019;10:5817, PMID 31862961 [DOI](https://doi.org/10.1038/s41467-019-13805-y)
- Jaiswal A et al. Genome Med 2017;9:51, PMID 28569207 [DOI](https://doi.org/10.1186/s13073-017-0440-2)

### C2 - PARTIAL

*Claim as written:* Not rescaling before differencing changes 31 % of gene-level signs, from a 2.65-fold dynamic-range difference (anchor separation 1.3799 vs 0.5208); both screens are already non-essential-centred, so the correction is one scale factor per screen, and making it per-line moves 0.65 % of signs.

The REQUIREMENT was already withdrawn at pre-registration record 13: Krill-Burger centre on non-essentials and scale on core essentials, citing Hart. The census asked whether the COST of ignoring it is published. Vinceti 2024 benchmarks eight methods for correcting copy-number and proximity bias WITHIN CRISPR screens - a different bias, and no cross-pipeline scale term. Dempster 2019 quantifies agreement between two CRISPR datasets but not the sign consequence of a cross-era CRISPR-minus-RNAi subtraction. The measured cost was not retrieved.

**May be claimed:** the measured consequence - 31 % of signs, 2.65-fold range ratio, and the finding that one scale factor per screen is sufficient while per-line moves 0.65 %

**Forbidden:** 'nobody calibrates before differencing' - withdrawn, stays withdrawn

*Nearest retrieved work:*

- Krill-Burger JM et al. Genome Biol 2023;24:192, PMID 37612728 [DOI](https://doi.org/10.1186/s13059-023-03020-w)
- Vinceti A et al. Genome Biol 2024;25:192, PMID 39030569 [DOI](https://doi.org/10.1186/s13059-024-03336-1)
- Dempster JM et al. Nat Commun 2019;10:5817, PMID 31862961 [DOI](https://doi.org/10.1038/s41467-019-13805-y)

### C3 - NO PRIOR ART FOUND

*Claim as written:* The two-point screen contrast has never been tested against graded titration; tested here it is null at every n, best case rho +0.612 at n = 10, CI [-0.029, 0.896].

Krill-Burger validate RNAi selectivity against multi-omics features, drug sensitivity and co-dependencies - all other screens - and their Discussion PROPOSES single-base-mismatch guide attenuation to explore selectivity further. Proposing the experiment is not performing the comparison. No retrieved record tests a between-screen contrast against a measured dose-response series. The protocol that returns this null is the one that retrieved all three positive controls, so this negative is a negative OF A STATED INSTRUMENT.

**May be claimed:** the comparison and its null, stated with the instrument and with Krill-Burger's proposal cited as the prior suggestion

**Forbidden:** 'first' - the word stays forbidden; 'we did not find' is the form

*Nearest retrieved work:*

- Krill-Burger JM et al. Genome Biol 2023;24:192, PMID 37612728 [DOI](https://doi.org/10.1186/s13059-023-03020-w)

### C4 - PARTIAL

*Claim as written:* Eight criteria of five kinds that could only return one answer, with the arithmetic for each.

Pre-registration record 21 ruling 5 predicted this is the claim the programme would lose, and it is. The GENERAL LESSON is a developed literature in other fields, retrieved here under its own vocabulary: researcher degrees of freedom and the garden of forking paths; specification-curve and multiverse analysis, now with tutorials and software; circular analysis / double dipping in neuroimaging; and preprocessing leakage in radiomics. Within functional genomics, Rahman 2021 (FLEX) shows a benchmark's dominant signal can be a screen-dynamics artifact rather than a dependency, and Vinceti 2024 benchmarks bias-correction methods. So neither the lesson nor benchmark-artifact analysis is ours.

**May be claimed:** the eight worked instances, each with the arithmetic of WHY the criterion could not fail, in dependency-screen gate criteria - a setting in which the meta-research literature above has not to our retrieval been applied; and the specific taxonomy of five kinds (identity, unfalsifiable threshold, bar inside the null, bar on the non-failing side, inadmissible endpoint)

**Forbidden:** 'the most transferable thing the programme has produced' as written in PAPER_1.md section 4 - it overstates against this literature and must be rewritten to cite it

*Nearest retrieved work:*

- eLife 2019 - forking paths for data exclusions; retrieved as C4-1, PMID 31841112
- Int J Psychol 2024 - multiverse tutorial; retrieved as C4-2, PMID 39030767
- NeuroImage 2022 - pitfalls in post hoc analyses; retrieved as C4-5, PMID 35970472
- Eur Radiol 2026 - preprocessing leakage amplifies performance; C4-3, PMID 42844394
- Rahman M et al. Mol Syst Biol 2021;17:e10013 (FLEX), PMID 34018332 [DOI](https://doi.org/10.15252/msb.202010013)
- Vinceti A et al. Genome Biol 2024;25:192, PMID 39030569 [DOI](https://doi.org/10.1186/s13059-024-03336-1)

### C5 - PARTIAL

*Claim as written:* A three-state cross-pipeline inventory: 1,552 differs / 531 equivalent / 377 information-insufficient of 2,460 genes, under expression entry, by two one-sided equivalence tests at delta 0.25 with BH control.

Cross-dataset agreement analysis is established: Dempster 2019 does it across multiple metrics for two CRISPR datasets, and Krill-Burger do it for CRISPR against RNAi and report selectivity classes. What was not retrieved is a THREE-STATE classification in which a gene can be declared statistically equivalent, declared different, or declared unresolvable at the available precision, with multiplicity control - the third state is what distinguishes it, and reporting the size of the unresolvable class is the part agreement metrics discard.

**May be claimed:** the three-state form and the size of the information-insufficient class (377 of 2,460, 15.3 %), framed as a reporting change to an established comparison

**Forbidden:** presenting cross-pipeline comparison itself as new

*Nearest retrieved work:*

- Dempster JM et al. Nat Commun 2019;10:5817, PMID 31862961 [DOI](https://doi.org/10.1038/s41467-019-13805-y)
- Krill-Burger JM et al. Genome Biol 2023;24:192, PMID 37612728 [DOI](https://doi.org/10.1186/s13059-023-03020-w)

## Incidental findings the census owes the programme

- **Dandage R, Landry CR. Mol Syst Biol 2019;15:e8871**, PMID 31556487 [DOI](https://doi.org/10.15252/msb.20198871) - Found in the neighbourhood sieve for C1, bears directly on GATE X's X-5. It reports that heteromeric paralogues are MORE deleterious on loss, by dosage balance and interaction partners - so paralogue buffering is not uniform and the paralogue axis of Gate X has published structure. Gate X's FAIL is unaffected (it is about adjustment stability), but any paralogue sentence in Paper 1 must cite this rather than treat buffering as a simple expectation.

- **Rahman M et al. Mol Syst Biol 2021;17:e10013 (FLEX)**, PMID 34018332 [DOI](https://doi.org/10.15252/msb.202010013) - Independent precedent for the programme's central discipline: a benchmark's dominant signal shown to be an artifact of the assay rather than biology.

## G6-1 coverage, refusal 24

Every dataset and processing method named in its own query, with counts:

| name | records |
|---|---:|
| DEMETER2 | 2 |
| DEMETER | 0 |
| CERES | 1 |
| Chronos | 1 |
| Avana | 0 |
| DRIVE | 1 |
| Achilles | 4 |
| GeCKO | 16 |
| Score | 1 |

## G6-3 source honesty: 4 of 6 sources NOT REACHED

| source | answered | note |
|---|---|---|
| PubMed / NCBI E-utilities | yes | - |
| Consensus (Semantic Scholar, OpenAlex, PubMed) | **NO** | NOT REACHED 2026-11-22: free monthly quota exhausted, resets 1 December. This is the SAME source that was out of quota on 2026-11-21 when the original census was written and reported as a census. Recorded as a gap. |
| bioRxiv / medRxiv API | yes | REACHABLE BUT NOT KEYWORD-SEARCHABLE: the API filters by date range and subject category only. A keyword census of preprints is NOT possible by this route. Recorded as a capability gap, not a null result. |
| Scopus | **NO** | NOT REACHED: no institutional access route from this session. |
| Web of Science | **NO** | NOT REACHED: no institutional access route from this session. |
| Google Scholar | **NO** | NOT REACHED: no programmatic route; blocks automated querying. |

**Scope limit.** 4 of 6 sources NOT REACHED (Consensus out of quota, Scopus, Web of Science, Google Scholar no route) and bioRxiv/medRxiv is reachable but NOT keyword-searchable. The census is PubMed-only in substance. No sentence in this programme may say 'novel' or 'first' on it.

## What this gate cannot do

G6 cannot establish novelty. It establishes that a protocol of **measured power**
(3/3 controls) and **demonstrated specificity** (decoy cleared by reading), run on
the date above against the sources above, did not retrieve a collision for C3 and
retrieved partial collisions for C1, C2, C4 and C5. The words *first*, *novel* and
*state of the art* remain forbidden in every scope.

