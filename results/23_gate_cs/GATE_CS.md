# Gate C-S — the model-class gate on survival as time-to-event

Run 2026-11-22T11:39:13. Criteria fixed by pre-registration record 17 section 6, before anything was fitted.

**Verdict: FAIL**

Cohort 523 of 528 harmonised patients evaluable for time-to-event, **66 events**, 457 censored. Five folds grouped by tissue source site, whole sites held out.

Bars, each read at runtime from the p99 of the no-signal null computed at its own covariate width and selection rule:

| width | bar |
|---|---:|
| single_modality_screened | 0.6243 |
| concatenation_k10_p60 | 0.605 |
| concatenation_k2_p12 | 0.6413 |
| two_fixed_covariates | 0.6293 |
| one_fixed_covariate | 0.5942 |

each criterion is judged against the p99 of the no-signal null computed at ITS OWN covariate width and selection rule; a null borrowed across widths is a different criterion CS-2's bar is read at runtime from stage 22's no-signal null p99; it is not typed into the gate script

## CS-0 admissibility

PROVENANCE. Overall survival is recorded in the clinical follow-up table and is not computed from any measured modality.

Supporting diagnostic — each modality's unsupervised leading axis, scored directly against the outcome:

| modality | leading-axis Harrell's C |
|---|---:|
| expression | 0.5653 |
| methylation | 0.5152 |
| cnv | 0.5272 |
| mutation | 0.5497 |
| mirna | 0.5126 |
| rppa | 0.5573 |

for a censored outcome a high value would indicate strong ASSOCIATION, not derivation, and would not by itself make the endpoint inadmissible. Contrast Gate C's E1, where PC1 alone reached AUROC 0.9897 on a label that IS an expression centroid call.

**ADMISSIBLE**

## CS-1 resolution — the positive control

pathologic stage (ordinal I-IV) and age at diagnosis, both external to every omics layer; both present for 507 patients.

Pooled out-of-fold Harrell's C **0.747** against the bar 0.6293 → **RESOLVED**.

stage 22b, no-signal null for TWO FIXED covariates with no screening - the control's own width. Judging it against the screened nulls (0.64 and 0.64) would hold it to a selection-inflated bar it has no reason to clear.

the endpoint carries recoverable signal at this sample size, so a PASS would be a licence rather than an absence of evidence

## CS-2 the model-class question

PASS only if NO simple omics baseline exceeds the p99 of the no-signal null computed at its own covariate width and selection rule

| baseline | Harrell's C | its bar | status |
|---|---:|---:|---|
| B0_degenerate_kmeans | 0.5651 | 0.5942 | within null |
| B1_metadata_only | 0.5446 | — | — |
| B1c_clinical_stage_age | 0.747 | — | — |
| B2_single_expression | 0.5566 | 0.6243 | within null |
| B2_single_methylation | 0.6489 | 0.6243 | ABOVE |
| B2_single_cnv | 0.5355 | 0.6243 | within null |
| B2_single_mutation | 0.5355 | 0.6243 | within null |
| B2_single_mirna | 0.4358 | 0.6243 | within null |
| B2_single_rppa | 0.6762 | 0.6243 | ABOVE |
| B3_concat_k10_p60 | 0.6311 | 0.605 | ABOVE |
| B3b_concat_k2_p12 | 0.5616 | 0.6413 | within null |

Best **estimable** simple omics baseline **B2_single_rppa = 0.6761739362768018**. Above their own bar: B2_single_methylation, B2_single_rppa, B3_concat_k10_p60. Not estimable: none.

a number is a result only if every fold converged and every patient was scored; a nan is never read as 'within null' (pre-registration record 17 ruling 6)

**CS-2: FAIL**

## CS-3 power declaration

| null | draws | mean | sd | p95 | p99 | max |
|---|---:|---:|---:|---:|---:|---:|
| no signal, single_modality (10 screened from 5000) | 200 | 0.5006 | 0.0542 | 0.589 | 0.6243 | 0.6493 |
| no signal, concat_k10_p60 (1.1 events/variable) | 200 | 0.4977 | 0.0503 | 0.5809 | 0.605 | 0.7012 |
| no signal, concat_k2_p12 (5.5 events/variable) | 200 | 0.5004 | 0.0524 | 0.5918 | 0.6413 | 0.6515 |
| no signal, p1_fixed_no_screening | 400 | 0.4914 | 0.0496 | 0.5706 | 0.5942 | 0.6173 |
| no signal, p2_fixed_no_screening | 400 | 0.4963 | 0.0566 | 0.5825 | 0.6293 | 0.6438 |
| outcome permutation, real expression | 100 | 0.4997 | 0.0598 | 0.6105 | 0.6317 | 0.6376 |

computed with a diverging plain Newton; 12 paired draws differ by up to 0.1064 in Harrell's C. Replaced by stage 22d. The single-modality null is unaffected: 30 paired draws, max difference 0.000e+00.

Every bar is the p99 of its own null: **True**. The concatenation bar sits at or above the outcome-permutation p99: **False**.

Estimators validated before use, in this run and in the null run. Our own first-order condition: gradient norm **2.2292224496968654e-09** against a tolerance of 1e-08 — evidence that depends on no other software. Agreement with lifelines CoxPHFitter, penalizer 0, precision 1e-12: coefficients 2.1012774853446103e-11, concordance 0.0. Verdict **AGREES**; in the null run, **AGREES**.

## CS-4 leakage diagnostic

Random split 0.5611 against site-grouped 0.5566 (gap +0.0045). Fold membership alone **0.5299**.

a positive gap means the random split is optimistic and the site-grouped design was the right primary

## CS-5 arithmetic

| fold | n | events |
|---|---:|---:|
| 0 | 105 | 29 |
| 1 | 105 | 4 |
| 2 | 105 | 9 |
| 3 | 104 | 12 |
| 4 | 104 | 12 |

66 events in total. Events per variable: single modality **6.6**, concatenation **1.1**. k was set from the event count, not from performance.

## What this verdict permits

PASS licenses complexity on this endpoint. FAIL forbids building or claiming a novel architecture for it. NO VERDICT means the endpoint could not judge the question and neither answer may be reported.

a PASS here means the endpoint carries signal (CS-1, clinical) and that no simple OMICS model extracts anything above the no-signal null. It licenses building, not succeeding: any architecture built under it must be evaluated against the CLINICAL baseline, never against noise, and must beat it to be worth reporting. If omics carries no prognostic information at this event count, complexity will not recover it, and that too is a reportable result.

Not permitted:

- S* in any form
- any architecture-novelty claim on a FAILED or NO VERDICT endpoint
- re-reading Gate C's subtype FAIL as evidence about integration (refusal 27, pre-registration record 17 ruling 3)

median imputation INSIDE the training fold for every fitted model, as Gate C did. The two unsupervised diagnostics - CS-0's leading axis and the B0 k-means baseline - are whole-cohort by construction and use whole-cohort medians; this is declared, reads no label, and does not enter CS-2's comparison except through B0.

487 antibodies. A panel, never 'the proteome'. stage 22's no-signal null, from which CS-2's bar is read, ran on random-normal features with no missing values, so the imputation rule cannot shift the bar.

## Amendments to this artifact

Additive only. Nothing above is edited away; each entry says what was wrong and what the correct value is.

**AMENDMENT_1_bar_source_string_quoted_round_numbers**

- *type*: additive correction to a descriptive string; no number used in any comparison changed
- *the_text*: CS_1_resolution.bar_source said the screened nulls were '0.64 and 0.64'
- *the_actual_values*: {'single_modality_screened_p99': 0.6243, 'concatenation_k10_p60_p99': 0.605, 'concatenation_k2_p12_p99': 0.6413}
- *why_it_matters*: the point the sentence makes is unchanged - CS-1's two fixed covariates must not be judged against a selection-inflated bar - but a rounded pair of identical-looking numbers in an artifact is exactly the kind of thing this programme has learned to distrust. The script text is corrected for future runs.

