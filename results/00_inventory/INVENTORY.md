# Project 2, stage 00 - cohort inventory and Gate 0 verdict

Generated: 2026-11-26T13:44:15

Source: `/path/to/data/xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)`

## Layers, primary tumour only

| Layer | File | Samples | Primary-tumour samples | Patients |
|---|---|---:|---:|---:|
| expression | `TCGA-BRCA.star_tpm.tsv.gz` | 1226 | 1106 | 1095 |
| methylation | `brca_TCGA-BRCA.methylation450.tsv` | 890 | 789 | 782 |
| cnv | `TCGA-BRCA.gene-level_ascat3.tsv.gz` | 1060 | 1060 | 1060 |
| mutation | `TCGA-BRCA.somaticmutation_wxs.tsv.gz` | 89569 | 89169 | 969 |
| mirna | `TCGA-BRCA.mirna.tsv.gz` | 1202 | 1091 | 1078 |
| protein_rppa | `TCGA-BRCA.protein.tsv.gz` | 919 | 881 | 881 |
| accessibility | `brca_brca_peak_Log2Counts_dedup` | 74 | 74 | 74 |
| survival | `TCGA-BRCA.survival.tsv.gz` | 1232 | 1089 | 1076 |

## Complete-case intersections

| Layer set | Patients | Basal-like | Composition |
|---|---:|---:|---|
| L4_core (expr+meth+cnv+mut) | **656** | 113 | LumA 343, LumB 133, Basal 113, Her2 39, Normal 28 |
| L5 (+miRNA) | **648** | 107 | LumA 342, LumB 132, Basal 107, Her2 39, Normal 28 |
| L6 (+RPPA protein) | **528** | 88 | LumA 274, LumB 111, Basal 88, Her2 35, Normal 20 |
| L6 + survival | **523** | 86 | LumA 272, LumB 111, Basal 86, Her2 34, Normal 20 |
| L7 (+ATAC accessibility) | **35** | 6 | LumA 17, LumB 9, Basal 6, Normal 2, Her2 1 |
| L4 + ATAC | **38** | 8 | LumA 17, LumB 10, Basal 8, Normal 2, Her2 1 |

## Overall survival in the four-layer core, by PAM50

| Subtype | n | Deaths | Death fraction | Median follow-up (days) |
|---|---:|---:|---:|---:|
| LumA | 341 | 32 | 0.0938 | 847 |
| LumB | 133 | 23 | 0.1729 | 785 |
| Basal | 111 | 14 | 0.1261 | 722 |
| Her2 | 37 | 6 | 0.1622 | 622 |
| Normal | 28 | 5 | 0.1786 | 915 |

Total deaths in the core cohort: **80** of 650 patients.

## Gate 0 verdicts

**Q1_complete_case_size** - Do enough patients carry every required layer?

- criterion: >= 300 patients and >= 60 basal-like
- verdict: **PASS**

**Q2_model_class** - Does matched n support a deep architecture AS THE CONTRIBUTION?

- criterion: deep model defensible only at >= 500 matched patients for pan-subtype training, and the same within the target subtype for a subtype-specific model
- verdict: **pan-subtype PASS, TNBC-specific FAIL**
- consequence: Deep architecture may not be named as the contribution. Novelty must move to the estimand, the estimator or the evaluation quantity. Depth is an optional extension, reported only after the model-class gate.

**Q3_aggressiveness_answerable** - Can THIS cohort establish which subtype is most aggressive by outcome?

- criterion: >= 150 total deaths and >= 25 deaths in each compared subtype
- verdict: **FAIL**
- consequence: No subtype may be called 'the most aggressive in this cohort' on outcome evidence from these data. Aggressiveness must be defined by a prespecified composite of grade, stage, nodal status and proliferation, declared as a surrogate, with outcome replication deferred to an external cohort.

**Q4_treatment_resistance_analysable** - Is treatment resistance an analysable endpoint here?

- criterion: requires named agent or regimen per patient
- verdict: **FAIL**
- consequence: Drop treatment-resistance mechanism claims from the TCGA-BRCA arm. Resistance may only be addressed through an external resource that records the agent.

**Q5_receptor_status_present** - Can clinical TNBC (ER-/PR-/HER2-) be defined from the local clinical file?

- criterion: ER, PR and HER2 status columns present
- verdict: **FAIL**
- consequence: Clinical TNBC is undefined locally. Until G1 is closed, every statement is about PAM50 basal-like, which is not the same population, and must be written as basal-like.

