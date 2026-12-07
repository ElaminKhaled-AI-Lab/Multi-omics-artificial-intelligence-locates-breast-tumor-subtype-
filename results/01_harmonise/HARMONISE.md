# Project 2, stage 01 - harmonisation (Phase 1, module M2)

Generated: 2026-11-21T21:23:44

## Cohort, and what each join cost

| After adding | Patients | Lost at this join |
|---|---:|---:|
| expression | 1095 | 0 |
| methylation | 780 | 315 |
| cnv | 754 | 26 |
| mutation | 656 | 98 |
| mirna | 648 | 8 |
| protein_rppa | 528 | 120 |

**Frozen cohort: 528 patients.** Digest `ffd84946402c80ad`. Later stages read `cohort_definition.json`; they do not re-derive membership.

## PAM50 composition

- BRCA_LumA: 262
- BRCA_LumB: 107
- BRCA_Basal: 86
- BRCA_Her2: 34
- BRCA_Normal: 20
- NO_CALL: 19

PAM50 provenance is **unverified** (gap G5) and no published number may rest on it yet.

## Batch

Proxy: tissue source site (TCGA barcode field 2). 35 sites.

> Plate and portion are NOT recoverable: the Xena matrices are collapsed to sample level, and Project 1's matrices to patient level. TSS is therefore the only batch proxy available, and it is a weaker one than plate.

Sites contributing exactly one patient: 9. These cannot be held out individually and travel with whichever fold they land in.

## Purity

- with an ABSOLUTE call: **504**
- without: **24** - to be dropped rather than imputed wherever purity enters a model, following Project 1's rule

## Splits, written before any matrix was read

- **Primary**: grouped by tissue source site, whole sites held out, 5 folds. Patients per fold: {1: 106, 2: 106, 4: 105, 3: 105, 0: 106}
- **Secondary**: stratified random by PAM50; a diagnostic, NOT a validation, seed 20261122. Patients per fold: {0: 108, 1: 107, 2: 105, 3: 105, 4: 103}

## The two layers Project 1 did not use

| Layer | Features | Patients | Missing fraction | Patients with >1 aliquot |
|---|---:|---:|---:|---:|
| mirna | 1881 | 528 | 0.0000 | 5 |
| protein_rppa | 487 | 528 | 0.0661 | 0 |

> 487 antibodies. This is a reverse-phase protein array panel, not a proteome, and must never be described as proteomics.

## Index maps into Project 1

Project 1's matrices are read, never copied or modified. Each entry below gives the column indices this cohort occupies in them.

| Matrix | Source columns | Unmapped |
|---|---:|---:|
| expression_tumor | 657 | 0 (0.0000%) |
| methylation_tumor | 657 | 0 (0.0000%) |
| cnv_tumor_ploidy_log2 | 657 | 0 (0.0000%) |
| mutation_tumor | 657 | 0 (0.0000%) |

## Gate L

**PASS.** splits are written to disk before any matrix is read, and this module computes no scaling, centring, imputation or feature-selection statistic.

What it does not guarantee:

- Downstream stages must still fit every scaler, imputer and feature filter inside the training fold. This gate only certifies that stage 01 did not.
- The batch proxy is tissue source site, not plate; residual plate effects cannot be held out with these inputs.
- The primary split holds out whole tissue source sites, so a site-correlated subtype imbalance across folds is possible and must be reported by the stage that uses the splits.

## Fold balance, checked rather than assumed

The primary split holds out whole tissue source sites, so subtype balance is not
guaranteed by construction. Measured:

| Fold | LumA | LumB | Basal | Her2 | Normal | No call | Total | Purity missing |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 55 | 18 | 18 | 3 | 5 | 7 | 106 | 7 |
| 1 | 54 | 24 | 15 | 8 | 1 | 4 | 106 | 0 |
| 2 | 49 | 21 | 14 | 12 | 6 | 4 | 106 | 2 |
| 3 | 56 | 21 | 20 | 5 | 1 | 2 | 105 | 6 |
| 4 | 48 | 23 | 19 | 6 | 7 | 2 | 105 | 9 |

**Basal-like is adequately balanced**: 14 to 20 per fold, a 1.43-fold range.

**HER2-enriched is not**: 3 to 12 per fold, a 4-fold range. Any HER2-specific
quantity must not be estimated fold-wise on this split, and the secondary
stratified split is the diagnostic to use if that question arises.

**Purity availability is uneven** across folds (0 to 9 patients missing a call).
Since patients without a call are dropped rather than imputed wherever purity
enters a model, effective fold sizes differ in purity-adjusted analyses and the
stage reporting them must say so.
