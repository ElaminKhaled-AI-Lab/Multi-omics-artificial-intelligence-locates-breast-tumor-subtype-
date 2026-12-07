# Project 2, stage 03 - HCC1937 and the Arm 0 calibration genes (module M11)

Generated: 2026-11-21T21:45:10

Source: DepMap 24Q4 Public (figshare 27993248, DOI 10.25452/figshare.plus.27993248.v1)

## Identity and provenance

| Field | Value |
|---|---|
| ModelID | ACH-000223 |
| CellLineName | HCC1937 |
| StrippedCellLineName | HCC1937 |
| OncotreeLineage | Breast |
| OncotreePrimaryDisease | Invasive Breast Carcinoma |
| OncotreeSubtype | Breast Invasive Ductal Carcinoma |
| OncotreeCode | IDC |
| Sex | Female |
| Age | 24 |
| PatientID | PT-Vntr9y |
| SourceType | ATCC |
| GrowthPattern | Adherent |
| PrimaryOrMetastasis | Primary |
| SampleCollectionSite | breast |
| DepmapModelType | IDC |
| RRID | CVCL_0290 |

Breast models in this release: **96**.

## CRISPR dependency, HCC1937 against the breast panel

| Gene | HCC1937 gene effect | Breast median | Breast range | HCC1937 percentile | Reading |
|---|---:|---:|---|---:|---|
| RPL9 | -1.891 | -1.965 | -2.927 to -0.994 | 60.4 | strong dependency (<= -1.0, the conventional essentiality cut) |
| RPS14 | -1.989 | -2.211 | -3.437 to -0.868 | 69.8 | strong dependency (<= -1.0, the conventional essentiality cut) |
| ALDOA | -0.857 | -1.127 | -2.137 to -0.216 | 67.9 | dependency present but below the conventional cut |

Breast models with CRISPR data: 53.

## Expression and Gate E

| Gene | HCC1937 log2(TPM+1) | Gate E |
|---|---:|---|
| RPL9 | 9.567 | **PASS** |
| RPS14 | 10.286 | **PASS** |
| ALDOA | 10.866 | **PASS** |

Criterion, fixed before the run: log2(TPM+1) >= 1.0, i.e. about TPM >= 1, the conventional floor for calling a transcript present in bulk RNA-seq.

## What this does not establish

- Dependency in DepMap is CRISPR knockout, that is near-complete loss. It says nothing about how much suppression is required, which is the whole point of S\*.
- These three genes are pan-essential by construction. Their behaviour in HCC1937 calibrates the assay; it does not indicate anything about druggable targets.
- Identity here is DepMap's record of the line, not an authentication of the vial in this laboratory. Short-tandem-repeat profiling of the working stock is a separate, necessary step before any wet-lab result stands.
