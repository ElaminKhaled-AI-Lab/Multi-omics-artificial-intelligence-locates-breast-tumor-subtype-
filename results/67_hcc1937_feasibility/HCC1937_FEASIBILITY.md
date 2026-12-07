# Stage 67 — model-side feasibility of the admitted set in HCC1937

Artifact digest `1610c968a56d848a`, code `f6f74a318260ded4` (copy beside it).

Licensed by pre-registration record 32 §3.5 route B2 (amended and renamed). **Objective 5 only** — the Objective 6 traceability claim is struck.

HCC1937 = `ACH-000223`, verified against `Model.csv`: Breast / Breast Invasive Ductal Carcinoma, RRID CVCL_0290.

## The four pre-fixed counts, out of 1,345 admitted genes

| what was counted | genes |
|---|---:|
| (a) carry an HCC1937 expression value | 1287 |
| (b) carry an HCC1937 Chronos gene effect | 1250 |
| (c) clear the pre-fixed floor log2(TPM+1) ≥ 1.0 | 1170 |
| (d) pass the conventional cut gene effect ≤ -1.0 | 582 |
| both a value and a gene effect | 1250 |
| clear the floor **and** pass the conventional cut | 582 |
| pass the looser -0.5 cut — **POST HOC** | 821 |

## Control 1 — the cross-assay percentile, the falsifier that already fired

| set | paired genes | r² | Spearman ρ | bottom-decile concordance | chance |
|---|---:|---:|---:|---:|---:|
| the 1,345 admitted genes | 1236 | 0.0283 | 0.1659 | 0.16 | 0.1028 |
| every gene with a percentile in both assays | 14825 | 0.001 | 0.031 | 0.1176 | 0.101 |

the line's selectivity percentile within the breast panel is WITHDRAWN as a reported quantity of this programme.

The bar is recorded as **not blind**: pre-registration record 32 already reported r^2 about 0.03 and bottom-decile concordance at chance for this control, so the numbers were seen before this bar was written down. The bar is recorded as NOT BLIND. What this run adds is the re-measurement from the files, with the gene sets and the chance expectation stated, not an independent test of the same hypothesis.

## Control 2 — leave-HCC1937-out admission z

- 1345 admitted genes tested; 1325 lost a panel line when the column was dropped.
- **13** changed state (0.009665 of the set) with the bands recomputed over 81 lines.
- transitions: {'admitted -> not_resolved_at_this_reagent_depth': 13}
- leave-out z minus stage-39 z: mean 0.010241, max |Δ| 0.1856.
- bands frozen at stage 39 instead (secondary): 12 of 1,345 no longer admitted.

## Fixtures

| fixture | held | detail |
|---|---|---|
| F6_admission_counts | yes | ADMISSION.json admitted=1345 panel_columns=82; expected 1345 and 82 |
| F4a_breast_models_96 | yes | Model.csv Breast lineage models = 96; stage 03 recorded 96 |
| F1_expression_three_genes | yes | measured {'RPL9': 9.567157525180694, 'RPS14': 10.286326727090549, 'ALDOA': 10.86611979330307} against results/03_cellline/cellline_m11.json {'RPL9': 9.567157525 |
| F4b_breast_models_with_crispr_53 | yes | breast models with a CRISPR row = 53; stage 03 recorded 53 |
| F2_crispr_effect_three_genes | yes | measured {'RPL9': -1.891238964391318, 'RPS14': -1.9892616471418585, 'ALDOA': -0.8567330479126465} against stage 03 {'RPL9': -1.891238964391318, 'RPS14': -1.9892 |
| F3_breast_percentile_three_genes | yes | measured {'RPL9': {'n': 48, 'pct': 60.4}, 'RPS14': {'n': 53, 'pct': 69.8}, 'ALDOA': {'n': 53, 'pct': 67.9}} against stage 03 {'RPL9': {'n': 48, 'pct': 60.4}, 'R |
| F5_rule_reimplementation_matches_stage39 | yes | 0 band mismatches, 0 state mismatches and 0 z mismatches over 17309 genes recorded by stage 39 |

## Hard scope
- The admission instrument's inputs are four cell-line and reference-geneset files with ZERO rows from the 528-patient cohort, so this stage contains no patient-derived quantity.
- The arrow this stage closes runs from a cell-line panel to a member of that panel. It serves Objective 5 only; the Objective 6 traceability claim is STRUCK.
- Nothing here was assayed. No computation in this stage demonstrates cellular uptake, gene silencing or cell death, and no bench experiment was performed.
- This cohort's label is PAM50 basal-like. HCC1937 is recorded by DepMap as Breast Invasive Ductal Carcinoma; it is not called TNBC anywhere in this artifact.
- A CRISPR gene effect is near-complete knockout. It is not a suppression requirement and says nothing about how much knockdown would be needed.

## What this stage does NOT establish
- that any admitted gene is a target, a candidate or a priority: nothing here ranks and nothing here nominates
- that HCC1937 is selectively dependent on anything: control 1 withdrew the percentile that would have said so
- that the admission instrument is independent of HCC1937: control 2 measures the dependence rather than removing it
- any patient-derived quantity whatsoever: no row of the 528-patient cohort was read
- any suppression requirement, depth, dose or concentration
- cellular uptake, gene silencing, cell death or any phenotype
- that the vial of this line in any laboratory is this line: short-tandem-repeat authentication is a separate, unperformed step
- that a gene below the expression floor is absent from HCC1937: a missing column is missing data

## Carried from the admission artifact, verbatim
- not a suppression requirement, and not differenceable against one
- not an efficacy prediction: every quantity here is measured in the screen or derived from it arithmetically
- not a statement about any single cell line: the unit of observation is the gene's mean across the panel

the stage-67 assignment and pre-registration record 32 section 3.5 both attribute to ADMISSION.json the line that the instrument 'ranks no therapeutic target'. That exact phrase is NOT in results/39_admission/ADMISSION.json or ADMISSION.md; the words 'rank' and 'therapeutic' do not occur in either file. The three lines above are what the artifact actually says, and they are carried verbatim in their place. The intent is unchanged and stronger: the instrument nominates nothing.

