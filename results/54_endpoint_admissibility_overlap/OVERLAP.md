# Stage 54 — the keystone: endpoint expression features against the RNA-interference-admissible gene set

Run 2026-11-27T02:14:36+00:00. Code `code/54_endpoint_admissibility_overlap.py`, sha256[:16] `5f5bd885ed94f939`, copied beside this file. Pre-registered in `docs/STAGES_53_54_55_SPEC.md` (`10e2f8b4e0d767ed`) and `docs/STAGES_53_54_55_PREREG_ADDENDUM.md` (`a959ff35ab75bc2c`), both written before this ran.

## The declared bar, quoted verbatim

> R resolvably below 1 - a 95% interval whose upper bound is below 1 - supports the keystone at that endpoint and k. An interval covering or lying above 1 falsifies it at that endpoint and k. The keystone is supported overall only if the interval excludes 1 below for both endpoints at k = 1000, under at least one protocol, and the direction is the same in every cell computed. Any other pattern is a partial or failed result and is reported as one.

## Verdict: **FALSIFIED**

| endpoint | protocol | R at k=1000 | 95% interval | excludes 1 below |
|---|---|---:|---|---|
| E1 | protocol_B_site_grouped | 0.6147 | [0.4457, 0.7991] | yes |
| E1 | protocol_A_secondary_partition | 0.6421 | [0.4586, 0.8408] | yes |
| E1 | protocol_A_random_ungrouped_20_draws | 0.6771 | [0.511, 0.856] | yes |
| E5 | protocol_B_site_grouped | 0.8481 | [0.6534, 1.0566] | no |
| E5 | protocol_A_secondary_partition | 0.8154 | [0.6219, 1.0227] | no |
| E5 | protocol_A_random_ungrouped_20_draws | 0.772 | [0.5911, 0.9529] | yes |

## Backgrounds

Primary, as specified: **1305 of 15222** admitted, f_background **0.085731**. Pool-restricted secondary: 128 of 3197, f **0.040038**. Excluded as undecided, with an expression row: **1143**.

## Controls

| control | outcome | what it establishes |
|---|---|---|
| C54-1 expression-matched null | **PASS** | whether R survives matching on cohort mean expression and variance |
| C54-2 instrument direction | **PASS** | only whether the direction survives the restriction to this cohort's gene space; it cannot falsify the instrument, which stage 39 settled |
| C54-3 as written | **PASS** | nothing: f_endpoint is identically 1, so this control could not have returned anything else (refusal 23's pattern) |
| C54-3b amendment | **PASS** | the statistic resolves an admitted fraction of **0.15** against the background's **0.0857** at a set size of 1000 |

## What this stage does not establish

- that a gene which is admissible is a therapeutic target
- that a gene which is not admissible is undruggable by any modality
- that the overlap would be the same in another cohort, cell-line panel or screening library
- anything about the quantity this programme bars; it is absent here under every wording
- that any experiment was performed; no reagent exists and nothing was assayed
- that pre-registration record 29 authorised this stage - no such record exists in this repository (addendum section A)

## Where the spec was unrunnable as written

- **results/01_harmonise/mrna_tumor.npy** — does not exist.  Substitute: results/03_matrices/expression_tumor.npy in Project 1, read read-only through results/01_harmonise/project1_index_map.json key expression_tumor, exactly as stages 20, 21 and 32 read it (addendum section B1).
- **expression rows keyed so as to join ADMISSION.json directly** — expression rows are version-suffixed ENSG identifiers and ADMISSION.json is keyed by HGNC symbol Substitute: the GENCODE v36 gene probemap named above (addendum section B2).
- **protocol A and protocol B both from splits_primary.tsv and splits_secondary.tsv, with 20 draws per cell** — splits_secondary.tsv is a single PAM50-stratified patient-level partition, not 20 draws; stage 32 builds protocol A at runtime Substitute: protocol A is stage 32's twenty random ungrouped partitions, reproduced bit-for-bit; splits_secondary.tsv is reported as one named partition in addition, so the file the spec names is not dropped (addendum section B3).
