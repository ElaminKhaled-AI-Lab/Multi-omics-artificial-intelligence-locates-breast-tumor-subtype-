# Stage 53 — the feature-deletion control on the five-class endpoint

Run 2026-11-27T02:21:07+00:00. Code `code/53_deletion_control_fiveclass.py`, sha256[:16] `cadad7b72aab4e75`, copied beside this file. Pre-registered in `docs/STAGES_53_54_55_SPEC.md` (`10e2f8b4e0d767ed`) and its addendum (`a959ff35ab75bc2c`), both written before this ran.

## The declared bar, quoted verbatim

> Retention is five-class accuracy at k = 1000 minus five-class accuracy at k = 0. If retention lies within twice the draw-to-draw spread of the k = 0 arm, the circularity reading extends to the leading endpoint, which weakens the manuscript's own lead result and must be written up as such. If accuracy falls by more than twice that spread, E5 is the non-circular endpoint of the two, the field's use of it is vindicated, and the lead result strengthens. Both outcomes are reportable; the manuscript paragraph is written after the number.

## Verdict: **NO_VERDICT_prereg_power_control_C53_1_FAILED**

The k=0 protocol B cell re-derives stage 32's **0.8958** exactly, which is the fixture the whole stage rests on.

| partition | accuracy k=0 | accuracy k=1000 | retention | twice the spread | within |
|---|---:|---:|---:|---:|---|
| protocol_B_site_grouped | 0.8958 | 0.8523 | -0.0435 | 0.02 | no |
| protocol_A_secondary_partition | 0.9034 | 0.8542 | -0.0492 | 0.02 | no |
| protocol_A_random_ungrouped_20_draws | 0.9092 | 0.8568 | -0.0524 | 0.02 | no |

## The full deletion grid, protocol B

| deleted top k | accuracy | macro-F1 |
|---:|---:|---:|
| 0 | 0.8958 | 0.8094 |
| 50 | 0.9015 | 0.843 |
| 200 | 0.8958 | 0.8322 |
| 1000 | 0.8523 | 0.7791 |
| 5000 | None | None |

k = 5000 is null: deleting the top 5,000 of a 5,000-feature pool leaves nothing to fit. Stage 21's control A3 returned null at this same k for this same reason.

## C53-1, the pre-registered power control: **FAIL**

| signal a | accuracy k=0 | accuracy k=1000 | accuracy lost | label learnable | deletion resolvable |
|---:|---:|---:|---:|---|---|
| 0.0 | 0.4091 | 0.3769 | 0.0322 | no | yes |
| 0.25 | 0.3883 | 0.411 | -0.0227 | no | no |
| 0.5 | 0.3864 | 0.375 | 0.0114 | no | no |
| 1.0 | 0.4678 | 0.4886 | -0.0208 | no | no |
| 2.0 | 0.5284 | 0.5379 | -0.0095 | no | no |
| 4.0 | 0.5379 | 0.5417 | -0.0038 | no | no |
| 8.0 | 0.5758 | 0.5909 | -0.0151 | yes | no |

deletion does not lower accuracy at the highest signal level, so under the pre-registration this control has NO POWER and stage 53 returns NO VERDICT. The measured reason is in the next field: the label's signal is spread across all 5000 prefiltered features while the estimator only ever sees the in-fold top 500, so the label is barely learnable at any signal level and deletion has almost nothing to delete. That is a property of this control's construction, not of the deletion arm, which is why C53-1b is added as an amendment rather than the result being read around.

## C53-1b, the amended power control: **FAIL**

C53-1's label is carried by all 5,000 prefiltered features and the estimator sees 500 of them, so the label is barely learnable and deletion cannot lower an accuracy that was never raised. Nothing is read around: C53-1's FAIL stands above and this is an addition.

| signal a | accuracy k=0 | accuracy k=1000 | accuracy lost | label learnable | deletion resolvable |
|---:|---:|---:|---:|---|---|
| 0.0 | 0.3409 | 0.3504 | -0.0095 | no | no |
| 0.5 | 0.4527 | 0.4261 | 0.0266 | no | yes |
| 1.0 | 0.4394 | 0.4564 | -0.017 | no | no |
| 2.0 | 0.5246 | 0.4792 | 0.0454 | no | yes |
| 4.0 | 0.5663 | 0.5587 | 0.0076 | yes | no |
| 8.0 | 0.5568 | 0.5985 | -0.0417 | yes | no |

even with the label's signal on a small carrier set, deletion did not resolvably lower accuracy at the highest signal level. The deletion arm has no demonstrated power on this endpoint under either construction, and stage 53's retention number cannot be read as evidence either way.

## What may and may not be written from this stage

stage 53 returns no verdict, so the manuscript may NOT claim on this stage that the circularity reading extends to E5, and may not claim that it does not. What the manuscript may say is that the deletion control was run on E5, that its pre-registered power control failed, that the retention number is -0.0435 against a yardstick of 0.02, and that under an amended power control that does have power the reading would be 'E5_IS_THE_NON_CIRCULAR_ENDPOINT'. The gap between those two sentences is the result.

## What this stage does not establish

- that a model has stopped using the label, only that the endpoint does not depend on those particular features
- Venet and colleagues' null applies to this deletion arm exactly as it applies to stage 21's control A3
- anything about the quantity this programme bars; it is absent here under every wording
- that pre-registration record 29 authorised this stage - no such record exists in this repository (addendum section A)

## Where the spec was unrunnable as written

- **20 draws per cell, both protocols from the two splits files** — splits_primary.tsv and splits_secondary.tsv are each a single partition; stage 32 builds its 20-draw protocol A at runtime Substitute: protocol A is stage 32's twenty random ungrouped partitions reproduced bit-for-bit, which is the only arm carrying a draw-to-draw spread; protocol B and the secondary partition are each reported as the single partition they are (addendum sections B3 and B4).
- **k = 5000 in the deletion grid** — the variance prefilter is 5,000 features, so deleting the top 5,000 leaves nothing to fit; stage 21's control A3 returned null at this same k for this same reason Substitute: the cell is computed, returns null, and is reported as null rather than dropped (addendum section D1).
