# Stage 55b — permutation efficacy, and the control stage 55 did not run

Run 2026-11-27T02:59:59+00:00. Code `code/55b_permutation_efficacy.py`, sha256[:16] `f7cdcd74e3ffaf99`, copied beside this file. A **declared amendment** to stage 55's control C55-1. **Stage 55's verdict is not reopened.**

## Why this exists

Stage 55 *asserted* that permuting the added columns destroys their association with the label. The benchmarking discipline requires that to be **measured**. It is measured here.

## A premise that had to be corrected before computing

this control was requested on the premise that stage 55 used a ROW-WISE permutation, which preserves a block's covariance matrix. Stage 55 in fact draws a fresh independent permutation per column, which does not. The pre-stated expectation was corrected accordingly before computation, because adopting the premise unchanged would have manufactured a failure out of a misreading of the construction. The control that the premise describes was genuinely missing and is run here as C55-3.

## C55-2, permutation efficacy: **PASS**

| quantity, added columns only | before | after | label-permuted null |
|---|---:|---:|---|
| mean abs F against the label | 10.321 | 0.9682 | [0.8379, 1.1314] |
| max abs F against the label | 271.0943 | 7.9726 | upper bound 15.6083 |
| mean abs off-diagonal correlation | 0.0634 | 0.0302 | — |

the permutation does what stage 55 asserted: the added columns' association with the label is indistinguishable from the label-permuted null in both the mean and the maximum, so no single informative column survives. The 0.8295 arm is a noise arm and stage 55's dimensionality reading is supported by measurement rather than by assertion.

## C55-3, the shared row permutation: **indistinguishable_both_anchors_within_the_yardstick**

stage 55 permuted each column independently, which destroys internal covariance as well, so the question of whether internal structure alone can cost accuracy was never asked

Site-grouped accuracy **0.8352**, against the concatenation's 0.8428 and the per-column permuted arm's 0.8295, yardstick 0.02. Internal mean abs off-diagonal correlation of this block is 0.0634 against the raw block's 0.0634.

## What this stage cannot establish

- that the added columns carry no information of any kind; only that the statistic the estimator consumes finds none
- that a different estimator or statistic could not extract something
- anything about the quantity this programme bars; it is absent here under every wording
- that any experiment on cells was performed
