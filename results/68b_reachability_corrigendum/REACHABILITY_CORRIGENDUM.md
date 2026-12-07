# Stage 68b — corrigendum to stage 68

Run 2026-11-30T13:50:34Z. Code `code/68b_reachability_corrigendum.py`, sha256₁₆ `479dd93f0b5af716`. **No number in stage 68 is revised.**

## The defect

Stage 68's `c_one_test.both_answers_were_reachable.why` asserts that the instrument returns a non-significant p on other composition variables. Stage 68's own context block reports all six of them significant at 0.05. The conclusion survives; the stated reason does not.

## Section 1 — reachability, measured

10,000 permutations of the basal-like label on percent_tumor_cells: **0.0484** of permutations return p < 0.05 against a nominal 0.05, and the permutation p of the observed split is 0.038196180381961806. Real PAM50 contrasts on the same variable: **10 of 15** return non-significant.

## Section 2 — multiplicity

| variable | p | BH q | survives Bonferroni 0.05/7 |
|---|---:|---:|---|
| percent_tumor_cells | 0.03935 | 0.03935 | NO |
| percent_stromal_cells | 0.03726 | 0.03935 | NO |
| percent_normal_cells | 0.02061 | 0.02886 | NO |
| percent_lymphocyte_infiltration | 0.01916 | 0.02886 | NO |
| percent_monocyte_infiltration | 0.003792 | 0.008848 | yes |
| percent_neutrophil_infiltration | 0.0004423 | 0.003096 | yes |
| percent_necrosis | 0.00102 | 0.003571 | yes |

The pre-registered variable, percent_tumor_cells, clears the unadjusted 0.05 it was pre-registered against and does **not** clear 0.05/7. 3 of seven clear Bonferroni, 7 of seven clear BH.

## What this stage does NOT establish

- any revision to stage 68's label, cross-tabulation, join audit or fixtures - every one of those numbers stands and was re-read, not recomputed from the source store
- that the composition imbalance explains or confounds any integration result in this programme; an imbalance is a reason to adjust and test
- that a permutation null validates the pathologist scores; it characterises the test, not the measurement
- that the Bonferroni family of seven is the right family; it is the family stage 68 created by reporting seven tests, and a reader who treats the pre-registered variable as a single test is reading stage 68's pre-registration as written
- anything about cellular uptake, gene silencing or cell death; nothing was assayed and no bench experiment was performed
