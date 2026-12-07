# Stage 56 — the five-class deficit at matched total dimensionality

Run 2026-11-27T02:52:41+00:00. Code `code/56_matched_budget.py`, sha256[:16] `395cf9caab37638e`, copied beside this file. Pre-registered in `docs/STAGE_56_SPEC.md` (`099721ed14326506`), written before this ran, on pre-registration record 29, ruling 9.

## The declared bar, quoted verbatim

> The budget reading is supported if Arm T at b = 3000 falls to within twice the across-draw spread of Arm T at the matching budget of 0.8428 - that is, if the transcriptome alone, given 3,000 of its own features, loses the deficit too. The allocation reading is supported if Arm P or Arm E at b = 500 recovers to within twice that spread of Arm T at b = 500, while Arm T at b = 3000 does not fall. Both supported is reported as both, with no ranking. Neither supported means dimensionality at matched budget does not explain the deficit, and stage 55's dimensional reading is then restricted to the permuted-column construction that produced it.

## Verdict: **ALLOCATION_READING_SUPPORTED_deficit_is_about_spending_a_budget_across_layers**

at matched total dimensionality the concatenation does not give up accuracy, so the deficit is a statement about allocating a budget across layers

Fixtures hold: arm T at b=500 returns **0.8958** and arm E at b=3000 returns **0.8428**, reproducing stage 32 exactly.

## Accuracy against total feature budget, site-grouped

| total budget | arm T, transcriptome | arm P, pooled selection | arm E, equal allocation |
|---:|---:|---:|---:|
| 500 | 0.8958 | 0.9053 | 0.8447 |
| 1000 | 0.8996 | 0.8864 | 0.8485 |
| 2000 | 0.892 | 0.8826 | 0.8352 |
| 3000 | 0.8845 | 0.8826 | 0.8428 |

Yardsticks: twice the across-draw spread of arm T is **0.02** at b=500 and **0.0154** at b=3000.

## Controls

| control | outcome |
|---|---|
| C56-1 composition | **PASS** |
| C56-2 permuted anchor | **THIRD_READING_added_columns_cost_accuracy_only_when_they_are_not_the_transcriptomes_own** |

arm T holds its accuracy at 3,000 of its own features while the transcriptome plus 2,500 permuted columns does not, so added columns cost accuracy only when they are not the transcriptome's own. Neither stage anticipated this and it is reported as a third reading, not folded into either of the two.

## Layer composition of arm P's in-fold selection

| total budget | expression share | composition |
|---:|---:|---|
| 500 | 0.5944 | {'expression': 1486, 'methylation': 953, 'cnv': 0, 'mutation': 3, 'mirna': 40, 'rppa': 18} |
| 1000 | 0.5978 | {'expression': 2989, 'methylation': 1840, 'cnv': 0, 'mutation': 5, 'mirna': 119, 'rppa': 47} |
| 2000 | 0.5608 | {'expression': 5608, 'methylation': 3868, 'cnv': 48, 'mutation': 5, 'mirna': 365, 'rppa': 106} |
| 3000 | 0.5365 | {'expression': 8048, 'methylation': 5977, 'cnv': 197, 'mutation': 5, 'mirna': 574, 'rppa': 199} |

## What this stage does not establish

- that any arm is preferable to any other
- that any feature budget is right or wrong; a budget is a design choice and this stage measures what the choice is worth, not what it should be
- that the pattern would hold on another cohort, estimator, endpoint or selection statistic
- anything about the quantity this programme bars; it is absent here under every wording
- that the RPPA panel is anything other than a 487-antibody reverse-phase array
- that any experiment on cells was performed; no reagent exists and nothing was assayed
