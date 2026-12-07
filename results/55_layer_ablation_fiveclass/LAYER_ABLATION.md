# Stage 55 — per-layer and leave-one-layer-out on the five-class endpoint

Run 2026-11-27T02:46:53+00:00. Code `code/55_layer_ablation_fiveclass.py`, sha256[:16] `7a31b26a485caf6e`, copied beside this file. Pre-registered in `docs/STAGES_53_54_55_SPEC.md` (`10e2f8b4e0d767ed`) and its addendum (`a959ff35ab75bc2c`), both written before this ran.

## The declared bar, quoted verbatim

> If some single leave-one-out concatenation recovers accuracy to within twice the spread of the transcriptome-alone arm, the deficit is attributable to the omitted layer and the manuscript names it. If no single removal recovers it, the deficit is dimensional rather than attributable. If two or more removals recover it, no single layer is responsible and the result is reported as the set of layers whose removal recovers accuracy, with no ranking among them.

## Verdict: **DEFICIT_DIMENSIONAL_NO_SINGLE_REMOVAL_RECOVERS**, with C55-1 **PASS_dimensional**

the control attributes the deficit to dimensionality at this feature budget and no single removal recovers accuracy. Both lines of evidence point the same way and the manuscript names no layer.

The reference arms reproduce stage 32 exactly: transcriptome alone **0.8958**, six-layer concatenation **0.8428**, site-grouped.

## Every arm, site-grouped, five-class accuracy

| arm | layers | columns before selection | accuracy | macro-F1 |
|---|---:|---:|---:|---:|
| single_expression | 1 | 5000 | 0.8958 | 0.8094 |
| single_methylation | 1 | 5000 | 0.7917 | 0.755 |
| single_cnv | 1 | 5000 | 0.5663 | 0.3658 |
| single_mutation | 1 | 5000 | 0.4943 | 0.2645 |
| single_mirna | 1 | 1881 | 0.8106 | 0.6874 |
| single_rppa | 1 | 487 | 0.767 | 0.6251 |
| all_six_concat | 6 | 22368 | 0.8428 | 0.7459 |
| leave_out_expression | 5 | 17368 | 0.8011 | 0.6636 |
| leave_out_methylation | 5 | 17368 | 0.8352 | 0.7136 |
| leave_out_cnv | 5 | 17368 | 0.8371 | 0.7366 |
| leave_out_mutation | 5 | 17368 | 0.8636 | 0.811 |
| leave_out_mirna | 5 | 20487 | 0.839 | 0.7227 |
| leave_out_rppa | 5 | 21881 | 0.8428 | 0.7432 |

## Leave-one-layer-out against the transcriptome-alone arm, site-grouped

Yardstick: twice the across-draw spread of the transcriptome-alone arm = **0.02**. An arm recovers when its accuracy is at or above 0.8958 − 0.02.

| layer removed | accuracy | gap to transcriptome alone | recovers |
|---|---:|---:|---|
| expression | 0.8011 | 0.0947 | no |
| methylation | 0.8352 | 0.0606 | no |
| cnv | 0.8371 | 0.0587 | no |
| mutation | 0.8636 | 0.0322 | no |
| mirna | 0.839 | 0.0568 | no |
| rppa | 0.8428 | 0.053 | no |

Layers whose removal recovers accuracy: **none**, reported with no ranking among them.

## C55-1, the dimensionality control: **PASS_dimensional**

the transcriptome's in-fold top-500 concatenated with 2,500 columns drawn from the other five layers (500 per layer) whose patient order is permuted once per draw before fold assignment, destroying association with the label while preserving dimensionality and each column's marginal distribution exactly

Permuted arm, site-grouped: **0.8295**. The concatenation is **0.8428** and the transcriptome alone is **0.8958**, with a yardstick of 0.02.

the permuted arm reproduces the concatenation's accuracy and not the transcriptome's, so the deficit is dimensional: adding 2,500 columns of any kind costs this much accuracy at this feature budget, whatever those columns contain

## What this stage does not establish

- that any arm is preferable to any other; this stage measures accuracy under one fixed estimator at one fixed feature budget per layer and nothing else
- that a layer carries no information because its removal changes nothing
- that the same pattern would hold on another cohort, estimator or feature budget
- anything about the quantity this programme bars; it is absent here under every wording
- that the RPPA panel is anything other than a 487-antibody reverse-phase array
- that pre-registration record 29 authorised this stage - no such record exists in this repository (addendum section A)

## The language constraint

A token scan over this file and the JSON beside it ran before either was written and found none of the barred wordings. A token scan cannot read a heading's grammar, so the interrogative-clause constraint and the rule that a comparison of two arms must carry both values, the endpoint and the resampling unit in one sentence remain the writer's obligation and are not mechanically enforced.

## Where the spec was unrunnable as written

- **both protocols, 20 draws per cell, from the two splits files** — each splits file is a single partition; stage 32 builds its 20-draw protocol A at runtime Substitute: protocol A is stage 32's twenty random ungrouped partitions reproduced bit-for-bit; protocol B and the secondary partition are reported as the single partitions they are (addendum sections B3 and B4).
- **'twice the spread of the transcriptome-alone arm'** — protocol B is one partition and carries no spread Substitute: twice the across-draw standard deviation of the single_expression arm over protocol A's 20 partitions, which is the convention pre-registration record 28's ruling 1 applied to these same values (addendum section B4).
