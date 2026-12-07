# Stage 64 - the paired re-adjudication

Every arm contrast of stage 56 re-judged on the spread of the **paired difference** across
the same 20 partitions, instead of twice one arm's marginal spread. No new measurement.
The noise floor is **epsilon = 0.0162** and it applies to every row below regardless of
any interval.

## Arm contrasts

| budget | contrast | mean diff | sd(diff) | r | bootstrap 95% CI | > eps | old bar | new bar | verdict changes |
|---|---|---|---|---|---|---|---|---|---|
| 500 | P - T | -0.0053 | 0.0081 | +0.600 | [-0.0087, -0.0019] | NO | 0.0201 | 0.0162 | no |
| 500 | P - E | +0.0567 | 0.0120 | -0.018 | [+0.0514, +0.0617] | yes | 0.0193 | 0.0240 | no |
| 500 | E - T | -0.0620 | 0.0122 | +0.231 | [-0.0671, -0.0566] | yes | 0.0201 | 0.0245 | no |
| 1000 | P - T | -0.0069 | 0.0071 | +0.385 | [-0.0099, -0.0038] | NO | 0.0121 | 0.0142 | no |
| 1000 | P - E | +0.0451 | 0.0096 | +0.070 | [+0.0410, +0.0492] | yes | 0.0147 | 0.0192 | no |
| 1000 | E - T | -0.0520 | 0.0082 | +0.262 | [-0.0555, -0.0485] | yes | 0.0121 | 0.0164 | no |
| 2000 | P - T | -0.0088 | 0.0096 | +0.388 | [-0.0127, -0.0046] | NO | 0.0147 | 0.0191 | no |
| 2000 | P - E | +0.0401 | 0.0101 | +0.335 | [+0.0359, +0.0445] | yes | 0.0155 | 0.0202 | no |
| 2000 | E - T | -0.0489 | 0.0104 | +0.059 | [-0.0534, -0.0446] | yes | 0.0147 | 0.0207 | no |
| 3000 | P - T | -0.0028 | 0.0080 | +0.511 | [-0.0062, +0.0007] | NO | 0.0153 | 0.0160 | no |
| 3000 | P - E | +0.0333 | 0.0098 | +0.481 | [+0.0292, +0.0376] | yes | 0.0211 | 0.0197 | no |
| 3000 | E - T | -0.0362 | 0.0095 | +0.489 | [-0.0403, -0.0322] | yes | 0.0153 | 0.0191 | no |

## Within-arm budget contrasts

| arm | contrast | mean diff | sd(diff) | r | bootstrap 95% CI | > eps |
|---|---|---|---|---|---|---|
| T | b3000_minus_b500 | -0.0248 | 0.0075 | +0.675 | [-0.0281, -0.0217] | yes |
| T | b2000_minus_b500 | -0.0171 | 0.0081 | +0.602 | [-0.0204, -0.0135] | yes |
| T | b1000_minus_b500 | -0.0057 | 0.0099 | +0.327 | [-0.0099, -0.0015] | NO |
| P | b3000_minus_b500 | -0.0223 | 0.0082 | +0.440 | [-0.0257, -0.0187] | yes |
| P | b2000_minus_b500 | -0.0205 | 0.0101 | +0.287 | [-0.0245, -0.0159] | yes |
| P | b1000_minus_b500 | -0.0073 | 0.0063 | +0.568 | [-0.0101, -0.0046] | NO |
| E | b3000_minus_b500 | +0.0011 | 0.0101 | +0.501 | [-0.0032, +0.0055] | NO |
| E | b2000_minus_b500 | -0.0039 | 0.0110 | +0.209 | [-0.0089, +0.0008] | NO |
| E | b1000_minus_b500 | +0.0044 | 0.0080 | +0.587 | [+0.0009, +0.0077] | NO |

## Verdict changes

None. Every contrast lands on the same side of both yardsticks, so the wrong yardstick did not change a verdict - which is worth recording precisely because it could have.

## What this does not establish

- that any arm is preferable to any other; the oracle bound (+0.0022 against epsilon = 0.0162) forbids an accuracy claim for an allocation rule and a tighter interval does not license one
- that the 20 draws are independent; they are 20 partitions of ONE cohort, so the spread is a resampling spread and not a sampling spread over cohorts
- anything about another cohort, estimator, endpoint or selection statistic
- anything about cells; no reagent exists and nothing was assayed
