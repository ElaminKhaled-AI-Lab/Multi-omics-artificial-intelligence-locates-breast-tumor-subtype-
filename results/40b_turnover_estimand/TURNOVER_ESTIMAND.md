# Stage 40b - the pre-registered turnover estimand

Pre-registered at `results/37_prereg_turnover/PREREG_TURNOVER.json` on 2026-11-25, **before**
the half-life table was acquired. That artifact is immutable and was not edited. The four
clarifications pre-registration record 32 required landed first, in `DECISION_LOG.md` dated 2026-11-30.

## Verdict

**F2_INDEPENDENCE_CONFOUND_CLAIM_WITHDRAWN**

| quantity | value |
|---|---|
| combined Spearman rho (half-life rank vs admission z) | **-0.1163** |
| bootstrap 95% interval (2000 draws) | [-0.1375, -0.0935] |
| partial rho, adjusting panel log2(TPM+1) and CRISPR gene effect | **-0.0095** |
| partial bootstrap 95% interval | [-0.0326, +0.0140] |
| permuted-half-life null, \|rho\| p97.5 (2000 draws) | 0.0271 |
| pre-registered margin | 0.15 |
| contributing strata | 21-max, 5-5, 6-9 |
| combined n | 7553 |

**The criterion had power.** The permuted-half-life null's |rho| p97.5 is **0.0271**, far below
the margin of 0.15, so F1 did not fire and a positive answer was reachable.

**F2 fired.** The combined |rho| is 0.1163 with its whole bootstrap interval below the margin,
so half-life rank and RNAi-detectability rank are **independent at the pre-registered margin**.
The confound claim is **withdrawn** and the intersection shortlist stands on its own.

**And the margin is why this is readable at all.** The interval [-0.1375, -0.0935] **excludes zero**:
at this n a bare difference-from-zero test would have fired on a correlation of about 0.03 and
returned a 'finding' of no scientific content. That is precisely what the pre-registration said
a margin was for, written before any correlation existed.

**F4's channel is visible and points the same way.** The partial rho is -0.0095 - adjusting for
panel abundance and CRISPR gene effect removes essentially the whole of the small raw
correlation, so what little covariation exists is the known 'abundant essential genes are easier
to see' channel rather than transcript turnover. F2 and F4 agree, and both are printed.

**Sign convention, stated so the direction cannot be misread.** The admission z is negative for
detectable genes (the cut is z <= -2.0), and the half-life axis is a median-of-z in which higher
is longer-lived. A negative rho therefore means longer-lived transcripts carry slightly *more*
negative admission z. The partial says that association is abundance, not turnover, so no
mechanistic reading is offered here.

## Per stratum

| stratum | n | largest-state share | rho | partial rho | n with both covariates | contributes |
|---|---|---|---|---|---|---|
| 1-4 | 346 | 0.8931 | -0.2075 | -0.1308 | 320 | no - UNDERPOWERED (n < 500) |
| 10-20 | 2446 | 0.9092 | -0.1092 | -0.0086 | 2318 | no - DEGENERATE (share >= 0.90) |
| 21-max | 3932 | 0.8693 | -0.1139 | -0.0081 | 3799 | yes |
| 5-5 | 2343 | 0.8835 | -0.1221 | -0.0028 | 2226 | yes |
| 6-9 | 1278 | 0.8873 | -0.1129 | -0.0259 | 1218 | yes |

Both exclusions were declared in advance in the decision-log entry, and both could have
come out the other way.

## F3, on all three candidate denominators

| denominator | n | largest-state share | fires |
|---|---|---|---|
| a_every_gene_in_the_instrument | 17309 | 0.8375 | no |
| b_resolvable_whole_instrument | 15842 | 0.9151 | **YES** |
| c_entry_set_DECLARED | 10345 | 0.8850 | no |

**Disclosure.** On denominator (b), genes with a resolvable class across the whole instrument,
F3 **would have fired at 0.9151 and ended the stage.** The declared scope is (c), the entry set,
chosen on F3's own stated power rationale, and the choice was made with these shares already
readable. That is recorded here because pre-registration record 32 required it to be.

## The covariate-panel mismatch, measured

| quantity | value |
|---|---|
| rnai panel breast columns | 82 |
| depmap 24Q4 breast models | 96 |
| name matched overlap | 77 |
| expression rows actually read | 70 |
| crispr rows actually read | 53 |
| overlap fraction of rnai panel | 0.939 |

**Direction of the bias, declared before the number was seen:** a partial computed on a covariate measured over a SUBSET of the RNAi panel adjusts INCOMPLETELY, so residual confounding remains and the partial rho is biased TOWARD the unadjusted value - that is, toward KEEPING a finding. F4 is therefore harder to fire than it should be.

## The single declared downstream use was NOT run

the reachability ceiling needs an HOURS-SCALE half-life. The column this stage reads, consensus_median_z, is a dimensionless median-of-z and carries no unit. Pre-registration record 32 recorded that the source publication's transform statement gives neither the log base nor a per-sample hours-versus-minutes flag, so the hour-valued arm does not run. That is the pre-registration's own third branch, not a failure of this stage.

## What this stage does not establish

- a suppression requirement, a threshold on residual level, or that quantity under any other name; there is no depth axis in this estimand
- that mRNA half-life governs achievable knockdown; that is a published mechanism and this is a confounder audit of it at pooled-screen scale
- that the admission instrument ranks any therapeutic target; it ranks none
- anything about a designed duplex, and nothing about cells; no reagent exists and nothing was assayed
- that the shortlist is free of any other confound; one was audited

*The criteria in records 26 and 32 were fixed in writing before these stages ran.
No external scientist was consulted.*
