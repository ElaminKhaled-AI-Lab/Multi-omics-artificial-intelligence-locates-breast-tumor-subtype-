# Gate X-double-prime — the well-posed circularity test: **PASS**

Run 2026-11-21. Criteria fixed by pre-registration record 8 §3, **before this stage read a
matrix**; thresholds in the `GATES` constant of `code/09_gate_x_double_prime.py`.
The pre-registration record recorded itself **split** on the outcome in advance — M5 expected
X″-1 to pass, M4 expected it to fail, M3 expected X″-3 to fail regardless.

> **Era gap, declared:** DEMETER2 RNAi (2020) against DepMap CRISPR 24Q4 (2024).

## Why this gate exists at all

Gate X-prime asked whether precision-type features explain the contrast
`CRISPR − RNAi`. That contrast is an **exact linear function of the two effect
magnitudes**, so magnitude explains it at R² = 1.000 by construction and no
feature set can separate precision from magnitude on that target. Pre-registration record
8 therefore withdrew X′-1's *interpretation* while keeping its verdict, and
restated the question so it could be answered:

> Given a gene's CRISPR effect, is its RNAi score predicted by the **precision of
> the RNAi measurement**?

## Verdict: **PASS** — the first thing in this programme to survive a confounder test

| # | Criterion | FAIL at | Observed | Verdict |
|---|---|---|---|---|
| X″-1 | RNAi-side precision predicts the conditioned residual, out-of-sample, chromosome-grouped | R² ≥ 0.20 | **R² = 0.083** (GB; ridge 0.061) | **PASS** |
| X″-2 | the signed hierarchical-shrinkage prediction | partial ρ ≤ −0.30 | **ρ = −0.018** | **PASS** |
| X″-3 | the equivalent class must contain real dependencies | < 50 % | **80.4 %** (316 of 393) | **PASS** |
| X″-4 | strict entry rule | procedural | applied; 2,460 genes | APPLIED |

Per-feature out-of-sample R²: `n_lines_used` 0.081, `shrna_multitarget_mean`
−0.038, `d2_posterior_sd_mean` −0.036, `n_shrna` −0.021, `d2_screen_signal_mean`
0.031. Negative out-of-sample R² means worse than the fold mean — these features
carry nothing. The bar was set **tighter** than X′-1's (0.20 against 0.25) and
was not approached.

**X″-2 is a mechanism rejected, not merely a null.** DEMETER2's scores are
posterior means from a hierarchical model and the deposit ships their posterior
standard deviations, so shrinkage makes a signed prediction: uncertain RNAi scores
are pulled toward zero, which should drive the residual negative. The pre-registration record
pre-specified the sign and the size. Observed ρ = −0.018. **Shrinkage is not the
mechanism behind the discordance.**

**X″-3 is the F3 repair, verified.** At Gate X-prime, 6.3 % of the
"dosage-sensitive" class were real dependencies in both screens. Under the strict
entry rule and calibration it is **80.4 %**. The equivalence class now contains
what it claims to contain.

## What the fixes were

| Failure | Fix | Effect |
|---|---|---|
| F3: 91.8 % of the equivalent class was null-equivalence; entry admitted genes on 3.7 % of lines | dependency required in ≥ 30 % of usable lines, and the contrast computed **only over lines where a screen calls the dependency** | 3,869 genes → 2,460; equivalent-class real-dependency share 6.3 % → 80.4 % |
| F4: median contrast and equivalence margin were the same size | per-line affine calibration to the **external** Hart reference sets — median(non-essentials) → 0, median(core essentials) → −1, two anchors, no free parameters, same anchors for both screens | all 546 lines calibrable; see below |
| F1/F2: the circularity test was ill-posed | target conditioned on the CRISPR effect; RNAi-side precision features only | R² 0.504 (uninterpretable) → 0.083 (interpretable, PASS) |
| F5: truth set had zero label variance | the **measured half-maximal residual**, continuous, interpolated within each gene's own sgRNA series | 8 genes in one class → 18 genes with a continuous value |
| F6: pseudobulk analysis outstanding | run uniformly over all 25 genes | see below |

## And now the finding that matters most

`CALIBRATION_EFFECT.json`, on the **same 2,460 genes over the same lines**, with
nothing else differing:

| | Median contrast | Share negative |
|---|---:|---:|
| raw | **−0.339** | 62.1 % |
| Hart-calibrated | **+0.465** | 31.0 % |

**764 genes — 31 % of the set — flip from negative to positive. None flips the
other way.** Spearman between raw and calibrated contrast is 0.847, so the rank
order is largely preserved.

The cause is measured, not guessed: between the two external anchors, DEMETER2's
dynamic range is **2.68× smaller** than CRISPR's (0.515 against 1.380). Taking a
difference between two screens of unequal dynamic range, without first putting
both on a common external ruler, produces a systematic negative offset that reads
as "CRISPR stronger, therefore a suppression threshold is required."

So, stated plainly: **the rank order of the two-point contrast is robust and its
sign is not — and the sign is exactly what the threshold-requiring /
dosage-sensitive reading depends on.** A third of the genes change class under a
defensible, parameter-free rescaling against gene sets that predate both
pipelines.

This is a general result about the design, not a quirk of these two deposits.

## The continuous truth comparison: no signal, and honest about it

14 genes have both a measured half-maximal residual and a calibrated contrast.

- Spearman **−0.077**, p = 0.79, 95 % CI **[−0.584, 0.473]**.

The interval spans almost the entire range. There is **no evidence that the
calibrated contrast tracks the measured half-maximal residual, and no evidence
that it does not.** Pre-registration record 8 pre-declared this as descriptive only, with
no threshold and no claim resting on it, precisely so that a null at n = 14 could
not be read as a refutation or a near-miss. It is neither.

The quantity is **not called S\***. Gate X has not run and the standing constraint
forbids the term.

## The pseudobulk sensitivity analysis — the refusal was right twice over

`results/08_pseudobulk_and_hmr/`. Pooled estimator, criteria identical to Gate D3,
applied to all 25 genes.

**Still 8 usable genes of 25 — and a different 8.** Median estimator gave EIF2S1,
ALDOA, GATA1, RPS15, RPS14, SEC61A1, HSPA5, HSPA9. Pseudobulk gives ALDOA, DBR1,
EIF2S1, GATA1, HSPA5, MTOR, RPS14, RPS15. **Six agree; two drop out and two
enter.**

So the estimator the pre-registration record refused to adopt would not have rescued the gate: it
returns the same count against the same bar of 10, and the *identity* of the
usable set is unstable. CAD rises from a span of 0.000 to 0.278 and COX11 to
0.154 — the artifact is genuinely repaired — but neither reaches 0.40, so neither
becomes usable. **Gate D3 is FAIL on the median estimator and stays FAIL.**

Half-maximal residuals agree across the two estimators at Spearman 0.833, median
absolute difference 0.076, which is the robustness check the continuous quantity
needed.

## What this licenses, and what it does not

**Licensed.** The calibrated, strictly entered inventory may be reported as a
residual disagreement between two screens that **survives** RNAi-side precision,
hierarchical shrinkage and null-equivalence as explanations. That is a real
result and it is the first positive one here.

**Not licensed.**

1. **S\* may not be named on it.** Gate X — copy-number effect, proximity and
   arm-level bias, multi-target reagents, paralog dosage balance as a
   **covariate** (pre-registration record 7 ruling 3) — has not run.
2. **No sign-dependent claim about any gene** without stating the calibration.
   764 genes change sign; a "threshold-requiring" label is a statement about a
   scaling choice until Gate X and an external ruler are both in place.
3. **No validity claim from the truth comparison.** 14 pan-essential genes in one
   leukaemia line, CI [−0.584, 0.473].
4. **G8 still carries the primary estimand.** Nothing here measures a suppression
   requirement in a basal-like breast tumour, or in any breast line.
