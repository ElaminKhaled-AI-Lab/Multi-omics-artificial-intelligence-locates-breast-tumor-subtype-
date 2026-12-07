# Gate X-prime — is the DEMETER2 × CRISPR contrast biology, or precision?

Run 2026-11-21. Criteria fixed by pre-registration record 7, sections 4 and 4b,
**before this stage read a single matrix**. Code: `code/07_gate_x_prime.py`,
thresholds in the `GATES` constant at the top of the file.

> **Era gap, declared:** DEMETER2 RNAi (2020 deposit) against DepMap CRISPR 24Q4
> (2024). Cross-pipeline and cross-era throughout.

## Verdict: **FAIL**

| # | Criterion | FAIL condition | Observed | Verdict |
|---|---|---|---|---|
| X'-1 | precision-only predictor of the contrast, out-of-sample, chromosome-grouped | R² ≥ 0.25 or 3-state balanced accuracy ≥ 0.70 | **R² = 0.504** (gradient boosting; ridge 0.454), balanced accuracy 0.564 | **FAIL** |
| X'-2 | information-insufficient share | > 0.60 | 0.159 | PASS |
| X'-3 | truth set independent of both screens | any shared input | none; asserted in code | PASS |
| X'-4 | scale invariance of contrast rank order | Spearman ρ < 0.80 | ρ = 0.822 | PASS |

**X'-1 failed, which fails the gate.** The prior expectation recorded by M4 and M5
in advance was that it would. 3,869 genes entered across 546 shared lines, 45 of
them breast.

## The baselines, reported whatever the verdict

Mandatory under `ARCHITECTURE.md` M3, and they are the most interesting number
here:

| Predictor | Genes covered | Out-of-sample R² | 3-state balanced accuracy |
|---|---:|---:|---:|
| **precision features only** | 3,744 | **0.504** | 0.564 |
| LOEUF (gnomAD v2.1.1) | 3,744 | 0.008 | 0.346 |
| pHaplo / pTriplo (Collins 2022) | 3,622 | 0.007 | 0.342 |

Three classes put chance at 0.333, so both published dosage-sensitivity
predictors are at chance on this contrast while precision-type features explain
half its variance. **The contrast is not measuring what LOEUF and pHaplo/pTriplo
measure.** That cuts both ways and both must be written: the published baselines
do not make this contribution redundant, and the contrast does not appear to be
tracking dosage sensitivity either.

pHaplo/pTriplo cover autosomes only. The 247 gate genes without a score are
**uncovered**, not unconstrained.

## Diagnostics run after the verdict

`results/07_gate_x_prime/DIAGNOSTICS.json`. The verdict is not reopened by any of
it. Three findings, in order of how much they matter.

### 1. The "dosage-sensitive" class is overwhelmingly null-equivalence

Of the **1,456** genes assigned dosage-sensitive:

| | Genes | Share |
|---|---:|---:|
| mean dependency ≤ −0.5 in **both** screens | 92 | 6.3 % |
| in CRISPR only | 23 | 1.6 % |
| in RNAi only | 5 | 0.3 % |
| **near-null in both** | **1,336** | **91.8 %** |

Class medians make the mechanism plain: dosage-sensitive sits at CRISPR −0.186 /
RNAi −0.160, threshold-requiring at CRISPR −0.833 / RNAi −0.143.

So the dosage-sensitive class is nine parts in ten **genes that are not a
dependency in either screen**. Their contrast is near zero because both numbers
are near zero, and a near-zero difference falls inside the equivalence margin and
is declared equivalent.

The entry rule let them in: a dependency ≤ −0.5 in either modality in ≥ 20 of 546
lines is **3.7 % of lines**, so a gene selectively essential in a handful of lines
enters and its *mean* over all 546 is then near zero. And X'-2 could not catch it,
because X'-2 measures interval **width**. These intervals are narrow. They are
narrow around zero. **Precision is not evidence.**

### 2. One feature carries the whole failure — and it is contaminated

Single-feature out-of-sample R², chromosome-grouped:

| Feature | R² |
|---|---:|
| **across-line SD of CRISPR gene effect** | **0.476** |
| DEMETER2 per-gene score SD | 0.004 |
| line counts (3 features) | ≤ 0.007 |

The entire failure is one feature. **And that feature is 0.79-correlated
(Spearman −0.786) with CRISPR effect magnitude** — the class of feature the
pre-registration record explicitly excluded from the predictor, on the grounds that including one
would confound the test.

Across-line SD was admitted as a precision quantity. It is a **dispersion**
statistic, and in DepMap dispersion and effect size travel together. So:

- **What may be claimed:** the contrast is largely a function of CRISPR
  across-line dispersion.
- **What may not be claimed:** that Lu et al.'s precision-circularity finding is
  reproduced in cancer dependency data. It is not shown here, because effect
  magnitude leaked in through the feature definition.
- **What would settle it:** a strict standard-error feature set with effect
  magnitude residualised out — declared before it runs, as a **new** gate, never
  as a re-run of this one.

The FAIL stands. A gate whose consequences are conservative does no harm by
failing for a partly wrong reason; it would do harm by passing for one.

### 3. The three states sit astride a platform offset

Mean CRISPR gene effect −0.563, mean DEMETER2 score −0.249, **median contrast
−0.244** against a pre-declared equivalence margin of **0.25**. The offset and
the margin are the same size.

Subtracting the median offset drops threshold-requiring from **1,796 to 994** — a
44.7 % reduction. Nearly half that class is a global calibration difference
between two platforms.

X'-4 passed at ρ = 0.822 and is blind to this: it tested rank preservation, and a
location shift preserves ranks. That is a **limitation of the pre-registered
criterion**, recorded as such. The criterion is not rewritten after the fact.

## The truth set gave no information

Seven of the eight Perturb-seq genes are in the gate set (GATA1 is not). **All
seven are classified threshold-requiring**, with contrasts from −0.69 (ALDOA) to
−1.43 (HSPA9).

Directionally that is consistent with their Perturb-seq dose–responses, which do
require substantial suppression. But with 7 of 7 in a single class the truth
labels have **zero variance**, so no discrimination can be measured and no
accuracy may be computed. M9's dissent in pre-registration record 7 — that 8
pan-essential genes in one leukaemia line is a weak independence check — is
confirmed by the attempt. Gate D3 had already FAILED at 8 of 10 required genes
(`results/04_gate_d/D3_OVERRIDE.json`).

## Consequences, binding

1. **No state may be assigned to any gene from this contrast.** The three-state
   output is withdrawn. 91.8 % of one class is null-equivalence and 44.7 % of
   another is a platform offset.
2. **The inventory is descriptive only.** It may be reported as a residual
   disagreement between two screens, cross-era, with the offset stated. It is not
   a suppression requirement, not dosage sensitivity, and **S\* may not be named
   on it** — the standing constraint that S\* is forbidden before Gate X is
   unchanged and now has a measured reason.
3. **Paper 1's claim must be rewritten.** What this stage produced is a negative
   methodological result about the screen-contrast proxy, which is a real finding
   and the honest one. The proxy is constructible (Gate D2 PASS) and
   uninterpretable as a dosage label (Gate X-prime FAIL).
4. **G8 is now the only route to S\***, with nothing left standing in front of
   it. Every proxy route opened since this morning has closed on measurement:
   the two-point contrast on circularity, guide efficacy on dimensionality,
   Perturb-seq on coverage, and now this contrast on what its classes contain.
