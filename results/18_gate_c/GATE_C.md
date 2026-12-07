# Gate C — the model-class gate: does the simple approach actually fail?

> **SUPERSEDED FOR ENDPOINT E1, 2026-11-22, by `results/20_gate_c_amended/`.**
> This run scored E1 against a label derived from `brca_pam50_full.tsv`, which silently
> dropped 116 of the 1,097 BRCA primary tumours and labels 509 of this cohort's 528.
> Stage 20 re-ran E1 with the criteria unchanged on the verified PanCanAtlas table and
> **its numbers are the citable ones.** The verdict did not move: Gate C E1 FAILS in both.
> One statement made after this run is **withdrawn** — the degenerate label-free baseline
> does *not* clear the 0.80 threshold on the corrected label (0.8476 here, **0.7943**
> there). Expression alone is 0.9971 there, not 0.9972. Nothing in this file has been
> edited; the table below is correct for the label set it was computed on and is not
> citable. See `AMENDMENT_3_E1_SUPERSEDED_BY_STAGE_20` in `GATE_C_VERDICT.json`.


Run 2026-11-22. Criteria fixed by **pre-registration record 14 section 4**, before
anything was fitted. **A PASS licenses complexity. A FAIL means the simple
approach did not fail, and no novel architecture may be built or claimed.**

**Cohort.** 528 patients with all six modalities. Six layers, each
variance-prefiltered to 5,000 features **before any fold is formed** so the
prefilter cannot see a label: expression (from 60,660), methylation (from
485,577), CNV (from 60,623), mutation (from 15,145), miRNA (1,881), RPPA (487
antibodies — **a panel, never "the proteome"**). Metadata is purity and ploidy
only; tissue source site is excluded because it is the grouping variable.

**Validation.** Five folds **grouped by tissue source site, whole sites held
out**. All scaling, imputation and univariate selection (top 500 per modality)
inside the training fold.

---

## Endpoint E1 — basal-like against the rest (86 positives of 509) — **FAIL**

| Baseline | site-grouped AUROC |
|---|---:|
| B0 degenerate: concatenate, mean-impute, 2-means | **0.8476** |
| B1 metadata only (purity, ploidy) | 0.5330 |
| **B2 expression alone** | **0.9972** |
| B2 methylation alone | 0.9940 |
| B2 RPPA alone | 0.9874 |
| B2 miRNA alone | 0.9870 |
| B2 CNV alone | 0.8704 |
| B2 mutation alone | 0.8391 |
| B3 concatenation, elastic net | 0.9963 |
| B4 concatenation, gradient boosting | 0.9841 |

| | Observed | Rule | Verdict |
|---|---|---|---|
| **CC-1** | best simple baseline **0.9972** | PASS only if < 0.80 | **FAIL** |
| **CC-2** power declaration | permuted **max 0.5655** | leak if > 0.60 | **PASS** — verdict admissible |
| **CC-3** leakage diagnostic | random split 0.9950 vs site-grouped 0.9963, gap **−0.0013** | reported | site structure immaterial here |
| **CC-4** arithmetic | 86 positives against 3,000 offered features | reported | — |

**The simple approach does not fail on subtype calling.** No novel architecture
is licensed for it and none may be claimed. The programme had asserted this since
Gate 0; it is now measured. Two things are worth keeping: the **degenerate**
baseline clears the bar at **0.8476** without ever seeing a label, and every
single modality on its own exceeds 0.83.

> **G5 is open, so no number in this table may be published** — including the
> 0.9972. They are statements about a label whose provenance is circumstantial.

## Endpoint E2 — five-year overall survival (46 events of 165 evaluable) — **NO VERDICT**

| Baseline | site-grouped AUROC |
|---|---:|
| B2 methylation alone | **0.6244** |
| B3 concatenation, elastic net | 0.5714 |
| B0 degenerate | 0.5332 |
| B2 RPPA alone | 0.5066 |
| B4 concatenation, gradient boosting | 0.4903 |
| B2 miRNA alone | 0.4757 |
| B2 CNV alone | 0.4734 |
| B2 mutation alone | 0.4567 |
| B2 expression alone | 0.3957 |
| B1 metadata only | 0.2870 |

CC-2's permuted maximum reached **0.7066** against a 0.60 bar, so **no verdict
was issued**. The gate recorded that as "the pipeline leaks". **Stage 18b went
looking for the leak and found there is none** — pre-registration record 15 ruling 2
corrects the reason additively, with the verdict unchanged.

On **pure random-normal features**, where any departure from 0.50 is an artefact
of the evaluation design alone:

| estimator | mean | sd | p95 | max |
|---|---:|---:|---:|---:|
| pooled out-of-fold AUROC | **0.4977** | 0.0623 | 0.6151 | 0.6445 |
| mean within-fold AUROC | **0.5007** | 0.0787 | 0.6291 | 0.6992 |

Both are unbiased; the pooling hypothesis is refuted. The problem is resolution:

| fold | n | events | event rate |
|---|---:|---:|---:|
| 0 | 44 | 17 | 0.3864 |
| 1 | **10** | 4 | 0.4000 |
| 2 | 55 | 5 | **0.0909** |
| 3 | 20 | 11 | **0.5500** |
| 4 | 36 | 9 | 0.2500 |

A 6.05-fold spread in event rate, one fold of ten patients, and **fold
membership alone predicts the label at AUROC 0.7155**. The five-year
binarisation discarded **363 of 528** patients — everyone censored before 1825
days with no event. A null sd of 0.062–0.079 puts the 0.60 bar **inside the
null's own p95**, so the maximum of ten draws was always likely to cross it.

**CC-2 is recorded as the fifth ill-specified criterion in this programme** — an
absolute threshold on the maximum of ten permutation draws, carried unchanged
from a 509-patient endpoint to a 165-patient one. **Refusal 23 is amended:** a
criterion's threshold must be shown to lie outside the null distribution's
range, computed at the sample size the criterion will be applied to.

**Successor named, not run: Gate C-S** — survival as a proper time-to-event
analysis on **all 528** patients with censoring (Cox, site-stratified CV,
Harrell's C with a null at this sample size), criteria fixed by a pre-registration record
first. Until then the programme has **no evaluable survival endpoint** and may
not claim that simple methods fail on survival, only that it could not test it.

## What Gate C settles

Complexity is not licensed for subtype calling, measured. If there is an
integration contribution in this programme it must be on an endpoint where
simple methods demonstrably fail — and the programme does not yet have one that
is evaluable. Nothing here revives S\*, and nothing here touches Gate X-P's
failure.
