# Gate C, amended run — E1 on the verified label: **FAIL confirmed**

Run 2026-11-22, after **G5 closed** (pre-registration record 16). Criteria are
**unchanged** from pre-registration record 14 section 4 — only the input is corrected,
which is an input fix, not a re-specification. E2 does not use PAM50 and is not
re-run; its **NO VERDICT** from stage 18 stands.

**Label source of record:** the verified PanCanAtlas table
`TCGASubtype.20170308`, md5 `b1d07433e6009878ef2d3a14526535cb`, BRCA primary
tumours (sample-type code 01). Identity test: **0 mismatches of 981**. The
deprecated `brca_pam50_full.tsv` is no longer used — it silently dropped 116 of
the 1,097 primary tumours (refusal 26).

**Cohort gain:** all **528** harmonised patients are now labelled (was 509, with
19 `NO_CALL`), with **zero label conflicts**. Basal-like **86 → 88**.

## Baselines, site-grouped 5-fold, whole sites held out

| Baseline | AUROC, verified label | stage 18, deprecated label |
|---|---:|---:|
| **B2 expression alone** | **0.9971** | 0.9972 |
| B3 concatenation, elastic net | 0.9967 | 0.9963 |
| B2 methylation alone | 0.9942 | 0.9940 |
| B4 concatenation, gradient boosting | 0.9887 | 0.9841 |
| B2 RPPA alone | 0.9882 | 0.9874 |
| B2 miRNA alone | 0.9874 | 0.9870 |
| B2 CNV alone | 0.8780 | 0.8704 |
| B2 mutation alone | 0.8501 | 0.8391 |
| **B0 degenerate: concat + impute + 2-means** | **0.7943** | 0.8476 |
| B1 metadata only (purity, ploidy) | 0.5482 | 0.5330 |

| | Observed | Rule | Verdict |
|---|---|---|---|
| **CC-1** | best simple baseline **0.9971** | PASS only if < 0.80 | **FAIL** |
| **CC-2** power declaration | permuted mean 0.4859, **max 0.5558** | leak if > 0.60 | **PASS** — verdict admissible |
| **CC-3** leakage diagnostic | random split 0.9954 vs site-grouped 0.9967, gap **−0.0013** | reported | site structure immaterial |
| **CC-4** arithmetic | **88 positives** against 3,000 offered features | reported | — |

## Verdict

**Gate C E1 FAILS on a provenance-verified label.** The simple approach does not
fail on subtype calling, so **no novel architecture is licensed for it and none
may be claimed** — and because G5 is closed, **these numbers are publishable**,
which the stage 18 numbers were not.

## One claim withdrawn

After stage 18 the programme said that *even the degenerate baseline clears the
bar, at 0.8476, without ever seeing a label.* **On the corrected label it does
not: 0.7943, below the 0.80 bar.** Gate C still fails, because the bar is set by
the *best* simple baseline and expression alone reaches 0.9971 — but the
degenerate baseline is no longer part of the argument and must not be quoted as
clearing it. The 0.8476 figure is correct for stage 18's 509-patient label set
and stands in that record.

What survives as the striking fact is narrower and still worth stating: **every
one of the six modalities, taken alone, exceeds 0.85**, and four of them exceed
0.98.

## Unchanged

S\* forbidden in every scope. Gate X's paralogue failure and Gate X-P's
entry-rule failure untouched. E2 still has **no evaluable survival endpoint**
until **Gate C-S** runs, so the programme may not claim simple methods fail on
survival.
