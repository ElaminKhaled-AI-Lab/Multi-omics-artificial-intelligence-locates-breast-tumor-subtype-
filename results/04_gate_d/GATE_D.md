# Gate D - is S* estimable at all?

Run 2026-11-21T21:50:32. Criteria fixed by pre-registration record 5 **before** this run.

| Part | Question | Verdict |
|---|---|---|
| D1 | is a partial-loss (RNAi) arm present? | **FAIL** |
| D2 | can guide-level efficacy serve as an independent graded axis? | **FAIL** |
| D3 | how many genes carry a measured dose-response? | **FAIL** |

## Overall: **FAIL**

S* is NOT estimable from anything this project currently holds. Paper 1 as specified cannot run. Two acquisitions could change this: (a) the legacy DEMETER2 RNAi dataset, which enables the proxy inventory but as a cross-era comparison; (b) the GSE132080 Perturb-seq expression matrix, which yields an independent knockdown axis for 25 pan-essential genes in K562. Neither labels a druggable gene. The wet-lab titration (G8) remains the only route that does.

### D1

The screen-contrast proxy cannot be built from this release. The RNAi arm was retired from the quarterly releases and survives only as a separate legacy deposit (DEMETER2, circa 2018), which is a distinct acquisition and a cross-era comparison.

### D2

Two independent disqualifications. (1) Dimensional: the table is 2 columns - ['sgRNA', 'Efficacy'] - a single global efficacy per guide with no cell-line axis, so it cannot express knockdown per gene per line, which is what a dose-response requires. (2) Circularity: efficacy is inferred jointly with gene effect from the same readcounts that produce the phenotype, which refusal 13c forbids as a label. The first ground is sufficient alone and assumes nothing about the inference method.

### D3

25 genes are present, below the pre-specified minimum of 200, and the knockdown axis in this file failed its independence guard, so the usable count is 0. A real axis requires the 336 MB Perturb-seq expression matrix, which would still cover only these 25 pan-essential genes.

## What was expected

Pre-registration record 5 recorded, before the run, that all three parts were expected to fail. They did. The value of running it is that the verdict is now on disk with its criteria, so the next person does not rediscover it.
