# Architecture of the analysis pipeline

This repository holds a staged analysis of where five-class intrinsic subtype information sits across six
matched molecular layers in 528 primary breast tumors from TCGA-BRCA. It also holds the controls and the
pre-registered criteria that bound what the measurement licenses. The pipeline is a sequence of numbered
Python stages. Each stage reads files, writes one JSON artifact, and states in that artifact what it did
not establish. Every verdict quoted below comes from the artifact that holds it.

## Design principles

### One stage, one script, one artifact

Every number that reaches a manuscript is produced by a numbered script in `code/` that writes a single
JSON artifact into `results/<nn>_<name>/`. A stage does not update a shared results file, and no stage
mutates another stage's output. The reason is traceability in one step. A reader who has a number can name
the file that holds it, the script that wrote it, and the time it was written. No execution history has to
be reconstructed.

### The artifact carries its own code digest and the digest of every input

Each artifact records the path of the script that produced it and the first 16 hexadecimal characters of
that script's SHA-256 digest. It records the same for every shared module and every input file it read.
Stage 99, for instance, records `code_sha256_16` for itself and `shared_machinery_sha256_16` for
`code/budgetlib.py`. The inventory stage digests only the first four mebibytes of each source matrix,
under the key `sha256_head`, because the source files are large. That span is a declared limit of that
stage's digest.

The reason is that a stage's output is a function of its code and its inputs. If either changes, the
artifact that was written under the old pair is still on disk and still says which pair it was.

### A constants block holds every threshold

Thresholds, budgets, seeds and bars are module-level constants, not literals scattered through the body
and not command-line arguments. `code/budgetlib.py` holds `K_PREFILTER = 5000`, `MAX_ITER = 20000`,
`NOISE_FLOOR = 0.0162` and the md5 digest of the subtype label table, `b1d07433e6009878ef2d3a14526535cb`.
Stage 99 holds `BUDGET = 500`, `N_PERM = 20` and its two seeds. The constants are copied into the artifact
so the file states the numbers it was judged under.

The reason is that a threshold reachable only by reading the code is a threshold that can be adjusted
after the result is seen.

### Each artifact states what the stage does not establish

Artifacts carry a field naming the inferences the stage does not support. Stage 81's
`what_this_stage_does_NOT_establish` says that the cohort definition and the joins still see the whole
cohort and are not tested there. It adds that the fold-internal filter is the stricter choice rather than
the better one, and that only the site-grouped partition was run. Gate L's verdict carries the same kind
of field. It names the batch proxy as tissue source site, with finer processing units not recoverable at
the patient barcode. It states that the verdict certifies the harmonization stage alone.

The reason is that the common failure is not a wrong number but a number read past its scope.

### Artifacts are immutable, so a correction is a new run

A stage is never re-run in place. A correction is a new stage with a new directory, and the superseded
artifact stays on disk with a pointer to its replacement. The prior-art census artifact in
`results/29_g6_census/` carries a status reading "SUPERSEDED IN PART by stage 29b", with the path of the
stage that replaced it. The same pattern links stage 40 to stage 40b and stages 66, 66b and 66c. Suffixed
stage identifiers, `62`, `62b`, `62c`, are how a chain of corrections is spelled.

The reason is that an edited artifact cannot be distinguished from an artifact that was always right. The
record of what was first measured is part of the result.

### Criteria are fixed in a written record before the stage runs

Each gate and each control carries its acceptance criterion as text written before the stage executed, copied
verbatim into the artifact. One exception is recorded below. The discrimination, calibration and subgroup
metrics of stage 97 were specified after the accuracies were on record and carry no advance bar, so they are
exploratory. Stage 99's `prereg` block states five bars by name, B0 to B4. The reference cell must reproduce
the composition on record before any other cell is read. Expression's real share must exceed the 95th
percentile of the permuted draws. Copy number must receive no column under mutual information, and none under
the immunohistochemistry endpoint. A molecular reading is licensed only if the middle three hold together.
Stage 81 carries its bar as `declared_bar_verbatim`, including the consequence of failing it: the
fold-internal number becomes the number of record.

The reason is that a criterion chosen after the measurement can only confirm it.

### A stage that cannot resolve a value refuses to write

Stages fail loudly instead of filling a gap. Every stage checks for the `PROJECT2_ROOT` marker and exits
rather than writing into an unmounted path. `budgetlib.load_cohort` raises if the subtype table's md5 is
not the verified one. Stage 99 collects refusals and writes nothing if the reference cell does not
reproduce the composition on record. Stage 97 refuses if a patient was never in a test fold, or if a
predicted probability is missing. It also refuses if a layer that was declared to take zero slots turns
out not to be all zero, or if an undeclared layer turns out to be.

The reason is that a default value is indistinguishable from a measurement once it is in a file. A stage
that writes zero for a value it could not read has produced a number with no source.

## Data flow

**Public sources.** The six TCGA-BRCA molecular matrices and the clinical supplement come from the UCSC
Xena GDC hub, which redistributes Genomic Data Commons data. The five-class PAM50 endpoint comes from the
PanCanAtlas subtype table, pinned by the md5 digest of the whole file. The independent cohort comes from
cBioPortal, and further public data from DepMap. Paths are resolved through `config/paths.json` and
nowhere else.

**Inventory.** Stage 00 counts patients per layer, digests each source file, and writes a feasibility
verdict per question. Counts are patients, never samples, and primary tumors only.

**Harmonization.** Stage 01 freezes the analysis cohort, annotates batch as tissue source site, attaches
measured tumor purity, and writes the cross-validation splits to
`results/01_harmonise/splits_primary.tsv`. It then builds the microRNA and protein matrices and records
index maps into the four larger matrices rather than copying them. The frozen cohort is 528 primary tumors
carrying all six layers, cut from a base of 1,098 patients in 23 availability patterns.

**Where the splits are written, and why first.** The splits are written to disk before any matrix is read
and before any scaling, centering, imputation or feature-selection statistic is computed. The verdict
artifact in `results/01_harmonise/GATE_L_VERDICT.json` records the write time, `2026-11-21T21:23:45`,
states `matrices_built_after_splits: true`, and lists `preprocessing_statistics_computed_here` as empty.
The ordering matters because a partition chosen after a preprocessing statistic has been computed over all
patients is a partition that has already seen the held-out rows. Writing the splits first makes that
impossible for this stage, and makes the discipline checkable for every stage after it. Each one reads the
same frozen file. The field `what_this_does_not_guarantee` says plainly that downstream stages must still
fit inside the training fold on their own, and that this verdict certifies the harmonization stage only.

**Label-free prefilter.** Each layer is reduced to its 5,000 highest-variance columns before any model is
fitted. MicroRNA at 1,881 columns and the protein array at 487 carry fewer and pass through whole, so the
candidate pool is 22,368 columns. The filter uses no label, so it cannot leak the outcome. In the primary
runs, though, it is computed once over the whole cohort and therefore sees every patient's features. That is a
declared deviation from fold-internal preprocessing, and it is measured rather than argued.

**Fold-internal recomputation.** Stage 81 recomputes the same prefilter inside each training fold, with
every downstream step unchanged. Both conditions run through `code/budgetlib.py` with one boolean flipped,
in the same process, so a difference between them cannot be a difference of implementation. The
whole-cohort condition has to reproduce the published accuracies before the comparison is allowed to
proceed. The artifact records the fixture check, expected 0.8958 and 0.8428, both obtained.

**Selection under a budget.** Inside each training fold, each layer's prefiltered block is prepared.
Non-finite cells are replaced by the column median over the training rows, and the test fold is imputed
with the same training-fold medians. Both are standardized on training-fold statistics. The per-column
analysis of variance F statistic against the five classes is then computed on the prepared block. Three
allocation rules share that operator. Arm T gives the transcriptome alone the whole total budget. Arm E
takes `floor(b/6)` columns from each layer, which at `b = 500` is 83 per layer and 498 in total, a
discrepancy preserved rather than repaired. Arm P pools every layer's prepared columns and takes the top
`b` by in-fold F. An alternative convention computes F on the raw block, where a non-finite cell becomes
zero; it selects different columns, and both conventions are reported.

**Estimator.** One estimator is used in every arm, at every budget, on every partition. It is an L2-penalized
multinomial logistic regression from scikit-learn with `C = 0.1`, the lbfgs solver, `max_iter = 20000`,
`tol = 1e-6` and a fixed random state. Nothing about it is tuned to any result. Holding it fixed makes a
difference between two arms a difference of design rather than of model class. The manuscript
describes it as a measuring instrument rather than a contribution. Convergence warnings are recorded in
the artifacts rather than suppressed.

**Reporting.** What stage 97 found is one of the study's three negatives. The layer-informed pooled arm
reached the highest accuracy, 0.9053 against the transcriptome's 0.8958. That advantage of 0.0095 sits inside
the 0.0162 noise floor. The pooled arm was worse on every other measure: macro one-vs-rest area 0.9766 against
0.9818, expected calibration error 0.0397 against 0.0250, multiclass Brier 0.1607 against 0.1557. The equal
six-layer split was worse on all four. These metrics were specified after the accuracies were on record, so
they are exploratory and no bar was fixed for them in advance.

Stage 97 refits the frozen folds under the same fixed seed to recover the out-of-fold
predicted probabilities the earlier stages discarded. It refuses to write unless every recomputed accuracy
equals the value on record. It writes per-class metrics, reliability bins, the pooled composition
across budgets and the subgroup table as comma-separated source data beside its JSON. That source data,
under `results/source_data/` and `results/source_data_v8/`, carries provenance per row. In
`results/source_data_v8/F0_constants.csv` the columns are `constant, value, source, field`, where
`source` is an artifact path and `field` is the key path inside it. `results/source_data/` carries no
constants file of its own.

## The layers

Four of the six matrices were built by a preceding project and are read here by index map. Only the
microRNA and protein matrices are built by the stages in this repository.

| Layer | Representation | Columns as stored | Prefiltered pool |
|---|---|---|---|
| Gene expression | log2(TPM + 1) | 60,660 GENCODE v36 genes | 5,000 |
| DNA methylation | beta value, Illumina HumanMethylation450 | 485,577 probes, 18.57% missing | 5,000 |
| Copy number | log2((CN + 0.5) / (ploidy + 0.5)), clipped to ±3, gene-level ASCAT3 | 60,623 genes | 5,000 |
| Somatic mutation | binary indicator of at least one call of any consequence | 15,144 HGNC symbols | 5,000 |
| MicroRNA | log2(RPM + 1) | 1,881 miRBase precursors | 1,881 |
| Protein array | normalized, median-centered log-scale reverse-phase array | 487 antibodies | 487 |

The pool shares that enrichment is measured against follow from those sizes. They are 0.2235 each for
expression, methylation, copy number and mutation, 0.0841 for microRNA and 0.0218 for the protein array,
over a pool of 22,368 columns.

Units were verified rather than assumed. Back-transforming each entry as two to the power of that entry
minus one and summing over columns returns exactly 1,000,000 per patient for both the expression and the
microRNA matrix. Methylation values sit in the unit interval, so the layer is beta rather than an M-value.
The stored copy-number minimum is −1.5850, which is exactly log2(0.5/1.5), so the pseudocount is active as
stored. The mutation layer applies no consequence filter, and its builder reads the gene column and
ignores the effect column.

The frozen cohort's five classes hold 274 luminal A, 111 luminal B, 88 basal-like, 35 HER2-enriched and 20
normal-breast-like tumors, so a majority-class classifier reaches 0.5189. Every accuracy in the repository
is read against that rate. The smallest class gives four patients per test fold, which bounds what any
per-class estimate can resolve.

## Gates

A gate in this pipeline is a pre-registered PASS or FAIL criterion that blocks the work behind it. Each
gate stage writes a verdict artifact; the stages downstream of it read that artifact and refuse to proceed
without it. A gate's verdict is not a quality score. PASS and FAIL each license something different. A
FAIL is a result, not a defect to be repaired by re-running the gate under easier terms. Where a criterion
turned out to have no power, the gate records that it could only return one answer and issues no verdict.
It does not report the answer it was forced to give.

The verdicts below are quoted from the artifacts shipped in `results/`.

| Gate | Question | Verdict | Artifact |
|---|---|---|---|
| 0, feasibility | Do the data support the design? | Q1 complete-case size PASS, at 528 patients and 88 basal-like against a bar of 300 and 60; Q2 depth as the contribution PASS pan-subtype, FAIL within one subtype; Q3, Q4 and Q5 FAIL | `results/00_inventory/GATE0_VERDICT.json` |
| L, leakage | Are the splits written before any preprocessing statistic? | PASS, scoped to the harmonization stage | `results/01_harmonise/GATE_L_VERDICT.json` |
| C, model class on subtype | Does the simple approach fail on the five-class endpoint? | FAIL on E1; NO VERDICT on the binarized survival endpoint E2 | `results/20_gate_c_amended/GATE_C_VERDICT.json` |
| C-S, model class on survival | Does the simple approach fail on survival as time to event? | FAIL. CS-0 admissible, CS-1 resolved, CS-2 FAIL | `results/23_gate_cs/GATE_CS_VERDICT.json` |
| Prior-art census | Does a published record already state the claim? | PASS on protocol power and specificity only. Of seven claims read: 0 published, 5 partial, 2 with no prior art found. The artifact states that the gate cannot establish novelty, and the headline framing is occupied by a preprint first published on 14 August 2026 | `results/29_g6_census/VERDICT.json`, `results/62_g6_census_amended/VERDICT_RUN2.json` |

Gate 0's Q2 is the reason the estimator is held fixed. Its criterion makes depth defensible as the
contribution only at 500 or more matched patients, and only at the same count within a single subtype.
This cohort does not reach that count.

Gate C licenses complexity only if the best simple baseline's site-grouped area under the curve falls
below 0.80. Expression alone reaches 0.9971, so the gate FAILS and no architectural claim may be built on
that endpoint. Label permutation keeps every baseline at or below 0.6, at a permuted maximum of 0.5558, so
the pipeline is not leaking. The degenerate label-free baseline reaches 0.7943, below the 0.80 bar, and
the artifact records that an earlier statement of it clearing the bar no longer holds. A FAIL here says
the simple approach did not fail. It is not evidence about whether integration helps, and the artifact's
`not_permitted` list says so.

Gate C-S runs on 523 of the 528 patients with censoring kept, at 66 events. Its bars are read at runtime
from a no-signal null computed at each covariate width. Stage and age reach 0.7470 against a bar of
0.6293, so the endpoint carries signal and both answers were available. The protein array alone at 0.6762
and methylation alone at 0.6489 beat the single-modality bar of 0.6243, so the simple approach does not
fail and the gate FAILS. The point estimates are where that verdict stops. Stage 34 resampled the same
arms at 4,000 draws. It found that five of the six arms above their bar, both of these among them, have
patient and whole-site intervals that contain the bar. Only clinical stage with age is clear of it, so
the gate's FAIL stands while the reading that the layers extract survival signal does not.

The repository also carries the gate stages for a cross-screen contrast on public perturbation and
dependency data, which the manuscript reports only as limits. Their verdicts are read from the
shipped artifacts.

| Gate | Verdict | Stage |
|---|---|---|
| Estimability | FAIL | `04_gate_d` |
| Identifier and overlap arithmetic | PASS | `06_gate_d2` |
| First circularity gate | FAIL, interpretation withdrawn | `07_gate_x_prime` |
| Well-posed circularity gate | PASS | `09_gate_x_double_prime` |
| Confounder gate | FAIL on paralogue buffering | `10_gate_x` |
| Scope-restricted re-run | FAIL, successor recorded as PASS | `11_gate_x_restricted` |
| Calibration stability | PASS | `13_gate_x_calibration`, `15_gate_xc2_xp` |
| Pan-lethality | FAIL | `15_gate_xc2_xp` |
| Entry rule | NO VERDICT, its criterion had no power | `25_gate_xe` |

## Controls

A control in this pipeline is a run whose purpose is to fail if the result is an artifact. Controls are
not optional diagnostics; several of them changed what the repository reports.

**Label-permuted null on the selection operator.** Twenty draws of the same operator on the same folds,
with the labels permuted inside the training fold. Under a permuted label the median share of the 2,500
slot assignments taken by somatic mutation is 0.4254 and by copy number 0.1078, rising to 0.3328 at the
95th percentile. Expression's median falls to 0.1644, below its own pool share, and its observed 0.5944
exceeds the null's 95th percentile of 0.2722 by more than a factor of two. Without this null, a
concentration in expression could be a property of the column counts alone.

**Operator and endpoint substitution.** Stage 99 holds the cohort, the folds, the prefilter, the budget,
the imputation, the standardization and the estimator fixed and changes one thing at a time. Mutual
information in place of the F statistic leaves the enrichments at 2.63 for expression and 1.76 for
methylation. A three-marker immunohistochemistry receptor label is read from protein staining with a
fluorescence in situ hybridization rescue, and is measured by none of the six layers. It gives 2.47 and
1.86 on 77 triple-negative against 405 non-triple-negative patients, with 46 indeterminate patients
excluded. Copy number receives no column in any cell or fold. That endpoint is binary and imbalanced, so
its composition is not numerically comparable to the five-class composition. What it settles is whether
copy number enters at all when the label cannot have come from expression.

**Criterion-power controls.** Two stages exist only to ask whether a criterion could have returned the
other answer. Stage 24 tested the criterion a later gate was to be judged on and found it VOID, because
the association it tested is forced by the contrast's own definition. Stage 27 tested the
adjustment-stability statistic behind two consequential verdicts and found it USABLE. An adjuster with no
association can clear the 0.80 bar, so the criterion can return either answer, and both FAILs stand. A
criterion with only one possible answer is reported as having no verdict rather than as a finding.

**Fold-internal filter check.** Stage 81 moves the label-free prefilter inside each training fold. Its bar
required every arm to move by less than the noise floor of 0.0162, and the sign of the six-layer deficit
to be unchanged. The stated consequence was that a larger movement would make the fold-internal numbers
the numbers of record. The verdict is PASS, with the transcriptome-only arm at 0.8958 in both conditions.

**Permutation efficacy.** A permutation control is only a control if it destroys what it is asserted to
destroy. Stage 55b measured that. Permuting the 2,500 added columns took their mean absolute F against the
label from 10.3210 to 0.9682, which lies inside a label-permuted null of 0.8379 to 1.1314. The columns
were therefore stripped of label information, and the deficit survived.

**Random-allocation reference distribution.** A pooled allocation is one point in the space of allocations
of a fixed budget. Stage 63 therefore drew reference distributions over the same partitions at a matched
total of 500 features, 14,700 allocations in all. The adjudication unit, the three-state read-out rule,
the concordance threshold and an advance prediction were all fixed before the first allocation was drawn. The
prediction did not hold, and the 20 partitions were discordant with the adjudicated verdict at the
threshold of 18 of 20. The artifact's license field records what may be said as a result: only that the
position of the pooled rule in the allocation null is not stable across this cohort's partitions at this
budget.

**Oracle bound.** Stage 72 let an oracle pick, per partition, the best of all twelve arm-by-budget cells
with knowledge of that partition's own result. It gains 0.0022 over the transcriptome at 500 features, at
a paired standard deviation of 0.0038, with the noise floor 7.4 times that bound. The transcriptome at the
smallest budget is itself the best of the twelve cells in 13 of 20 partitions. A cheating allocation
cannot win by a resolvable margin here, so no honest one can.

**Allocation without the endpoint's own layer.** Stage 82 repeated the matched-budget comparison over the
five layers that did not generate the endpoint. The verdict is PARTIAL: the span exceeds the noise floor
at 500 features, 0.0171, and not at 3,000, 0.0038.

**Independent cohort.** The allocation comparison was repeated on an independent breast cohort of 1,756
patients carrying three of the six layers, with no patient identifier shared with the primary cohort.
**Both pre-registered bars FAILED.** The first required the allocation span to exceed the noise floor in
at least three of the four budgets. It did so in one, and the artifact's verdict is FAIL. The second
required the concatenation to sit below the transcriptome at 3,000 features by more than the floor. The
sign reversed instead, at −0.0051 and −0.0052, and that verdict is FAIL as well. DNA methylation, one of
the two layers that carry the enrichment in the primary cohort, is absent from that cohort altogether. A
failure to reproduce across platform, gene space, label derivation, layer count and population is weaker
evidence than a reproduction would have been. It narrows the claim to the regime where the budget
binds.

**Estimator guard.** Stage 85 asked at what noise scale the guard on the half-maximal residual estimator
stops holding. Its verdict is `NOT_CERTIFIED`: the guard keeps a false-emission rate below 0.05 only to a
noise scale of 0.0742, against the 0.14513 the corpus permits. The measurement that would certify it is a
non-targeting guide set with phenotype values, which the corpus does not contain.

**Reproduction fixtures.** Several stages refuse to proceed unless a baseline condition reproduces a
number already on record. Stage 36 requires every recomputed pooled area under the curve to equal the
earlier stage's to four decimal places across nine arms. A reproduction that has drifted produces a
plausible spread for the wrong pipeline.

## Provenance

The artifact contract is the same for every stage. An artifact is a single JSON object whose top level
carries, at minimum:

- the stage number and a one-line statement of what the stage asked,
- the time it was generated, in UTC,
- the path of the script that wrote it and the first 16 characters of that script's SHA-256 digest,
- the same pair for every shared module imported,
- the digest and path of every input file read,
- the pre-registered criteria, verbatim, under `prereg` or a bar field,
- the constants the run used,
- the measured results,
- the verdict against the criteria, with a field saying what PASS and FAIL each mean for that stage,
- a field naming what the stage does not establish.

Stage 99's artifact, `results/99_composition_provenance/COMPOSITION_PROVENANCE.json`, has these real
top-level keys:

```
stage
title
generated_utc
code_file
code_sha256_16
shared_machinery
shared_machinery_sha256_16
prereg
budget
cohort_n
ihc_endpoint
pool
pool_share
cells
enrichment
verdict
```

`code_sha256_16` there is `e6ff97d0879bfa47` and `shared_machinery_sha256_16` is `f1a6aa29cddb455d` for
`code/budgetlib.py`. `prereg` holds the five bars as sentences, with a sixth saying what a pass does not
license. `ihc_endpoint` records the source file, its digest, and the counts 77, 405 and 46.
`verdict` holds one boolean per bar and the detail each boolean was decided on, so the decision can be
re-derived from the file without re-running the stage.

`results/FILE_MANIFEST.json` lists every file in the release with its byte count and full SHA-256 digest,
445 entries at the time of writing.

## Directory contract

| Path | Contents |
|---|---|
| `code/` | One numbered script per stage, plus three shared modules: `budgetlib.py` for the budget-allocation pipeline, `coxlib.py` for the survival estimators, and `screenlib.py` for the two-point screen contrast. A shared module exists so that a gate and its controls cannot drift apart, and it writes no artifact and decides no verdict. |
| `config/` | `paths.json` only. Every stage resolves every path through it. Roots contain spaces, so every shell crossing quotes. |
| `results/` | One directory per stage, named `<nn>_<name>`, holding that stage's JSON artifact and any readable report rendered from it. `results/source_data/` and `results/source_data_v8/` hold the per-column derived data as comma-separated files with a provenance column. A third directory, `results/source_data_programme/`, holds the 31 files behind the program-wide quantities: the prior-art census ablation, the layer-availability patterns, the survival arms, the admission instrument and the duplex screen. `results/FILE_MANIFEST.json` digests the release. |

A stage directory is append-only in practice. A correction arrives as a new directory with a suffixed
stage identifier, and the superseded artifact keeps a status field pointing at its replacement. A readable
Markdown report beside an artifact is rendered from that artifact by a script, and is never hand-edited.
It therefore cannot drift from the numbers it reports. Stages run from the repository root one at a time, for
example `python3 -u code/99_composition_provenance.py`, with no arguments that could change a result.

## What the architecture does not give you

**The pre-registration records themselves are not redistributed here.** Each gate and control artifact
names the record that fixed its criteria and copies the criteria into the artifact verbatim. The bar a
stage was judged against is therefore readable in this release. The surrounding records, the
specifications they cite and the decision log are not included. A reader can check that a criterion was
recorded as fixed before the run and read its text. That reader cannot audit from this repository alone
the deliberation that set it.

**The raw matrices are not here.** The six TCGA-BRCA molecular matrices, the clinical supplement, the
subtype table, the independent cohort and the public perturbation and dependency releases are not
redistributed. All of them are public, and `config/paths.json` names the file each stage expects. What the
release carries is the code, the derived artifacts and the source data. Stages that read a per-patient
file also depend on intermediate outputs that are not included, the frozen split assignment among them.
The pipeline is therefore readable and auditable end to end, but it is not runnable from a clean checkout
without first obtaining the sources and rebuilding the harmonization stage.

**The recorded environment is incomplete.** One stage's environment is recorded in full. The per-fold
subtype analysis ran on 26 November 2026 under Python 3.12.0 with numpy 2.5.2, scipy 1.17.1 and
scikit-learn 1.8.0. No requirements file, lock file or environment export exists for the other stages, so
the versions under which they ran are not recorded. `requirements.txt` at the repository root pins
that one recorded environment and lists the remaining imports unpinned, because their versions are
not recorded.
Numerical results from a penalized optimizer can depend on the linear algebra backend and on solver
version. Exact reproduction of a digit is therefore not guaranteed by the code alone. The artifacts record
the solver, `max_iter` and `tol` each run used, and record convergence warnings rather than suppressing
them. That is what makes a divergence detectable.

**The limits the gates themselves state.** Gate L certifies the harmonization stage only. Stage 81
shows that moving the label-free filter inside the fold costs less than the noise floor. It does not show
that no other step sees the whole cohort: the cohort definition and the joins do. The copy number
exclusion is conditional on a 500-column budget. Methylation's share is not shown to be independent of
expression. No part of the design supports a causal reading of any layer's contribution. No part of this
study was assayed, and no experiment or assay was performed.
