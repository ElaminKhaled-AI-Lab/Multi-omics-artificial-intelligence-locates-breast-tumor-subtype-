# At a fixed feature budget, breast tumor subtype information concentrates in expression and methylation

This repository holds the analysis code and the derived results for a study of where five-class
intrinsic subtype information sits across six matched molecular layers. The cohort is 528 primary
breast tumors from TCGA-BRCA. At a fixed 500-column selection budget the selected columns are
enriched 2.66-fold in gene expression and 1.71-fold in DNA methylation against each layer's share
of a 22,368-column candidate pool. Copy number receives no column in any cross-validation fold.
Twenty label-permuted draws of the same selection operator give copy number a median 0.1078 of
those slots, so the exclusion is not what the candidate pool alone would produce. Two conditions
travel with that result. Copy number's exclusion is conditional on the 500-column budget: the same
selection takes 48 summed columns at 2,000 and 197 at 3,000. DNA methylation's share is not shown
to be independent of expression. The manuscript these files accompany is under submission; nothing
in the study was assayed.

Four documents carry the detail. [ARCHITECTURE.md](ARCHITECTURE.md) describes the pipeline and its
provenance contract. [docs/STAGE_INDEX.md](docs/STAGE_INDEX.md) lists every stage and what it
writes. [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md) names each external dataset and its route.
[docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) covers what is and is not recorded about the
software environment.

## What this repository contains

| Directory | Contents |
| --- | --- |
| `code/` | The 97 numbered stage scripts behind the manuscript's reported numbers, three shared modules (`budgetlib.py`, `coxlib.py`, `screenlib.py`) and one shell driver. Four of the six layer matrices are read from a preceding project rather than rebuilt here, and the source-data export stage is not part of this release. |
| `config/` | `paths.json`, the one file through which every stage resolves its inputs and outputs. No stage hard-codes a path. |
| `results/` | 78 numbered stage directories holding 147 JSON artifacts, 48 stage reports and 16 tab-separated files, plus three export directories holding 95 of the release's 101 comma-separated files: `results/source_data_v8/` carries the 51 per-column files behind the reported quantities, `results/source_data/` the 13-file export that followed it, and `results/source_data_programme/` the 31 program-wide files. |
| `docs/` | `STAGE_INDEX.md`, every stage with what it does and where it writes; `DATA_SOURCES.md`, each external dataset and its route; `REPRODUCIBILITY.md`, what is and is not recorded about the software environment of each stage. |

`results/FILE_MANIFEST.json` lists all 445 released files with a SHA-256 digest for each. Every
stage writes a JSON artifact carrying its own code digest and the digest of each input it read.
The artifact also holds a constants block with every threshold, and a statement of what the stage
does not establish. Artifacts are immutable: a correction is a new run, and a superseded run stays
on disk with a pointer to its replacement.

## The question

Multi-omics integration is most developed in breast cancer, and the published frameworks are
usually benchmarked against one another. Those comparisons share a convention that gives each
molecular layer the same number of columns, and the convention is rarely reported as a variable.
An early-fusion model fitted on concatenated features draws preferentially on whichever layer
supplies the most columns. A layer with more columns has more opportunities to contain a column
that separates the classes. A reported integration deficit may therefore reflect the molecular
content of the added layers, or only the number of columns those layers bring.

What a benchmark fixes, it cannot measure. The distinction has also been hard to settle because two
confounders sit on top of it. The first is the selection operator. A per-column analysis of
variance F statistic ranks columns by marginal association with the label. A layer's share of the
selected set may therefore be a property of the statistic rather than of the layer. The second is
the endpoint: the five-class PAM50 call is an expression-based classifier's output, so expression's
prominence among the selected columns may be definitional rather than discovered. Dropping
expression from the predictor matrix addresses neither confounder, because that change leaves both
the operator and the label untouched.

This study treats the convention as the object of measurement. The cohort, the folds, the
prefilter, the budget and the estimator are held fixed. The selection statistic and the endpoint
change one at a time against a label-permuted null.

## What was measured

The cohort is a frozen set of 528 primary breast tumors from The Cancer Genome Atlas. Every one of
them carries all six of gene expression, DNA methylation, copy number, somatic mutation, microRNA
expression and reverse-phase protein array simultaneously. The five classes hold 274 luminal A, 111
luminal B, 88 basal-like, 35 HER2-enriched and 20 normal-breast-like tumors. A majority-class
classifier therefore reaches 0.5189, and every accuracy below is read against that rate. The cohort
is cut from a base of 1,098 patients in 23 distinct layer-availability patterns. Neither subtype
composition nor death rate differs detectably between the two, at p = 0.7055 and p = 0.2237 on
uncorrected Pearson chi-square tests. No minimum detectable shift was computed for either test, so
neither is evidence that no shift exists.

Each layer is reduced to its 5,000 highest-variance features before any model is fitted. The filter
is label-free. MicroRNA carries 1,881 features and the protein array 487 antibodies, and both pass
through whole, so the candidate pool is 22,368 columns in all. Expression, methylation, copy number
and somatic mutation each hold 0.2235 of that pool, microRNA 0.0841 and the protein array 0.0218.

Selection takes the top 500 columns of the pooled, prepared concatenation inside each training fold.
Two selection statistics were used in turn. One is the per-column analysis of variance F against
the classes, computed on the prepared block after median imputation and standardization on
training-fold statistics. The other is mutual information, which is non-parametric and estimated
from nearest neighbors. Two endpoints were used in turn. The reference endpoint is the five-class
PAM50 call from the PanCanAtlas subtype table, pinned by the md5 digest of the whole file. The
substitute is a three-marker immunohistochemistry receptor label read from protein staining, with a
fluorescence in situ hybridization rescue for equivocal HER2. None of the six layers measures it.
That label carries 77 triple-negative and 405 non-triple-negative patients, with 46 indeterminate
patients excluded. It is binary and imbalanced, and its composition is not numerically comparable
to the five-class one. It also disagrees with the basal-like call in both directions on the same
cohort: 19 basal-like patients are not triple-negative, and 17 triple-negative patients are not
basal-like.

The estimator is one L2-penalized multinomial logistic regression from scikit-learn, with C = 0.1,
the lbfgs solver, max_iter 20,000, tol 1e-6 and a fixed random state. It is held fixed across every
arm, every budget and every partition, and nothing about it was tuned to any reported result. The
manuscript describes it as a measuring instrument rather than a contribution. When two arms differ,
the difference is a difference of design, because the model class is identical on both sides.

Three allocation arms are compared at total budgets of 500, 1,000, 2,000 and 3,000 features. Arm T
gives the transcriptome alone the whole total. Arm E takes an equal per-layer split of floor(b/6)
features from each of the six layers. At b = 500 that is 83 per layer and 498 features in total
rather than 500. The discrepancy is preserved rather than repaired. Arm P pools every layer's
prepared columns and takes the top b by in-fold F, so the allocation is whatever the label favors.

Resampling is reported as a measured variable rather than assumed. The primary protocol is five
folds grouped by tissue source site, so that no site appears in both training and test. That
protocol is the declared adjudication unit for every pre-registered bar. A secondary fixed
partition and 20 random ungrouped five-fold partitions drawn from fixed seeds supply paired
spreads. Repeated evaluation of identical arms across the 20 partitions gives a draw-to-draw spread
of 0.0162 in accuracy. That noise floor sits beside every difference reported, and a smaller
difference is reported as not resolvable regardless of any interval.

The null is 20 label-permuted draws of the reference operator on the same folds. Five bars were
fixed in the analysis code before the run, B0 to B4. The reference cell must reproduce the
composition already on record before any other cell is read. Then four more. Expression's real
share of the selected slots must exceed the ninety-fifth percentile of its share across the
permuted draws. Copy number must receive no column in any fold under mutual information. It must
receive none under the immunohistochemistry label. A molecular reading is licensed only if those
three hold together.

## Results

### Layer composition at a 500-column budget

Summed across the five site-grouped folds, expression supplied 1,486 of the 2,500 slot-assignments
and methylation 953. Somatic mutation gave at most one column per fold, and copy number gave none in
any fold.

| Layer | Pool columns | Pool share | Selected share | Enrichment |
| --- | --- | --- | --- | --- |
| Gene expression | 5,000 | 0.2235 | 0.5944 | 2.66 |
| DNA methylation | 5,000 | 0.2235 | 0.3812 | 1.71 |
| Copy number | 5,000 | 0.2235 | 0.0 | 0.0 |
| Somatic mutation | 5,000 | 0.2235 | 0.0012 | 0.005 |
| MicroRNA | 1,881 | 0.0841 | 0.016 | 0.19 |
| Protein array | 487 | 0.0218 | 0.0072 | 0.33 |

### The label-permuted null

Twenty permuted draws of the same operator on the same folds give a different composition entirely.
Expression's observed 0.5944 exceeds the null's ninety-fifth percentile by more than a factor of
two, and copy number takes fewer columns than chance rather than merely failing to take any.

| Layer | Observed share | Null median | Null 95th percentile |
| --- | --- | --- | --- |
| Gene expression | 0.5944 | 0.1644 | 0.2722 |
| DNA methylation | 0.3812 | 0.1756 | 0.2533 |
| Copy number | 0.0 | 0.1078 | 0.3328 |
| Somatic mutation | 0.0012 | 0.4254 | 0.558 |
| MicroRNA | 0.016 | 0.0844 | 0.1124 |
| Protein array | 0.0072 | 0.0142 | 0.0214 |

### The composition under a changed statistic and a changed endpoint

Each of the two confounders was replaced in turn, with the cohort, the folds, the prefilter, the
budget, the imputation, the standardization and the estimator all held fixed. Across the four cells
the expression enrichment lies between 2.47 and 2.66 and the methylation enrichment between 1.71
and 1.91. Copy number receives no column in any cell or fold.

| Statistic and endpoint | Expression | Methylation | Copy number |
| --- | --- | --- | --- |
| F statistic, five-class call (reference) | 2.66 | 1.71 | 0.0 |
| Mutual information, five-class call | 2.63 | 1.76 | 0.0 |
| F statistic, immunohistochemistry label | 2.47 | 1.86 | 0.0 |
| Mutual information, immunohistochemistry label | 2.48 | 1.91 | 0.0 |

### Copy number's exclusion belongs to a binding budget

The same pooled selection receives no copy-number column at budgets of 500 and 1,000, 48 of the
10,000 slot-assignments at 2,000, and 197 of the 15,000 at 3,000. Expression's share of the selected
set is flat over the first step, 0.5944 at 500 against 0.5978 at 1,000, and falls above that to
0.5365 at 3,000. No sentence in the manuscript describes copy number as uninformative.

| Total budget | Copy-number columns, summed over folds | Expression's share of the selected set |
| --- | --- | --- |
| 500 | 0 of 2,500 | 0.5944 |
| 1,000 | 0 of 5,000 | 0.5978 |
| 2,000 | 48 of 10,000 | 0.5608 |
| 3,000 | 197 of 15,000 | 0.5365 |

### The concatenation deficit, and what it is made of

| Quantity | Value | What it is |
| --- | --- | --- |
| Six-layer concatenation at 500 features per layer | 0.8428 | Accuracy under site-grouped resampling |
| Transcriptome alone at 500 features | 0.8958 | Accuracy under the same resampling |
| Deficit | 0.0530 | Difference between the two above |
| Paired difference across 20 partitions | 0.0611 | Paired SD 0.0119; bootstrap 95% interval 0.0561 to 0.0662 |
| Noise floor | 0.0162 | Draw-to-draw spread of identical arms across the 20 partitions |
| Dimensionality-matched permutation arm | 0.8295 | Added columns replaced by permuted copies preserving every marginal |
| Added columns' mean association with the label | 10.3210 before, 0.9682 after | The permuted value sits inside a label-permuted null of 0.8379 to 1.1314 |
| Permuted arm against the unpermuted concatenation | 0.0133 | Below the noise floor, so the two are indistinguishable |

The deficit survives the permutation. What the added columns carry makes no measurable difference
to it, while how many of them there are does. No single-layer ablation restores the transcriptome's
accuracy either. Judged as paired differences across the 20 partitions against the declared bar of
0.0200, exactly one of the six effects is resolvable. Removing expression costs 0.0415 at a paired
SD of 0.0093. Removing somatic mutation gains 0.0180 at a paired SD of 0.0090, which exceeds the
noise floor but not that bar. The remaining four effects range from 0.0010 to 0.0068, and two of
them reverse sign between the site-grouped partition and the paired reading, so no direction is
asserted for either.

### A matched 500-feature budget separates the two allocation rules

| Arm at a matched total of 500 features | Accuracy |
| --- | --- |
| Equal per-layer split | 0.8428 |
| Pooled label-driven allocation | 0.9053 |
| Span at a fixed column count | 0.0625 |

That span stands against a noise floor of 0.0162 and is wider than the spread of either arm across
the 20 random partitions. Under an alternative raw-F convention the equal split returns 0.8447 and
the span is 0.0606. Both conventions are reported, because a paper that does not state its
selection operator is not reproducible. The equal split at a matched total and the six-layer
concatenation at 500 features per layer both return 0.8428, which is 445 of 528 patients in each
case. That agreement is a coincidence at this granularity rather than an identity. Giving the
transcriptome six times its own budget cost it 0.0113, from 0.8958 at 500 features to 0.8845 at
3,000.

### Discrimination and calibration reverse the accuracy ordering

Out-of-fold predicted probabilities were not retained by the stages that produced the accuracies on
record, so the frozen folds were refitted under the same fixed seed to recover them. The refit was
required to reproduce every accuracy on record before any new metric was read, and did so in all
six arm-by-budget cells.

The accuracies in the table below come from the raw-F convention. The equal split therefore reads
0.8447 rather than the 0.8428 of the prepared-block convention used in the matched-budget
comparison above.

| Arm at 500 columns, raw-F convention | Accuracy (95% bootstrap) | Macro one-vs-rest AUC | Expected calibration error | Multiclass Brier |
| --- | --- | --- | --- | --- |
| Transcriptome only | 0.8958 (0.8693 to 0.9223) | 0.9818 | 0.0250 | 0.1557 |
| Layer-informed pooled | 0.9053 (0.8807 to 0.9299) | 0.9766 | 0.0397 | 0.1607 |
| Equal six-layer split | 0.8447 (0.8125 to 0.8750) | 0.9579 | 0.0759 | 0.2442 |

The pooled arm's accuracy advantage of 0.0095 is smaller than the 0.0162 noise floor, and the two
bootstrap intervals overlap across most of their range. On discrimination and calibration the
ordering reverses, and the pooled arm is lower in all five per-class areas under the curve. No
allocation rule measured here improves assignment once the probabilities are examined rather than
the hard calls. These discrimination, calibration and subgroup analyses are exploratory: they were
specified after the accuracies were on record, and no bar was fixed for them in advance.

### Where the errors sit

| Class | Support | Precision | Recall |
| --- | --- | --- | --- |
| Basal-like | 88 | 0.977 | 0.955 |
| HER2-enriched | 35 | 0.857 | 0.857 |
| Luminal A | 274 | 0.895 | 0.960 |
| Luminal B | 111 | 0.864 | 0.802 |
| Normal-breast-like | 20 | 0.700 | 0.350 |

Values are for the transcriptome-only arm at 500 columns. Basal-like reaches area under the curve
0.9989 and area under the precision-recall curve 0.9950 against a 0.167 baseline.
Normal-breast-like reaches 0.6362 under the precision-recall curve against a 0.038 baseline: seven
of its 20 tumors were assigned correctly and ten were called luminal A. The second error
concentration lies on the luminal boundary, where 21 of the 111 luminal B tumors were called
luminal A in both the transcriptome-only and the pooled arm. Neither concentration is visible in an
accuracy of 0.8958, because the two classes involved hold 3.8 and 21.0 percent of the cohort. Both
are properties of the five-class endpoint as much as of any model fitted to it.

### Stratum accuracies, and an oracle bound

Accuracy within strata of age, pathologic stage, race and ethnicity for the pooled arm spans 0.8514
to 0.9304. Every bootstrap interval contains the cohort accuracy of 0.9053, so no gap is resolvable.
The gaps nonetheless run in one direction: the three smaller race and ethnicity strata and stage I
all sit below the cohort accuracy. At 95 and 31 patients this study cannot resolve a difference of
0.03.

| Stratum | Accuracy | Stratum | n | Accuracy |
| --- | --- | --- | --- | --- |
| Age tertile 1 | 0.8895 | White | 393 | 0.9135 |
| Age tertile 2 | 0.8995 | Black or African American | 95 | 0.8737 |
| Age tertile 3 | 0.9304 | Asian | 31 | 0.8710 |
| Stage I | 0.8514 | Not Hispanic or Latino | 453 | 0.9051 |
| Stage II | 0.9145 | Hispanic or Latino | 23 | 0.8696 |
| Stage III | 0.9037 | | | |

Age tertiles are cut at 51 and 63 years. Strata holding fewer than 20 patients are tabulated
separately in the manuscript and are not interpreted.

One oracle is allowed to pick, per partition, the best of all twelve arm-by-budget cells with
knowledge of that partition's own result. It gains 0.0022 over the transcriptome at 500 features,
at a paired SD of 0.0038. The within-budget oracle gains 0.0012 at a paired SD of 0.0027 at 500
features, and at most 0.0021 at any budget.
The noise floor is 7.4 times the leaky bound. The transcriptome at the smallest budget tested is
itself the best of all twelve cells in 13 of 20 partitions. In those 13 an oracle allowed to cheat
cannot improve on it at all. A cheating allocation cannot win by a resolvable margin on this
cohort, so no honest one can.

### The independent cohort fails both pre-registered bars

The independent cohort's three-layer join returned 1,756 patients, 3.3 times the size of the primary
cohort, with no patient identifier in common. It holds 700 luminal A, 475 luminal B, 224
HER2-enriched, 209 basal-like and 148 normal-breast-like calls. A further 218 claudin-low calls, 6
unclassified and 529 patients with no call were excluded and counted.

| Pre-registered bar | What it required | What was measured | Outcome |
| --- | --- | --- | --- |
| Allocation span | Span exceeds the noise floor at three of the four budgets | Exceeded it at one budget: 18 of 20 partitions at 500 features, 1 of 20 at each of 1,000, 2,000 and 3,000 | FAIL |
| Concatenation deficit | The concatenation below the transcriptome at 3,000 features by more than the 0.0162 noise floor | The sign reversed: the transcriptome sat 0.0051 below the equal split and 0.0052 below the pooled allocation, both inside the floor | FAIL |

At a matched total of 500 features the three arms returned median accuracies of 0.8195 for the
transcriptome, 0.8192 for the pooled allocation and 0.7922 for the equal split. That is a per-draw
span of 0.0280 at a paired SD of 0.0070. On the secondary partition grouped by that cohort's own
batch field, no budget's span exceeded the floor.

Both bars license one narrow reading, and it is the reading the manuscript takes. The allocation
rule moves a reported accuracy by more than its own noise floor when the budget binds, which at
three layers means 500 features and not 3,000. The six-layer concatenation deficit does not
transfer to a three-layer restriction on a different platform. A failure to reproduce is weaker
evidence than a reproduction would have been. The assay platform, the gene space, the subtype
call's derivation and the patient population all differ from the primary cohort.

## What this study does not show

The independent cohort failed both pre-registered bars. The allocation span cleared the noise floor
at one of four budgets rather than the three required. At the largest budget the concatenation sat
above the transcriptome, which is the opposite sign to the primary result. That cohort carries
three of the six layers, and DNA methylation, the second of the two layers that carry the
enrichment, is absent from the test altogether. Two hypotheses remain open and both are testable.
If the deficit is a budget effect it should recede as the per-layer allocation widens. If it
requires DNA methylation it will fail again in any three-layer cohort whatever the budget.
Separating them needs a replication carrying all six layers, or at minimum expression and
methylation on matched platforms, with the per-layer budget pre-registered rather than the total.

Copy number's exclusion is conditional on the 500-column budget. The same selection takes 48 summed
columns at a budget of 2,000 and 197 at 3,000. The zero is therefore a statement about the budgets
at which an assay panel size binds, and not about the layer.

DNA methylation's share is not shown to be independent of expression. The two cannot be treated as
separate information sources on this evidence.

No allocation rule tested here improves five-class assignment once discrimination and calibration
are examined rather than accuracy alone. The pooled rule's 0.0095 accuracy advantage is inside the
noise floor and reverses on every other measure. An allocation permitted to read the test fold
gains 0.0022 against a 0.0162 floor.

The primary endpoint is itself a classifier's output. A label computed from expression cannot by
itself show that expression columns are selected for biological reasons, which is why the whole
composition measurement was rerun against the immunohistochemistry label. That control establishes
the sign and the zero rather than a composition numerically comparable to the five-class one.

The enrichments are computed against pool shares set by the label-free variance prefilter, which is
a choice of the analysis rather than a property of the assays. The design supports no causal
reading of any layer's contribution. The subgroup analysis has no power to resolve a gap of the
size it reports. The absence of a resolvable gap is therefore not evidence that no gap exists, and
no fairness claim is made. In the primary runs the prefilter is computed once over the whole
cohort, which is a declared deviation from fold-internal preprocessing. A dedicated run recomputes
it inside each training fold and measures what the deviation costs.

Nothing in this study was assayed. No duplex was synthesized, transfected or tested, and no
computation here demonstrates cellular uptake, transcript knockdown or cell death. The sequence
screens reported in the manuscript measure the design rules rather than any reagent, and the
reagent proposals are stated as requirements for a future wet-laboratory study. The guard on the
half-maximal estimator is not certified: it holds a false-emission rate below 0.05 only to a noise
scale of 0.0742, against the 0.14513 the corpus permits. No clinical utility is claimed. The model
is calibrated on this cohort and has not been calibrated on another. The reading for assay-panel
design would need prospective evaluation on an assay panel actually built to that specification
before it could become a recommendation.

Finally, the prior-art census reaches all but five indexes. Three require a subscriber key this
environment does not hold, one publishes no open query interface, and the fifth returned an
anti-robot challenge page rather than records. Any statement that rests on an absence of prior art
is bounded by the reach of the routes that searched.

## Data

All data analyzed are public. None of it is redistributed in this repository.

| Dataset | Source | Role |
| --- | --- | --- |
| TCGA-BRCA, six molecular matrices and the clinical supplement | UCSC Xena GDC hub, which redistributes Genomic Data Commons data | The 528-tumor primary cohort, and the clinical fields used for the receptor label and the subgroup strata |
| PanCanAtlas molecular subtype table | Public PanCanAtlas release, pinned in code by the md5 digest of the whole file | The five-class intrinsic subtype endpoint |
| Independent breast cohort, expression, copy number and a 173-gene mutation panel | cBioPortal | The three-layer external test of the allocation comparison |
| Cancer dependency data | DepMap | Model-side feasibility assessment, using no patient-derived quantity |
| Graded-knockdown CRISPR interference corpus | Gene Expression Omnibus, accession GSE132080 | The published phenotype series behind the half-maximal residual and its guard |

The layers enter the analysis in the units the sources publish. Gene expression is log2(TPM + 1)
over 60,660 GENCODE v36 genes. DNA methylation is the beta value from the Illumina
HumanMethylation450 array over 485,577 probes, with missing values left intact at 18.57%
missingness. Copy number is log2((CN + 0.5)/(ploidy + 0.5)) from gene-level ASCAT3 calls, clipped to
plus or minus 3. Somatic mutation is a binary indicator of at least one somatic variant call of any
consequence over 15,144 HGNC symbols, with no consequence filter applied. MicroRNA expression is
log2(RPM + 1) over 1,881 miRBase precursors. The protein layer is the normalized,
median-centered log-scale reverse-phase array over 487 antibodies. Those units were verified rather
than assumed.

The independent cohort's expression is an Illumina microarray over 20,384 gene symbols, after 219
duplicated symbols were dropped. Its copy number is a discrete gene-level call from minus two to
plus two over 22,542 symbols, with 2 duplicates dropped. Its mutation layer is a 173-gene panel
reduced to a binary coding-event indicator.

## Reproducing the analysis

Two things are honest to say about reproduction, and both matter before anyone clones this
repository. The raw third-party matrices are not here. The release carries the analysis code and
the derived results, not the input data, and every source above must be fetched from its own
provider under that provider's own terms. Paths are resolved through `config/paths.json`, so
pointing the stages at a local copy of the sources is a matter of editing that one file rather than
the scripts.

The software environment is recorded for one stage and not for the others. The per-fold subtype
analysis ran on 26 November 2026 under Python 3.12.0 with numpy 2.5.2, scipy 1.17.1 and
scikit-learn 1.8.0. No requirements file, lock file or environment export exists for the remaining
stages, so the versions under which they ran are not recorded. A rerun under different versions may
not reproduce the digests in `results/FILE_MANIFEST.json` byte for byte. What each stage does
record is its own code digest, the digest of every input it read, and the constants it used. A
rerun can therefore be checked against the artifact rather than against a claim.

Where exact reproduction is checkable, it was checked. The refit that recovered the out-of-fold
probabilities reproduced all six arm-by-budget accuracies on record before any new metric was read.
The reference composition cell reproduced the per-fold composition on record before any other cell
was read. The whole-cohort prefilter condition reproduced the published accuracies exactly before
the fold-internal comparison was allowed to proceed.

See `docs/REPRODUCIBILITY.md` for the stage-by-stage detail, including the digest scheme, the
artifact contract and the known gaps.

## Repository layout

```
.
├── README.md
├── ARCHITECTURE.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── code/
│   ├── 00_inventory_gate.py          # inventory and pinning of every input
│   ├── 01_harmonise.py               # the 528-patient six-layer cohort
│   ├── ...                           # 97 numbered stage scripts in all
│   ├── 80b_metabric_allocation.py    # the independent cohort, both bars
│   ├── 97_classifier_reporting.py    # discrimination, calibration, subgroups
│   ├── 99_composition_provenance.py  # the four composition cells and the null
│   ├── budgetlib.py                  # shared budget and allocation routines
│   ├── coxlib.py                     # shared survival routines
│   └── screenlib.py                  # shared sequence-screen routines
├── config/
│   └── paths.json                    # the only place a path is resolved
├── docs/
│   ├── STAGE_INDEX.md                # every stage, what it does, where it writes
│   ├── DATA_SOURCES.md               # each external dataset and its route
│   └── REPRODUCIBILITY.md            # what is and is not recorded per stage
└── results/
    ├── FILE_MANIFEST.json            # 445 files, each with a SHA-256 digest
    ├── 00_inventory/                 # one directory per numbered stage, 78 in all
    ├── ...
    ├── 99_composition_provenance/
    │   └── COMPOSITION_PROVENANCE.json
    └── source_data/                  # per-column derived data behind each reported value
        ├── MANIFEST.json
        ├── F1b_enrichment_reference.csv
        ├── F1c_permutation_null.csv
        ├── F2_enrichment_all_cells.csv
        ├── F3_budget_dependence.csv
        └── ...
```

## Release note on the text of these files

This repository is a snapshot of the working tree, with two textual changes applied to every file
before release.

The first concerns the records that fixed each stage's acceptance criteria. Those records are held
in the project archive and are not redistributed here, and the stages refer to them by the neutral
name used throughout this release, `preregistration/record-NN.md`. A stage that reads such a record
at runtime will not find it in a checkout of this repository alone.

The second concerns paths. Absolute filesystem roots were replaced by placeholders of the form
`/path/to/data`, so no local drive layout or account name is published. `config/paths.json` is the
single place where those placeholders are set.

Both changes alter bytes inside the released files. The `code_sha256_16` and input digests recorded
inside each artifact were computed over the working copies at the time each stage ran. They do not
recompute over the files as released. The digests in `results/FILE_MANIFEST.json` are of the
released files and do recompute. No measured value was touched. Every comma-separated and
tab-separated file is byte-identical to the run that produced it, and the only digits that changed
anywhere are those inside record file names and filesystem paths.

## Citation

Citation metadata is in `CITATION.cff`. The manuscript is under submission, so no journal, volume,
year of publication or digital object identifier is stated here. Please cite the repository and the
manuscript title until a published reference exists.

## License

See `LICENSE` for the terms under which this code and the derived results are released. The
third-party datasets listed under Data are not covered by that license and remain subject to the
terms of their own providers.

## Author

Khaled M. Elamin
