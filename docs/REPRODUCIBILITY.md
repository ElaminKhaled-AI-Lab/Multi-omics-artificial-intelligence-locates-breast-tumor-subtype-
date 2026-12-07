# Reproducibility and provenance

This repository is built for auditing numbers, not for re-running them. The distinction is
deliberate, and the limits are stated plainly below.

## The artifact contract

Every number in the paper is produced by a numbered stage script that writes a JSON artifact. The
artifact carries its own code digest, the digest of every input the stage read, a constants block
holding every threshold, and an explicit statement of what the stage does not establish. Artifacts
are immutable. A correction is a new run, and superseded runs stay on disk with a pointer to their
replacement.

In practice an artifact names the stage, its title, the generation timestamp in UTC, the code file
and a truncated sha256 of that file. It also names the pre-registration record that authorized the
run, the declared bar quoted verbatim, the pre-registered constants, the control results, and the
verdict against that bar. Stage 56, the matched-budget comparison, is a representative example: its
`MATCHED_BUDGET.json` carries `declared_bar_verbatim`, `prereg_constants`,
`what_this_stage_does_NOT_establish` and `verdict_against_the_declared_bar` alongside the
measurements.

`results/FILE_MANIFEST.json` lists 445 released files, each with its byte count and its full
sha256.

## Digests, and the two that cover a prefix

Digests are sha256, recorded in the artifact beside the file they identify, and several are kept
truncated to sixteen hexadecimal characters. Two of them cover a prefix of the file rather than the
whole of it, and both say so where they are written.

The inventory stage digests only the first four mebibytes of each file. Its helper reads with a cap
of `1 << 22` bytes and keeps the first sixteen hexadecimal characters of the result. On a 5.4 GB
methylation matrix this identifies the file for provenance without a full read on every rerun. It
is not a checksum of the file's contents.

The external-cohort preparation stage does the same with a 64 MiB cap, and records why: the
expression matrix is 689 MB and the copy-number matrix 106 MB. The two small files it reads are
covered in full.

One input is pinned by a digest of the whole file. The PanCanAtlas subtype table's md5,
`b1d07433e6009878ef2d3a14526535cb`, is asserted in code before any model is fitted.

## Environments, and what is not recorded

Analyses were run in Python with scikit-learn. One stage's environment is recorded in full: the
per-fold subtype analysis, run on 26 November 2026, used Python 3.12.0, numpy 2.5.2, scipy 1.17.1
and scikit-learn 1.8.0.

No requirements file, lock file or environment export exists for the other stages. The versions
under which they ran are not recorded.

This means the repository does not support an exact re-run. Reinstalling from these documents
cannot reconstruct the interpreter and library versions that produced most of the artifacts, so a
fresh run is not guaranteed to match a stored digit. Where exact reproduction was checked inside
the recorded environment it held: three stages refuse to write unless the values already on record
reproduce first, and they wrote.

What the repository does support is reading the work. Every threshold is in a constants block
before the measurement that uses it. Every verdict is stated against the bar it was judged on,
with that bar quoted as it was pre-registered. Every derived number carries the stage that
produced it, the code digest of that stage, and the digests of the inputs it read. Where a stage
withholds a conclusion, the artifact says so in its own field rather than leaving the omission to
be inferred.

## What is held fixed

The estimator is one L2-penalized multinomial logistic regression, implemented in scikit-learn and
held fixed across every arm. The penalty is L2 with C = 0.1, the solver is lbfgs, `max_iter` is
20,000, `tol` is 1e-6, and the random state is fixed. It is the instrument of the study rather than
its subject. No comparison between arms rests on a choice of model class, because the class is
identical on both sides. The absolute accuracies, and the model-class gates, are properties of this
estimator.

Resampling seeds are fixed in code. Stage 01 writes the cross-validation splits to disk before any
matrix is touched, and it computes no scaling, centering, imputation or feature-selection
statistic. Leakage is constrained by the order of operations rather than by discipline.

One deviation is declared. In the primary runs the label-free variance prefilter is computed once
over the whole cohort, so it sees every patient's features although it reads no label. Stage 81
recomputes it inside each training fold and reports what moves.

## Stages that refuse to write

Several stages are built to stop rather than emit a plausible number.

The per-fold subtype stage recomputes each arm's pooled value by the same route and writes nothing
unless every arm reproduces the published number to four decimals. If the replication has drifted,
through a different prefilter, fold vector or label, the stage stops.

The matched-budget stage scans its own report for forbidden tokens and exits without writing if one
is present, so a claim the pre-registration excluded cannot reach a report by accident.

The duplex design stage declares its exit codes in its own header, and each gate must be able to
fire.

| Code | Fires when |
|---|---|
| 2 | the root marker is absent, or a required input is missing |
| 3 | the output already exists |
| 4 | the requested gene set is not the pre-registered one |
| 5 | no protein-coding isoform translates to the reviewed reference sequence |
| 6 | a full-length match to another protein-coding gene is found |
| 7 | the output record carries a forbidden field name |

## Source data

The per-column derived values behind the paper's quantitative claims are exported as
comma-separated files, 51 of them in `results/source_data_v8/`, with a `MANIFEST.json` recording
the rule they were written under. Every value resolves an explicit field path into the named
artifact. A path that cannot be resolved raises. A numeric column that is zero in every row is
refused unless the column is named in that file's `may_be_zero` list. The manifest for that export
records no unresolved field paths. The export stage's own script is not part of this release.

## References

Every reference in the paper was retrieved at its record before it was cited, and the retrieval
route of each is recorded. That library belongs to the manuscript rather than to the pipeline, and
is not part of this release.

## How to run one stage

Stages are run from the project root, one at a time, with `python3` and the script's path under
`code/`. The root must hold the marker file `PROJECT2_ROOT` beside `code/` and `results/`. A stage
that cannot find the marker exits rather than guessing where it is.

Each script states its own invocation in its header. Three real examples:

```
python3 code/00_inventory_gate.py [--config config/paths.json]
python3 code/01_harmonise.py [--config config/paths.json] [--folds 5]
python3 code/80_metabric_prepare.py
```

Most stages take no arguments and resolve every path through `config/paths.json`. Stages that
consume a named artifact take it positionally, for example:

```
python3 code/43t_match_split.py <DUPLEX_ARM0.json>
```

Outputs are written under `results/<stage>/` and are immutable. A stage whose output directory
already holds its artifact exits instead of overwriting it, so re-running a completed stage is
safe and produces nothing. To correct a result, run a new stage and record the pointer from the
superseded artifact to its replacement.
