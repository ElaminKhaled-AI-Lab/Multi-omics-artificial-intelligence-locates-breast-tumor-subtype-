# Consensus human mRNA half-life table — stage 38_halflife

Artifact digest: `048140cc04682263`   code `d64356c1feb8a3cd` (copy beside it)

The half-life axis of stage 37's pre-registration, and nothing else. No correlation
against the admission z is computed here, there is no depth axis in this artifact,
and nothing in it may be differenced against a required suppression depth.

## Source, verified at its own sites

Agarwal V, Kelley DR. *The genetic and biochemical determinants of mRNA degradation
rates in mammals.* Genome Biology 2022;23:245. DOI 10.1186/s13059-022-02811-x,
PMID 36419176, PMC9684954. 16 human studies, **54** human samples, 10 cell types,
5 measurement procedures; **39** samples after the authors excluded the one
outlier study (`Gejman`), which this stage also drops.

| file | what it is | md5 |
|---|---|---|
| `source/all_HLs_human.txt.gz` | sparse MEASURED matrix, 19,503 genes × 54 samples, NA where unmeasured (Additional file 2: Table S1) | `01b138b631aebef4dc84e2f00cfcd9b1` |
| `source/all_HLs_human_PC1.txt` | the authors' consensus, PC1 of the imputed, quantile-normalised matrix, 13,921 genes (Additional file 3: Table S2) | `31afb0db4a9c16937f761e3fe9f0b056` |

## Three gates, each able to fire, and each checked before anything was written

| gate | what it checks | verdict |
|---|---|---|
| G38-3 | both source files' md5, sha256 and byte count against the digests recorded in the code | PASS |
| G38-4 | every one of the 54 sample columns maps to a declared measurement method and none is an RNAi method — stage 37's **F5**, asserted in code | PASS: 4sU, 4sU (Long-TUC-seq), 4sU (SLAM-seq), ActD, 4sU (TT-seq), 4sU (TimeLapse-seq), 4sU, ActD, alpha-Amanitin, ActD, BrU (BRIC-seq), BrU+4sU (Dyrec-seq) |
| G38-5 | the five samples released as degradation **rates** correlate negatively with the reference sample and every other sample positively | PASS |

## Two consensus definitions, and the choice is not made here

| definition | field | unit | genes | imputation |
|---|---|---|---:|---|
| the authors' published consensus | `consensus_pc1_published` | dimensionless PC1, larger = longer-lived | 13921 | cells inside a retained gene's row were PCA-imputed; no gene under 10 measured samples is present |
| imputation-free | `consensus_median_z` | dimensionless median of per-sample z over MEASURED samples | 12644 | none at any step |

They agree at Spearman **ρ = 0.9743** on 12644 shared genes — close, but not the same
ordering, and the pre-registered estimand is a rank correlation. **Which one stage
40 reads is a DECISION_LOG entry, not a default chosen inside an acquisition.**

## Harmonisation to the project's namespace

Primary key is the Ensembl gene id → HGNC approved symbol; the source gene name is
a fallback only where it is itself approved, or resolves through a unique HGNC
alias or previous symbol. Symbols claimed by more than one source row carry **no
value** (15 of them): averaging two source rows into one symbol would
invent a measurement. The DEMETER2 screen names 629 admitted-or-other genes by a
symbol HGNC has since retired, so both sides are canonicalised before the join;
without that, 11 admitted genes would have been recorded as unmeasured when a
measurement exists.

Source rows: 19503. Symbols resolved one-to-one: 19455.

## Coverage against the admission states, three-state and honest

| admission state | genes | consensus value | measured, no consensus | not measured |
|---|---:|---:|---:|---:|
| admitted | 1345 | 1209 | 70 | 66 |
| not_admitted | 14497 | 10205 | 2205 | 2087 |
| not_resolved_at_this_reagent_depth | 1181 | 929 | 140 | 112 |
| information_insufficient | 286 | 0 | 0 | 286 |

*measured, no consensus* means the gene was measured in fewer than 10 samples:
there is no consensus value for it and **no imputed substitute**. *not measured*
means no sample measured it, or no one-to-one symbol could be resolved — NO VALUE
either way. All 286 information-insufficient genes are DEMETER2 multi-symbol
groups (e.g. `GTF2IP4&GTF2IP1`), which have no single gene identifier to join on.

**Stage 37 F3 floor:** 11414 of 15842 resolvable admission genes carry a consensus
half-life, against a floor of 500. The floor is cleared: **True**. That is a
count, not a verdict on the estimand, which this stage does not compute.

## What this stage does NOT deliver

**No half-life in hours.** Both consensus definitions are dimensionless rank
scores, and the per-sample columns are log-transformed with two different
pseudocounts across five methods and ten cell types. Stage 41's reachability
ceiling needs `k_deg = ln2 / t_half` in hours, so **stage 41 stays blocked** on an
hours-scale source. Turning a rank score into hours would be an invention, and
stage 37's estimand needs only the rank.
