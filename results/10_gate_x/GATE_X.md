# Gate X — is the screen contrast an artefact? **FAIL**, on paralogue buffering

Run 2026-11-22. Criteria fixed by pre-registration record 9 **before any confounder file
was joined to the contrast**; thresholds in the `GATES` constant of
`code/10_gate_x.py`. Target: the calibrated, strictly entered contrast from Gate
X-double-prime — 2,460 genes, 546 shared lines, per-line Hart anchoring.

> **Era gap, declared:** DEMETER2 RNAi (2020) against DepMap CRISPR 24Q4 (2024).

## The design, and why R² is not a verdict here

Session 9 ruling 1. The contrast is `CRISPR − RNAi`, a linear function of two
effect magnitudes, so any confounder that moves either magnitude **will** predict
it. At Gate X-prime that degeneracy made the question empty. Here it does not,
because a confounder that moves the inputs is what a confounder *is*. What
changes is the verdict rule:

> not "does the confounder predict the contrast" — it will;
> but **"does the answer change when the confounder is removed?"**

So Gate X is judged by **adjustment stability**. Predictive R² is a diagnostic.

## Verdict: **FAIL**

| # | Criterion | FAIL at | Observed | Verdict |
|---|---|---|---|---|
| X-1 | confounder block predicting the contrast | — | R² 0.134 | DIAGNOSTIC |
| X-2 | copy-number adjustment stability | ρ < 0.80 or flips > 0.20 | **ρ 0.9994**, flips **0.5 %** | **PASS** |
| X-3 | proximity / arm bias | ρ ≥ 0.30 | **ρ 0.085** | **PASS** |
| X-4 | reagent multiplicity | \|ρ\| ≥ 0.30 | **−0.091** max | **PASS** |
| X-5 | paralogue covariate | ρ < 0.80 or class survival < 0.80 | ρ 0.904, **survival 46.6 %** | **FAIL** |
| X-6 | p53 subset agreement | ρ < 0.70 | **ρ 0.984** | **PASS** |

**The pre-registration record's advance predictions were mostly wrong, which is worth recording.**
M5 expected X-2 to fail and M4 expected it to fail on sign flips; copy number
barely moves the contrast at all. M3 expected X-3 to land in the 0.20–0.30 caution
band; it came in at 0.085. M9 expected X-6 to pass and was right. Nobody named
X-5.

## X-5, the failure, examined properly

`X5_SENSITIVITY.json`. The adjustment used three sequential smoothed
residualisations on Ensembl paralogue count, closest-paralogue identity and HGNC
gene-family size. Its median absolute shift was **0.282** — larger than the
equivalence margin's own width of 0.25 — so a reader could fairly object that the
FAIL reflects an aggressive adjustment rather than a confound. The objection
deserved a test, so it got one.

Under the **gentlest defensible** alternative, a single ordinary least squares fit
on all three covariates:

| | aggressive | gentle |
|---|---:|---:|
| median absolute shift | 0.282 | **0.094** |
| Spearman, before vs after | 0.904 | **0.964** |
| equivalence-class survival | 46.6 % | **76.8 %** |

**X-5 fails under both** — 76.8 % against a bar of 80 % — so the verdict is robust
in direction, though it is marginal under the conservative adjustment and that is
stated rather than smoothed over.

**And the underlying association is not marginal at all.** Genes with at least one
protein-coding paralogue have a median calibrated contrast of **0.608**; genes
without, **0.222** (1,554 against 906 genes, Mann–Whitney **p = 2.3 × 10⁻²⁰**).
The linear model's R² is only 0.037, so this is a modest-magnitude, highly
significant association — small per gene, decisive in aggregate.

**The direction is mechanistically coherent, which makes it worse rather than
better.** A positive calibrated contrast means CRISPR shows the *weaker* defect.
Paralogue buffering should attenuate a complete knockout more than a partial
knockdown, which produces exactly this sign. So the quantity this programme wanted
to read as a suppression requirement behaves, in part, like a paralogue-buffering
readout.

Pre-registration record 7 ruling 3 governs what may be said: at Gate X paralogue dosage
balance is a **confounder, without exception**. For the genes whose contrast
survives adjustment it may later be read as mechanism — written as *consistent
with*, never as *demonstrating*. It is never both for the same gene.

## X-4 was not applicable, and that is a finding rather than a gap

`guide_multitarget_mean` is **constant at 1.0** across all 2,433 genes with
guides. Every Avana sgRNA retained by DepMap's `UsedByChronos` filter maps to
exactly one gene, so the multi-target confounder is **removed at source** by their
own guide filtering. The rank correlation is undefined because the variable has no
variance, not because of a defect in this code. `guide_alignments_mean` does vary
(1.00 to 1.75) and correlates −0.091.

## The diagnostic that surprised us: expression, not copy number

Per-feature out-of-sample R² on the contrast: **expression 0.119**, paralogue
count 0.032, HGNC family size 0.011, and copy number nowhere near the top. The
whole block reaches only 0.134.

Copy number is the confounder this literature worries about most, and here it is
close to irrelevant to the *contrast* — consistent with it moving both screens in
the same direction, so that differencing cancels much of it. Bounded, honestly, by
the fact that only **423 of 546** shared lines carry a copy-number profile in 24Q4
(see `copy_number_coverage` in the verdict JSON); the adjusted and unadjusted
contrasts are therefore not computed on identical lines.

## Declared limitations, written in rather than omitted

1. **Seed-family abundance.** DEMETER2 models seed effects internally and ships
   `seed_dep_scores`, so the dominant seed confound is removed inside the source.
   A residual after the model's own correction is not interpretable alone, so seed
   family size is a diagnostic here and not a verdict.
2. **Mismatch tolerance.** No per-guide off-target measurement independent of the
   screen phenotype exists for Avana. Guide multiplicity is the proxy, labelled as
   a proxy — and, per X-4, it is constant.
3. **Assay format (the MELK concern).** Not a covariate but the cross-platform
   difference itself, already measured by the external calibration at a 2.68×
   dynamic-range ratio with 31 % of genes flipping sign. **Gate X cannot clear
   this.** Only a within-platform graded titration can, which is G8.
4. **p53 is mutation-based.** A damaging TP53 mutation is a proxy for pathway
   status, not a functional measurement. 372 damaging and 174 wild-type lines.
5. **Copy-number line coverage** of 423 of 546, as above.
6. One **asymmetry**: the CRISPR side is residualised on copy number per line and
   the RNAi side is not, because DEMETER2 scores are posterior means from a model
   carrying its own per-line terms and residualising them again would
   double-correct. The asymmetry bounds X-2.

## The pattern that has now appeared three times

| Perturbation | Rank order preserved | Class assignment preserved |
|---|---:|---:|
| external per-line calibration | ρ 0.847 | **31 % of genes change sign** |
| per-line copy-number adjustment | ρ 0.999 | 0.5 % change sign |
| paralogue-buffering adjustment | ρ 0.904–0.964 | **47–77 % of the class survives** |

**The two-point screen contrast is a robust ordering and an unidentifiable
classification.** Its rank order survives everything thrown at it; the threshold
at which a gene is called dosage-sensitive rather than threshold-requiring does
not survive calibration or paralogue adjustment. That conclusion is now supported
by three independent perturbations across Gates X-prime, X-double-prime and X, and
it is the programme's strongest methodological result.

## Consequences, binding

1. **Gate X FAILS, so S\* may not be named.** The sentence pre-registration record 9
   pre-wrote for a pass does not apply and must not be used.
2. **The three-state output stays withdrawn.** The equivalence class is not a
   biological category; under paralogue adjustment between a quarter and a half of
   its membership changes.
3. **The ordering may be reported.** A ranked inventory of screen discordance,
   calibrated, strictly entered, surviving precision, shrinkage, copy number,
   proximity, reagent multiplicity and p53 status, with paralogue buffering named
   as an unresolved confounder of the class boundary.
4. **For paralogue-free genes the confound does not apply.** 906 of 2,460 genes
   have no protein-coding paralogue, and they are the defensible subset for any
   later mechanistic reading — stated as a subset, not as a result.
5. **G8 is the only route to S\*.** Five proxy routes have now closed on
   measurement: the two-point contrast on circularity, guide efficacy on
   dimensionality, Perturb-seq on coverage, the inventory's classes on content,
   and now the classification on paralogue buffering and assay format.
