# Stage index

Every script in `code/` appears below exactly once, grouped by what it does rather than by its
number, with the directory under `results/` that it writes. A dash in the last column means the
stage writes no shipped directory of its own. It either prints its verdict and exits, or writes
beside an artifact another stage produced. The numbering records the order the stages were run, so gaps exist where a
stage was superseded by a later run, or belongs to work that is not part of this release.

A letter suffix marks a run that followed its numbered stage without replacing it. In most cases
the suffixed run is additive, and where it corrects something the earlier verdict stays on disk.

## Cohort, layers, labels and harmonization

These stages fix what the rest of the release is computed on: which patients enter, which layers
they carry, and where the subtype and receptor labels come from. The cohort is the intersection of
six molecular layers, and an intersection is a selection. The availability patterns and the
composition of the selected set against its base are measured rather than assumed. The subtype
label file that circulated in this project had no download record, so its provenance was
established before it was used as an endpoint.

| script | what it does | artifact directory |
| --- | --- | --- |
| `00_inventory_gate.py` | Counts complete-case patients per layer and returns a pass or fail on five feasibility questions | `results/00_inventory` |
| `01_harmonise.py` | Freezes the cohort, annotates batch and purity, writes the folds, and builds the two added layers | `results/01_harmonise` |
| `35_availability_patterns.py` | Writes the six-layer availability matrix and its intersection patterns against a named base set | `results/35_availability` |
| `17_g5_label_verification.py` | Tests whether the undocumented subtype label file is fit for purpose, on marker direction | `results/17_g5_label` |
| `17b_g5_omnibus.py` | Diagnoses the one marker that failed stage 17's composite criterion, without reopening it | `results/17_g5_label` |
| `19_g5_identity_test.py` | Asks whether that label file is identical to the PanCanAtlas subtype table | `results/19_g5_identity` |
| `19b_g5_restriction_search.py` | Finds the rule that reduces the PanCanAtlas primary-tumor set to the label file | `results/19_g5_identity` |
| `68_receptor_label_and_composition.py` | Builds the three-marker receptor label and the pathologist composition vector | `results/68_receptor_label` |
| `68b_reachability_corrigendum.py` | Reruns the composition test's reachability control properly, and states the multiplicity | `results/68b_reachability_corrigendum` |
| `83_receptor_interval.py` | Replaces the one-sided triple-negative count with a two-sided interval over resolvable calls | `results/83_receptor_interval` |

## The feature budget and layer composition

This is the study the manuscript reports. A fixed total feature budget is allocated across the six
layers under three rules. The composition of the selected set is measured against a label-permuted
null. The selection statistic and the endpoint are each replaced in turn, while the cohort, folds,
prefilter, budget and estimator stay fixed. The estimator is one L2-penalized multinomial logistic
regression, held constant across every arm, so a difference between arms is a difference of design.
Several stages here do nothing but rejudge numbers already on record against the right spread, and
two of them reversed what the record said.

| script | what it does | artifact directory |
| --- | --- | --- |
| `32_protocol_cost.py` | Scores the same arms under random ungrouped and site-grouped resampling to price the stricter protocol | `results/32_protocol_cost` |
| `53_deletion_control_fiveclass.py` | Deletes the top label-associated expression columns in fold and remeasures five-class accuracy | `results/53_deletion_control_fiveclass` |
| `54_endpoint_admissibility_overlap.py` | Compares the endpoint's expression features with the interference-admissible gene set, with intervals | `results/54_endpoint_admissibility_overlap` |
| `55_layer_ablation_fiveclass.py` | Runs per-layer and leave-one-layer-out arms to ask whether the concatenation deficit is attributable | `results/55_layer_ablation_fiveclass` |
| `55b_permutation_efficacy.py` | Measures whether permuting the added columns destroys their association with the label | `results/55b_permutation_efficacy` |
| `56_matched_budget.py` | Compares the three allocation arms at matched total budgets, behind two fixtures that can fail | `results/56_matched_budget` |
| `62e_c56_3_timing_probe.py` | Times one random allocation so the draw count can be fixed before the control runs | `results/62e_c56_3_timing_probe` |
| `63_c56_3_random_allocation.py` | Draws the pre-registered random allocations of a 500-column budget, one partition per process | `results/63_c56_3_random_allocation` |
| `63r_c56_3_reduce.py` | Assembles the partition partials and adjudicates the random-allocation reference distribution | `results/63_c56_3_random_allocation` |
| `64_paired_readjudication.py` | Rejudges the allocation contrasts on the standard deviation of their own paired difference | `results/64_paired_readjudication` |
| `72_oracle_bound.py` | Computes the leaky and within-budget oracle gains from stage 56's stored per-draw accuracies | `results/72_oracle_bound` |
| `73_ablation_paired.py` | Rejudges each ablation effect as a paired difference, with its own spread and interval | `results/73_ablation_paired` |
| `81_fold_internal_filter.py` | Moves the label-free variance filter inside the training fold with one flag, and compares | `results/81_fold_internal_filter` |
| `82_allocation_without_transcriptome.py` | Measures the allocation span once expression, the layer the label came from, is removed | `results/82_allocation_no_expression` |
| `99_composition_provenance.py` | Changes the ranking statistic and the endpoint one at a time, against a label-permuted null | `results/99_composition_provenance` |

## Endpoint gates on subtype and survival

Before any complexity was licensed, the project asked whether a simple model class fails on the
endpoints available. It does not fail on the subtype endpoint, and that endpoint turned out to be
partly definitional, since the subtype call is an expression classifier's output. Overall survival
is recorded in clinical follow-up and is computed from no molecular layer. The question was put
again there, with the bar read at run time from a separately computed null rather than typed into
the gate.

| script | what it does | artifact directory |
| --- | --- | --- |
| `18_gate_c.py` | Fits simple baselines on the subtype endpoints and asks whether the simple approach fails | `results/18_gate_c` |
| `18b_gate_c_e2_leak_diagnosis.py` | Diagnoses why the permuted-label control fired on one of stage 18's endpoints | `results/18_gate_c` |
| `20_gate_c_amended.py` | Reruns the model-class gate on the one admissible endpoint; this is the run of record | `results/20_gate_c_amended` |
| `21_cc1_admissibility.py` | Audits whether that gate's leading criterion could have returned the other answer | `results/21_cc1_admissibility` |
| `21b_coherent_axis_control.py` | Adds a learnable feature-derived label, because the first control's direction was not recoverable | `results/21_cc1_admissibility` |
| `22_gate_cs_power.py` | Builds the no-signal concordance null at two selection widths, and fixes no criterion | `results/22_gate_cs_power` |
| `22b_fixed_width_null.py` | Adds the third width, where covariates are not selected from five thousand candidates | `results/22c_gate_cs_power_corrected` |
| `22c_gate_cs_power_corrected.py` | Recomputes the survival nulls after the optimizer fix, again fixing no criterion | `results/22c_gate_cs_power_corrected` |
| `22d_concat_nulls_fixed.py` | Recomputes the concatenation nulls with the fixed optimizer at the two reported widths | `results/22c_gate_cs_power_corrected` |
| `23_gate_cs.py` | Runs the model-class gate on overall survival, reading its bar from the null artifact | `results/23_gate_cs` |
| `23b_gate_cs_report.py` | Renders the survival gate's verdict artifact as a readable report; it reads only | `results/23_gate_cs` |
| `34_survival_bootstrap.py` | Bootstraps each survival arm's concordance by patient and by site; five of the six arms above their bar have intervals containing it, so only clinical stage with age clears its null | `results/34_survival_bootstrap` |

## Classification reporting

An accuracy on its own cannot be read. These two stages recover the quantities the manuscript needs
beside it: the class distribution and the no-information rate, per-class precision and recall,
discrimination, calibration, the confusion matrix, and accuracy within clinical strata. Both run on
the frozen folds and change nothing about the pipeline, and both refuse to write unless the
accuracies already on record reproduce first. Unlike the gates above, these metrics are
exploratory: they were specified after the accuracies were on record, and no bar was fixed for
them in advance.

| script | what it does | artifact directory |
| --- | --- | --- |
| `36_per_fold_subtype.py` | Scores each held-out site separately beside the pooled value, which is not their mean | `results/36_per_fold` |
| `97_classifier_reporting.py` | Recovers the no-information rate, per-class metrics, calibration and subgroup accuracies | `results/97_reporting` |

## The independent cohort

The allocation comparison was taken to a second cohort, METABRIC through cBioPortal. That cohort
carries three of the six layers and shares no patient identifier with the primary cohort. Two bars
were pre-registered before any model was fitted, and both returned FAIL. The allocation span cleared
the noise floor at one of the four budgets rather than the three required. At the largest budget the
concatenation deficit reversed sign. The release reports that plainly, and the stages below are the
ones that produced it.

| script | what it does | artifact directory |
| --- | --- | --- |
| `80_metabric_prepare.py` | Prepares the external three-layer cohort and checks that no patient identifier is shared | `results/80_metabric_external` |
| `80b_metabric_allocation.py` | Fits the three allocation arms on that cohort, one chunk of cells per process | `results/80_metabric_external` |
| `80r_metabric_reduce.py` | Reduces the chunks and judges both pre-registered bars, which both return FAIL | `results/80_metabric_external` |

## Criterion power and program audit

A criterion that can only return one answer is not a criterion. These three stages exist because
several earlier criteria were found to have that defect. One measures whether a stated criterion has
power before the gate using it is built. One rechecks every earlier gate mechanically. One supplies
the null for an adjustment-stability statistic that two consequential verdicts rested on. That null
gave the statistic real power, so both of those verdicts stand.

| script | what it does | artifact directory |
| --- | --- | --- |
| `24_xe_criterion_control.py` | Measures whether the next gate's stated criterion has power, before that gate is built | `results/24_xe_criterion_control` |
| `26_programme_audit.py` | Rechecks every earlier gate's criteria mechanically and flags those needing a human read | `results/26_programme_audit` |
| `27_adjustment_stability_control.py` | Builds the missing null for the adjustment-stability statistic two verdicts rest on | `results/27_adjustment_stability_control` |

## Prior-art census

Any statement resting on an absence of prior art is bounded by the reach of the routes that
searched. The retrieval protocol itself is measured against planted positive controls and a decoy
claim. The first census passed its specificity control only because the engine returned nothing at
all, which is not specificity. The protocol was amended on the record and rerun. Findings from the
pre-amendment protocol are void and are not cited anywhere in the release.

| script | what it does | artifact directory |
| --- | --- | --- |
| `29_g6_census.py` | Runs the first prior-art census under a protocol whose retrieval power is measured | `results/29_g6_census` |
| `29b_g6_yield_matched.py` | Shows the specificity control returned nothing because the queries returned nothing | `results/29_g6_census` |
| `29c_g6_neighbourhood.py` | Adds a neighborhood census, after the claim-level queries retrieved off-topic records | `results/29_g6_census` |
| `29d_g6_verdict.py` | Renders the first census report from the three executed runs and the adjudication | `results/29_g6_census` |
| `62_g6_census_amended.py` | Runs the amended census for the allocation claim set; it recovered one of three controls | `results/62_g6_census_amended` |
| `62b_g6_census_amended_run2.py` | Reruns it after a recorded protocol amendment, voiding the pre-amendment zeros | `results/62_g6_census_amended` |
| `62c_g6_verdict.py` | Adjudicates the retrieved records by reading them, and writes the amended census report | `results/62_g6_census_amended` |
| `62d_g6_arxiv_route_power.py` | Measures the new routes' recall separately, with a control retrievable outside the main index | `results/62_g6_census_amended` |
| `86_census_route_extension.py` | Extends the census to one further route and records which indexes stay out of reach | `results/86_census_route_extension` |

## The suppression requirement and the knockdown axes

A second line of work asked how far a transcript must be suppressed before a growth phenotype
appears, using published graded-knockdown corpora and public dependency data. Nothing here was
assayed. The half-maximal estimator normalizes the level inside each gene's own series. That lets a
series with no growth defect bracket its own halved noise floor. The estimator therefore carries a
guard, and the guard carries a certification stage. The guard is not certified: it holds a
false-emission rate below 0.05 only to a noise scale of 0.0742, against the 0.14513 the corpus
permits.

| script | what it does | artifact directory |
| --- | --- | --- |
| `02_s_star_pilot.py` | Fits each gene's growth phenotype against knockdown strength and reads off the half-maximal point | `results/02_s_star_pilot` |
| `04_gate_d.py` | Asks in three parts whether a suppression requirement is estimable from what the project holds | `results/04_gate_d` |
| `05_perturbseq_axis.py` | Builds the graded knockdown axis from targeted-gene expression against the published phenotype | `results/05_perturbseq_axis` |
| `06_gate_d2.py` | Rechecks estimability on a second dependency modality, under mapping and overlap thresholds | `results/06_gate_d2` |
| `08_pseudobulk_and_hmr.py` | Reruns those criteria with a pooled estimator, and derives the half-maximal residual | `results/08_pseudobulk_and_hmr` |
| `12_truth_check_both_axes.py` | Compares both knockdown axes with the measured truth, descriptively and against no threshold | `results/12_truth_check` |
| `66_hmr_noise_floor_guard.py` | Measures the estimator's signal-free emission rate at five noise scales on a five-point series | `results/66_hmr_noise_floor_guard` |
| `66b_hmr_noise_floor_guard.py` | Extends the guard to a series-length grid and recalibrates against the recorded band | `results/66b_hmr_noise_floor_guard` |
| `66c_hmr_noise_floor_guard.py` | Adds the scale-invariance and monotonicity fixtures that make series length the explanation | `results/66c_hmr_noise_floor_guard` |
| `85_guard_certification.py` | Finds the largest phenotype noise at which the guard holds, and compares the available bound | `results/85_guard_certification` |
| `30_baseline_falsifier3.py` | Tests whether published dosage-sensitivity scores track the measured threshold as well | `results/30_baseline_falsifier3` |
| `30b_falsifier3_multiplicity.py` | Rejudges those five predictors under multiplicity, since the one-at-a-time rule fires too often | `results/30_baseline_falsifier3` |

## The screen-contrast gates

The contrast between two dependency screens was the project's candidate proxy for a suppression
requirement. These gates asked whether it is biology or an artifact of how the screens were done.
Because the contrast is a linear function of two effect magnitudes, predictive fit cannot settle it.
The verdicts turn on how far the gene-level answer moves when each confounder is removed. The gates
failed on paralogue buffering and on calibration, those verdicts stand, and nothing downstream
treats the contrast as settled.

| script | what it does | artifact directory |
| --- | --- | --- |
| `07_gate_x_prime.py` | Asks whether the two-screen contrast is biology or a measure of each screen's precision | `results/07_gate_x_prime` |
| `09_gate_x_double_prime.py` | Puts the circularity question in a well-posed form on the externally calibrated contrast | `results/09_gate_x_double_prime` |
| `09b_calibration_effect.py` | Isolates the size and direction of the external calibration on the same genes and lines | `results/09_gate_x_double_prime` |
| `10_gate_x.py` | Joins confounders to the calibrated contrast and judges adjustment stability, not fit | `results/10_gate_x` |
| `11_gate_x_restricted.py` | Reruns that gate on a pre-specified scope restriction; it repairs nothing and the failure stands | `results/11_gate_x_restricted` |
| `13_gate_x_calibration.py` | Asks whether the gene-level classification survives legitimate variation in the calibration | `results/13_gate_x_calibration` |
| `14_calibration_identity_audit.py` | Diagnoses whether that gate's criteria were falsifiable at all; a diagnostic, not a gate | `results/14_calibration_audit` |
| `15_gate_xc2_and_xp.py` | Runs the repaired calibration gate and the pan-lethality confounder the prior art named | `results/15_gate_xc2_xp` |
| `16_entry_route_diagnostic.py` | Tests whether the entry rule, not saturation, produces the pattern across dependency classes | `results/16_entry_route` |
| `25_gate_xe.py` | Asks whether the contrast carries gene-level information when entry cannot see either screen | `results/25_gate_xe` |

## Transcript turnover and the admission instrument

Whether a gene can be shown to respond to RNA interference at all is a detectability question, and
detectability may track how fast the transcript turns over. The estimand was written down and
committed before the half-life table was acquired, and the admission score was built before either
was joined to the other. The instrument reports a genuine "cannot tell" state rather than forcing
every gene into admitted or refused.

| script | what it does | artifact directory |
| --- | --- | --- |
| `37_prereg_turnover.py` | Writes the turnover estimand's pre-registration before any half-life value is read | `results/37_prereg_turnover` |
| `38_halflife.py` | Acquires and harmonizes the consensus human transcript half-life table that estimand needs | `results/38_halflife` |
| `39_admission_instrument.py` | Builds the per-gene interference-detectability score against a line- and stratum-matched band | `results/39_admission` |
| `40_turnover_estimand.py` | Computes the pre-registered rank correlation between half-life and admission, within strata | `results/40_turnover_estimand` |
| `40b_turnover_estimand.py` | Reruns the same estimand with one fixture assertion corrected | `results/40b_turnover_estimand` |

## Cell-line context, reagent design and delivery specification

The last line specifies what a future laboratory study would need, and specifies only that. No
reagent was synthesized, transfected or tested, and no stage here shows uptake, knockdown or cell
death. The duplex designs are filter stacks that emit per-rule pass and fail, never an aggregate
potency value, and the pre-registered stack admitted zero sites. That FAIL stands as the
pre-registered outcome. It is not a measurement of the design space: stage 43s found the binding
rule was the specificity rule applied to the target's own duplicate annotation. The zero does not
show the chemistry forbids a design. The sequence screens are ungapped Hamming screens, so no
duplex in this release is described as specificity-screened; stage 84 counts what such a rule
cannot see.

| script | what it does | artifact directory |
| --- | --- | --- |
| `03_cellline_m11.py` | Checks the candidate line's identity, lineage and dependency context from DepMap alone | `results/03_cellline` |
| `67_hcc1937_feasibility.py` | Looks up each admitted gene's expression and dependency in that line, for one objective only | `results/67_hcc1937_feasibility` |
| `43_duplex_design.py` | Designs calibration duplexes under two filter stacks; the pre-registered stack admitted no site | `results/43_duplex_arm0`, and the amended stacks `_a1` to `_a5` |
| `43s_binding_constraint.py` | Identifies which rule actually binds, by relaxing one rule at a time | `results/43_binding_constraint` |
| `43t_match_split.py` | Splits each duplex's non-coding matches into perfect complements and partial matches | `results/43_duplex_arm0_a5` |
| `43u_prereg_attrition.py` | Rederives the pre-registered stack's per-rule attrition so its counts are reproducible here | `results/43_duplex_arm0` |
| `43v_verify_duplexes.py` | Rederives every sequence-level claim from the reference FASTA without importing the designer | - |
| `43w_coverage_profile.py` | Measures, per window, how many of a gene's protein-coding isoforms contain that window | `results/43_coverage_profile` |
| `43x_duplex_order_sheet.py` | Renders a duplex artifact as a synthesis order sheet | `results/43_duplex_arm0_a3`, `_a4`, `_a5` |
| `43y_stage43_index.py` | Regenerates the index of every stage 43 artifact on disk, so it cannot drift from them | `results/43_INDEX.md` |
| `43z_biotype_control.py` | Tests the biotype rule on a known member of each class it claims to separate | - |
| `48_absent_target_control.py` | Chooses the absent-target control gene by annotation rules fixed in advance, then designs | `results/48_absent_target_control` |
| `65_mismatch_specificity_screen.py` | Counts transcriptome sites within three mismatches of each site, against a within-gene background | `results/65_mismatch_specificity` |
| `65v_verify_screen.py` | Rederives that screen with its own parser and plain string search, importing nothing from it | `results/65v_verify_screen` |
| `84_gapped_blind_spot.py` | Counts sites reachable only with one insertion or deletion, which an ungapped rule cannot see | `results/84_gapped_blind_spot` |
| `69_delivery_specification.py` | Records why no delivery model can be fitted, and specifies the in vitro titration grid instead | `results/69_delivery_specification` |

## Shared libraries and runners

Three modules hold machinery that more than one stage needs, and they exist so that a gate and its
controls cannot drift apart. Where a stage tests a change to a pipeline, the change is a flag inside
the shared function rather than a second copy of the pipeline. A difference between two conditions
therefore cannot be a difference of implementation. The shell driver exists because two long jobs
exceed the time limit of the environment the stages were otherwise run from.

| script | what it does | artifact directory |
| --- | --- | --- |
| `budgetlib.py` | The budget and allocation pipeline written once, with the thing under test as a flag | - |
| `coxlib.py` | One copy of the survival estimators, so the gate and its nulls cannot drift apart | - |
| `screenlib.py` | One copy of the screen-contrast loader and calibration, checked against published numbers | - |
| `run_c56_3_and_screen.sh` | Launches the control's 21 partitions and the specificity screen, then reduces the partials | `results/63_c56_3_random_allocation`, `results/65_mismatch_specificity` |
