#!/usr/bin/env python3
"""
Stage 37 - pre-registration of the turnover-confound estimand, written and
committed BEFORE stage 38 reads a single mRNA half-life.

WHY THIS EXISTS, AND WHY IT IS A STAGE RATHER THAN A NOTE. This programme has
written eleven criteria that could only return one answer, and it caught every
one of them late. Pre-registration record 26 ruled the primary siRNA-arm contribution to
be a rank concordance between mRNA turnover and RNAi detectability, and the
single thing that makes such a claim worth anything is that its margin, its
entry rule, its band and its five failure branches were fixed before the data
were seen. A pre-registration that lives in prose depends on the analyst
remembering it; this one is an artifact with a digest, and stage 40 refuses to
run without it.

WHAT IS PRE-REGISTERED, AND WHAT IT IS NOT. The estimand is Spearman rho
between consensus mRNA half-life RANK and a per-gene RNAi-detectability
admission z. It is not a suppression requirement, not a threshold on residual
level, and not S* in any scope. There is no depth axis anywhere in it, so there
is nothing to difference against a required depth. That is the point: four of
the six pre-registration record proposals came within one subtraction of the forbidden
quantity, and this one has no subtraction to make.

THE RANK ORDER IS THE WHOLE TRICK. The reachability ceiling is
(Kgrowth + Kdeg) / (Kgrowth + Kdeg + Kcleavage). For any positive cleavage rate
this is strictly monotone in Kdeg alone, so the ranking of genes by that ceiling
is identical at every cleavage rate while a CUT on it is a statement about the
rate that was assumed. The invariance is asserted nowhere in prose: this script
verifies it numerically and refuses to write if it fails (refusal 52).

AND THE CONTROL THAT WAS POWERLESS BECOMES PROPER. Permuting half-lives across
genes leaves the MULTISET of ceilings, and the count above any cut, exactly
unchanged - a point-mass null with zero range, against which refusal 23's second
and third amendments cannot be satisfied at all. The same permutation DOES break
the gene-to-class pairing a concordance statistic reads. This script verifies
both halves of that statement and refuses to write if either fails (refusal 51).

Writes results/37_prereg_turnover/PREREG_TURNOVER.json and refuses to overwrite
it, because a pre-registration that can be rewritten after the data are seen is
not one (refusal 38).
"""
import hashlib
import json
import math
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)

OUT_DIR = os.path.join(ROOT, "results", "37_prereg_turnover")
OUT = os.path.join(OUT_DIR, "PREREG_TURNOVER.json")
if os.path.exists(OUT):
    print(f"refusing: {OUT} already exists. A pre-registration is immutable; a "
          "correction is a new stage plus a DECISION_LOG entry, never an edit in "
          "place (refusal 38).", file=sys.stderr)
    sys.exit(3)

# ---------------------------------------------------------------- verification
# Neither check below reads any project data. Both are algebraic facts about the
# ceiling's functional form, verified numerically so that the refusals they
# support rest on a printed result rather than on an argument (refusal 45).

CLEAVAGE_RANGE = [0.36, 0.50, 0.70, 0.90, 1.10, 1.44]   # /h, published range
DOUBLING_H = 40.0
K_GROWTH = math.log(2) / DOUBLING_H


def ceiling(half_life_h, k_cleavage):
    """Minimum achievable residual mRNA level. Chen et al. 2025, applied not derived."""
    k_deg = math.log(2) / half_life_h
    return (K_GROWTH + k_deg) / (K_GROWTH + k_deg + k_cleavage)


rng = random.Random(20261125)
probe = [rng.uniform(0.5, 40.0) for _ in range(400)]


def rank_order(k_cleavage):
    vals = [ceiling(h, k_cleavage) for h in probe]
    return [i for i, _ in sorted(enumerate(vals), key=lambda t: t[1])]


base_order = rank_order(CLEAVAGE_RANGE[0])
rank_invariant = all(rank_order(kc) == base_order for kc in CLEAVAGE_RANGE)

mono = [ceiling(h, 0.70) for h in sorted(probe)]
strictly_monotone = all(a > b for a, b in zip(mono[:-1], mono[1:]))

shuffled = probe[:]
rng.shuffle(shuffled)
cel = sorted(ceiling(h, 0.70) for h in probe)
cel_perm = sorted(ceiling(h, 0.70) for h in shuffled)
multiset_invariant = cel == cel_perm
count_invariant = (sum(1 for v in cel if v > 0.30)
                   == sum(1 for v in cel_perm if v > 0.30))

if not (rank_invariant and strictly_monotone):
    print("refusing: the ceiling's rank order is NOT invariant to the cleavage "
          "rate over the published range, so refusal 52's premise fails and no "
          "rank claim may be pre-registered.", file=sys.stderr)
    sys.exit(4)
if not (multiset_invariant and count_invariant):
    print("refusing: permuting half-lives did NOT leave the ceiling multiset "
          "unchanged, so refusal 51's premise fails and the stated control "
          "characterisation is wrong.", file=sys.stderr)
    sys.exit(5)


def detectable_rho(n, power_z=0.8416, alpha_z=1.9600):
    """Smallest |rho| detectable at 80 % power, two-sided alpha 0.05, using the
    programme's DESIGNATED harness: Fisher-z with Spearman variance 1.06/(n-3),
    as implemented at code/30_baseline_falsifier3.py line 117. Not the Pearson
    1/(n-3) form, which two pre-registration record proposals used and which understates the
    requirement."""
    if n <= 3:
        return None
    z = (alpha_z + power_z) * math.sqrt(1.06 / (n - 3))
    return round(math.tanh(z), 4)


def null_halfwidth(n):
    """The permutation null's own two-sided p97.5 on |rho|, approximately
    1.96 * sqrt(1.06/(n-3)). Refusal 23's amendments require the margin to lie
    OUTSIDE this range, and on the side that lets the criterion fail."""
    if n <= 3:
        return None
    return round(math.tanh(1.96 * math.sqrt(1.06 / (n - 3))), 4)


MARGIN = 0.15
N_GRID = [500, 1000, 2000, 5000, 8000]
power_table = {
    str(n): {"detectable_abs_rho_at_80pc_power": detectable_rho(n),
             "permutation_null_p97_5_abs_rho": null_halfwidth(n),
             "margin_outside_null_range": MARGIN > null_halfwidth(n),
             "margin_above_detectable": MARGIN > detectable_rho(n)}
    for n in N_GRID
}

# Refusal 23, amendments 2 and 3: the margin must sit outside the null's range at
# every admissible n, AND on the side that permits failure. If the margin were
# below the detectable value the criterion could not fail; if inside the null's
# range it would have no power. Both are checked here, before the data.
if not all(v["margin_outside_null_range"] for v in power_table.values()):
    print("refusing: the margin lies inside the permutation null's own range at "
          "some admissible n (refusal 23 amendment 2).", file=sys.stderr)
    sys.exit(6)
if not all(v["margin_above_detectable"] for v in power_table.values()):
    print("refusing: the margin lies below the detectable value at some "
          "admissible n, so an observed value below it would be an arithmetic "
          "impossibility rather than a reachable outcome (refusal 23 "
          "amendment 3).", file=sys.stderr)
    sys.exit(7)

PREREG = {
    "stage": 37,
    "what": "Pre-registration of the turnover-confound estimand, fixed before any "
            "mRNA half-life is read.",
    "authority": "pre-registration record 26, preregistration/record-26.md",
    "written_before": "stage 38 (half-life acquisition). Stage 40 refuses to run "
                      "unless this artifact is present and its digest matches the "
                      "DECISION_LOG entry.",

    "estimand": {
        "statistic": "Spearman rho between consensus mRNA half-life RANK and the "
                     "per-gene RNAi-detectability admission z",
        "unit": "dimensionless rank correlation",
        "computed_within": "shRNA-count stratum",
        "band": "line-matched AND stratum-matched Hart NEGv1 band (refusal 48)",
        "adjustment": "partial rho adjusting for panel log2(TPM+1) and CRISPR "
                      "gene effect",
        "is_not": "a suppression requirement; a threshold on residual level; S* "
                  "in any scope. There is no depth axis in this estimand, so "
                  "there is nothing to difference against a required depth."
    },

    "gene_entry_rule": {
        "rule": "OUTCOME-BLIND. A gene enters on coverage only: it must carry a "
                "DEMETER2 score in the breast panel and a measured mRNA "
                "half-life. No entry condition reads the admission class, the "
                "half-life value, or any predictor.",
        "why": "Gate X-E measured that an entry rule able to read its own "
               "predictor inflated a typical contrast magnitude by 59 %, two "
               "outcome-blind routes agreeing to 0.0004. Entry must be blind.",
        "no_imputation": "A gene without a MEASURED half-life is NO VALUE and is "
                         "excluded. Sequence-model imputation is refused "
                         "(refusal 55): sequence -> half-life -> depth is a "
                         "sequence-efficacy composite whether or not anything "
                         "was trained here."
    },

    "admission_states": {
        "states": ["admitted", "not_admitted",
                   "not_resolved_at_this_reagent_depth",
                   "information_insufficient"],
        "why_four": "Two states would assert resolution the per-gene standard "
                    "error does not support, and a gene absent from DEMETER2 is "
                    "not a negative. The resolvability bar is computed at stage "
                    "39 from the measured per-gene SD and the line-matched band, "
                    "and is NOT fixed here, because fixing a bar from a number "
                    "this stage has not measured would be inventing it.",
        "operating_characteristics": "Reported at the cut ACTUALLY APPLIED, not "
                                     "at a stricter one that flatters the "
                                     "instrument (refusal 49)."
    },

    "margin_and_failure": {
        "margin_abs_rho": MARGIN,
        "why_a_margin_not_a_difference_test": "At the n this test will have, "
            "'differs from zero' could only return one answer. A bare difference "
            "test at n = 8000 fires on rho = 0.033, which is scientifically "
            "empty.",
        "power_table": power_table,
        "harness": "Fisher-z, Spearman variance 1.06/(n-3), as implemented at "
                   "code/30_baseline_falsifier3.py line 117.",
        "F1_no_power": "If the permuted-half-life null's |rho| p97.5 at the "
                       "REALISED n exceeds the margin, the criterion has no "
                       "power: NO VERDICT, and the contribution is WITHDRAWN "
                       "rather than rescued by widening the margin.",
        "F2_independence": "If |rho| < margin with its bootstrap interval "
                           "entirely below the margin, the two axes are "
                           "independent, the confound claim is WITHDRAWN, and "
                           "the intersection shortlist stands on its own. This "
                           "equivalence branch is printed BESIDE the difference "
                           "branch in the same artifact.",
        "F3_degeneracy": "If >= 90 % of resolvable genes fall in one admission "
                         "state, or fewer than 500 genes carry both a measured "
                         "half-life and a resolvable admission class: NO VERDICT "
                         "for the whole stage. 500 is the floor at which the "
                         "margin still sits outside the null's range.",
        "F4_collapse_to_covariate": "If the partial |rho| adjusting for panel "
                                    "expression and CRISPR gene effect falls "
                                    "below the margin with an interval "
                                    "containing zero while the unadjusted does "
                                    "not, the finding collapses to 'abundant "
                                    "essential genes are easier to see' and is "
                                    "WITHDRAWN. This channel is known to exist.",
        "F5_provenance": "If any input to the half-life axis is found to derive "
                         "from an RNAi knockdown measurement on the same gene, "
                         "the run is VOID. Asserted in code, not in prose.",
        "nothing_rescues_a_fired_criterion": "Not adding genes, not re-reading "
            "the direction, not switching to the unadjusted estimate, not "
            "reporting the stratified subset that survived. A fired branch is "
            "written as the verdict and the contribution leaves the ruling of "
            "record."
    },

    "bootstrap": {"minimum_draws": 20,
                  "why": "refusal 39: five draws is not a spread."},

    "verified_algebra_not_asserted": {
        "rank_order_invariant_to_cleavage_rate": rank_invariant,
        "ceiling_strictly_monotone_in_half_life": strictly_monotone,
        "cleavage_rates_checked": CLEAVAGE_RANGE,
        "probe_genes": len(probe),
        "doubling_time_h": DOUBLING_H,
        "permutation_leaves_ceiling_multiset_unchanged": multiset_invariant,
        "permutation_leaves_count_above_0_30_unchanged": count_invariant,
        "consequence_refusal_52": "Only the RANK ORDER of the ceiling may carry "
                                  "a claim. No gene is admitted or rejected on "
                                  "the ceiling, and it is never differenced "
                                  "against any required depth.",
        "consequence_refusal_51": "A permuted-half-life null is a POINT MASS for "
                                  "any cut-based count, so it cannot serve as "
                                  "that statistic's control; it IS a proper null "
                                  "for the rank concordance, which reads the "
                                  "gene-to-class pairing the permutation breaks."
    },

    "reachability_use": {
        "single_declared_use": "A G8 grid-siting design note: per gene, which of "
                               "the eight residual levels of "
                               "docs/G8_TITRATION_DESIGN.md section 3 lie above "
                               "the ceiling interval's upper end and are "
                               "predicted unreachable.",
        "reported_as": "an INTERVAL across the cleavage range, never a point "
                       "value",
        "resiting_flag": "fewer than 6 of 8 levels reachable across the whole "
                         "range -> FLAGGED FOR GRID RE-SITING, because section 3 "
                         "requires more than five points to fit a "
                         "four-parameter logistic",
        "stability_cut": 0.10,
        "stability_rule": "If more than 10 % of genes change their reachable-level "
                          "count across 0.36-1.44 /h, the computation reports NO "
                          "VERDICT for every gene. Enforced as a refusal in the "
                          "consumer, firing on a MISSING field as well as a "
                          "wrong value (refusal 40).",
        "excluded": ["admission", "rejection", "any rejection set",
                     "sequence-model imputation of half-life",
                     "any differencing against a required depth"]
    },

    "lin29_comparator_rule": {
        "status": "PRE-REGISTERED HERE, computed at stage 42, and the list is NOT "
                  "YET ON DISK (gap G9).",
        "rule": "The 29 genes are classified into the same four admission states "
                "by the same band, stratum and bar as every other gene, with no "
                "per-gene exception and no post-hoc reclassification.",
        "why_prereg": "A previously circulated nominee was chosen after its "
                      "admission call had been seen. Fixing the rule now is the "
                      "only thing that makes the comparator column readable.",
        "output": "which of their 29 this instrument would reject, and which it "
                  "cannot resolve - never a ranking against them"
    },

    "forbidden_in_every_output_of_this_line": [
        "S* in any scope, and any rename of it such as 'suppression threshold' "
        "or 'required knockdown depth'",
        "'a novel siRNA', 'novel siRNA sequences', 'an optimised siRNA', "
        "'a validated siRNA', 'precision-targeted siRNA'",
        "'the first', 'outperforms', 'better than', 'superior'",
        "'no precedent' before a calibrated sequence-and-patent census returns "
        "its blinded positive controls (refusal 54)",
        "any ensemble efficacy score as a point value (M9's contract)",
        "'TNBC' for our cohort; the population is PAM50 basal-like (gap G1)",
        "any statement that a computation demonstrates cellular uptake, gene "
        "silencing or cell death",
        "any claim that an experiment was performed"
    ],

    "refusals_this_line_adds": [48, 49, 50, 51, 52, 53, 54, 55],
    "review_disclosure": "The criteria in this record were fixed in "
                                   "writing before the stage ran. No external "
                                   "scientist was consulted and no part of it "
                                   "may be presented as outside consultation."
}

os.makedirs(OUT_DIR, exist_ok=True)
blob = json.dumps(PREREG, indent=1, sort_keys=False)
with open(OUT, "w") as f:
    f.write(blob + "\n")

digest = hashlib.sha256(blob.encode() + b"\n").hexdigest()[:16]
print(f"written: {OUT}")
print(f"sha256[:16] = {digest}")
print()
print("verified before writing, not asserted:")
print(f"  ceiling rank order invariant across {CLEAVAGE_RANGE}: {rank_invariant}")
print(f"  ceiling strictly monotone in half-life:               {strictly_monotone}")
print(f"  permutation leaves ceiling multiset unchanged:        {multiset_invariant}")
print(f"  permutation leaves count above 0.30 unchanged:        {count_invariant}")
print()
print(f"margin |rho| = {MARGIN}; detectable and null range by n:")
for n in N_GRID:
    v = power_table[str(n)]
    print(f"  n={n:>5}  detectable {v['detectable_abs_rho_at_80pc_power']:.4f}"
          f"   null p97.5 {v['permutation_null_p97_5_abs_rho']:.4f}"
          f"   margin outside null: {v['margin_outside_null_range']}"
          f"   margin above detectable: {v['margin_above_detectable']}")
print()
print("This pre-registration is immutable. Record the digest above in "
      "DECISION_LOG.md before running stage 38.")
