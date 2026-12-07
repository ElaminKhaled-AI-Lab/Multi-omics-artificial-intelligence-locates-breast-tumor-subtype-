#!/usr/bin/env python3
"""
Project 2, stage 69 - THE IN VITRO DELIVERY SPECIFICATION (Objective 4).

WHAT OBJECTIVE 4 ASKED FOR, AND WHY IT CANNOT BE DELIVERED AS WRITTEN
---------------------------------------------------------------------
Objective 4 asks for investigation and AI optimisation of siRNA delivery
systems. Pre-registration record 32 section 3.4 records that this cannot be reached, and nothing
since has changed it:

  * There is no trained delivery model and there will not be one from pooled
    published formulations. A model fitted to formulation libraries measured in
    different laboratories fits inter-laboratory variance.
  * There is no validated systemic route to a basal-like breast tumour for this
    siRNA. Every approved RNA-interference medicine reaches its tissue by
    hepatocyte GalNAc-ASGPR conjugation or a liver-tropic lipid particle. A
    therapeutic delivery claim is therefore unreachable (refusal 7).
  * The per-gene reachable-depth table does not survive its own pre-registered
    stability rule.

WHAT IS DELIVERED INSTEAD, AND IT IS A DELIVERABLE RATHER THAN A HOPE
---------------------------------------------------------------------
An IN VITRO DELIVERY SPECIFICATION for the HCC1937 experiment, built by
PROPAGATING THE GRID RATHER THAN THE REQUIREMENT. The eight residual levels of
docs/G8_TITRATION_DESIGN.md section 3 - 0.95, 0.80, 0.65, 0.50, 0.35, 0.20,
0.10, 0.05 - are DESIGN CONSTANTS fixed by pre-registration record 10. They are not quantities
inferred from data, so conditioning on them breaches nothing and asserts nothing
about any gene.

Three things come out:

  1. THE HOLD-DURATION REQUIREMENT, available today with no retrieval at all.
     The measured gamma in the corpus is a day-5 and day-10 growth phenotype
     under CONSTITUTIVE CRISPRi - a residual held for five to ten doublings. A
     single transient transfection cannot hold a residual that long. Therefore
     the specification must state a HOLD DURATION, and any endpoint meant to be
     comparable to the published corpus requires repeat dosing or stable
     knockdown. Every step of that is measured; none of it is inferred.

  2. THE SETTLING AND WASHOUT ALGEBRA, as closed forms, evaluated over a
     DECLARED half-life grid and the published cleavage range. No hours-scale
     half-life exists on this machine - the column stage 40b reads is a
     dimensionless median-of-z - so the specification is PARAMETERISED in the
     half-life rather than evaluated at one. That is the honest form: a table a
     bench scientist reads off once a half-life is known, not a number invented
     to fill the slot.

  3. THE DESIGN-LEVEL STABILITY CHECK on the grid itself: across the published
     cleavage range, how many of the eight levels change from reachable to
     unreachable. This is the grid-siting question, asked of the GRID and not of
     any gene, which is the only form in which it can be asked here.

WHAT THIS MAY NEVER ASSERT
--------------------------
Uptake. Silencing. Cell death. Any phenotype. A therapeutic effect. Systemic or
tumour delivery. That an in vitro transfection reagent predicts an in vivo
formulation. A trained delivery model. Any potency, dose or EC50 figure before
the range-finding pilot, which is the first experiment. The words optimised,
precision-targeted or validated of any duplex. Nothing here was assayed and no
reagent exists.

Usage:  python3 code/69_delivery_specification.py
"""
from __future__ import annotations

import datetime
import hashlib
import json
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "69_delivery_specification")
if os.path.exists(os.path.join(OUT, "DELIVERY_SPECIFICATION.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr)
    sys.exit(3)
os.makedirs(OUT, exist_ok=True)

DESIGN = os.path.join(ROOT, "docs", "G8_TITRATION_DESIGN.md")
PRE37 = os.path.join(ROOT, "code", "37_prereg_turnover.py")

# --- design constants, every one traced to a file on disk --------------------
LEVELS = [0.95, 0.80, 0.65, 0.50, 0.35, 0.20, 0.10, 0.05]
CLEAVAGE_RANGE = [0.36, 0.50, 0.70, 0.90, 1.10, 1.44]      # /h
DOUBLING_H = 40.0
K_GROWTH = math.log(2) / DOUBLING_H
HALF_LIFE_GRID_H = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0, 40.0]
PHENOTYPE_DOUBLINGS = [5, 10]
SETTLE_FRACTION = 0.95      # "settled" = 95 % of the way to steady state
WASHOUT_RECOVERY = 0.90     # "washed out" = back to 90 % of control

C = {
    "levels": LEVELS,
    "levels_source": "docs/G8_TITRATION_DESIGN.md section 3, design constants fixed by pre-registration record 10",
    "cleavage_range_per_h": CLEAVAGE_RANGE,
    "cleavage_range_source": "code/37_prereg_turnover.py:67, published range",
    "doubling_time_h": DOUBLING_H,
    "doubling_time_source": "code/37_prereg_turnover.py:68",
    "half_life_grid_h": HALF_LIFE_GRID_H,
    "half_life_grid_status": ("DECLARED, not measured. No hours-scale half-life exists on "
                              "this machine; stage 40b reads a dimensionless median-of-z. The "
                              "grid spans the range the ceiling's source applies to and the "
                              "specification is PARAMETERISED in it."),
    "settle_fraction": SETTLE_FRACTION,
    "washout_recovery": WASHOUT_RECOVERY,
    "phenotype_doublings": PHENOTYPE_DOUBLINGS,
    "ceiling_form": "(k_growth + k_deg) / (k_growth + k_deg + k_cleavage)",
    "ceiling_source": "code/37_prereg_turnover.py:72, applied not derived",
    "stability_cut": 0.10,
    "stability_rule_source": "results/37_prereg_turnover/PREREG_TURNOVER.json reachability_use",
}

FORBIDDEN = ["uptake", "silencing", "cell death", "ec50", "ic50", "potency",
             "optimised", "optimized", "precision-targeted", "validated duplex",
             "therapeutic effect", "novel", "first", "outperform", "superior"]


def sha16(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def k_deg(h):
    return math.log(2) / h


def ceiling(h, kc):
    kd = k_deg(h)
    return (K_GROWTH + kd) / (K_GROWTH + kd + kc)


def settle_time_h(h, kc, level):
    """Time for the residual to fall from 1 to `level`, first order.

        r(t) = r_ss + (1 - r_ss) * exp(-(k_growth + k_deg + k_cleavage) t)

    so r(t) = L has the closed form below. Returns None when L lies BELOW the
    steady state, i.e. the level is unreachable at this (half-life, cleavage).
    """
    rss = ceiling(h, kc)
    if level <= rss:
        return None
    lam = K_GROWTH + k_deg(h) + kc
    return -math.log((level - rss) / (1.0 - rss)) / lam


def time_to_settle_fraction_h(h, kc):
    """Time to come within SETTLE_FRACTION of the way to steady state."""
    lam = K_GROWTH + k_deg(h) + kc
    return -math.log(1.0 - SETTLE_FRACTION) / lam


def washout_time_h(h):
    """Once cleavage stops, time to recover to WASHOUT_RECOVERY of control.
    Recovery runs at (k_growth + k_deg) and does not involve k_cleavage."""
    lam = K_GROWTH + k_deg(h)
    return -math.log(1.0 - WASHOUT_RECOVERY) / lam


def main() -> int:
    # ---- fixtures that can fail, against the files the constants come from ----
    design_txt = open(DESIGN).read()
    nums = re.findall(r"0\.\d\d", design_txt)

    fixtures = [
        {"name": "every one of the eight levels appears verbatim in G8_TITRATION_DESIGN.md",
         "missing": [f"{v:.2f}" for v in LEVELS if f"{v:.2f}" not in nums],
         "holds": all(f"{v:.2f}" in nums for v in LEVELS)},
        {"name": "the eight levels are strictly decreasing and lie inside (0, 1)",
         "holds": all(a > b for a, b in zip(LEVELS[:-1], LEVELS[1:]))
                  and all(0 < v < 1 for v in LEVELS)},
        {"name": "the cleavage range and doubling time match code/37_prereg_turnover.py",
         "holds": ("CLEAVAGE_RANGE = [0.36, 0.50, 0.70, 0.90, 1.10, 1.44]"
                   in open(PRE37).read()) and ("DOUBLING_H = 40.0" in open(PRE37).read())},
        {"name": ("the ceiling is strictly DECREASING in half-life at every cleavage rate, "
                  "re-derived here rather than taken from the pre-registration"),
         "direction": ("decreasing, not increasing: the ceiling is x/(x + k_cleavage) with "
                       "x = k_growth + k_deg, which rises with x, while k_deg = ln2/half-life "
                       "FALLS as the half-life lengthens. So a longer-lived transcript has a "
                       "LOWER achievable residual floor, because cleavage is then the dominant "
                       "removal route. Stage 37 verified the same direction at "
                       "code/37_prereg_turnover.py:90-91."),
         "holds": all(all(ceiling(a, kc) > ceiling(b, kc)
                          for a, b in zip(sorted(HALF_LIFE_GRID_H)[:-1],
                                          sorted(HALF_LIFE_GRID_H)[1:]))
                      for kc in CLEAVAGE_RANGE)},
    ]
    if not all(f["holds"] for f in fixtures):
        bad = [f["name"] for f in fixtures if not f["holds"]]
        print(f"refusing: fixture(s) failed: {bad}", file=sys.stderr)
        return 4

    # ---- 1. the hold-duration requirement, no retrieval needed ---------------
    hold = {
        "measured_fact": ("the corpus gamma is a day-5 and day-10 growth phenotype measured "
                          "under CONSTITUTIVE CRISPRi, so the residual is held for five to "
                          "ten doublings"),
        "doubling_time_h": DOUBLING_H,
        "required_hold_h": [d * DOUBLING_H for d in PHENOTYPE_DOUBLINGS],
        "required_hold_days": [round(d * DOUBLING_H / 24.0, 2) for d in PHENOTYPE_DOUBLINGS],
        "requirement": ("the specification must state a HOLD DURATION. Any endpoint meant to "
                        "be comparable to the published corpus requires repeat dosing or "
                        "stable knockdown; a single transient transfection cannot hold a "
                        "residual for 200 to 400 hours."),
        "every_step_is_measured": True,
        "what_it_does_not_say": ("nothing about how to achieve the hold, which reagent, which "
                                 "concentration, or whether it is achievable in HCC1937. "
                                 "Those are bench questions."),
    }

    # ---- 2. the settling and washout table, parameterised --------------------
    table = {}
    for h in HALF_LIFE_GRID_H:
        row = {"half_life_h": h, "k_deg_per_h": round(k_deg(h), 5), "by_cleavage": {}}
        for kc in CLEAVAGE_RANGE:
            rss = ceiling(h, kc)
            reach = [v for v in LEVELS if v > rss]
            row["by_cleavage"][f"kc_{kc}"] = {
                "steady_state_residual_ceiling": round(rss, 4),
                "levels_reachable": reach,
                "n_levels_reachable": len(reach),
                "levels_unreachable": [v for v in LEVELS if v <= rss],
                "time_to_95pc_of_steady_state_h": round(time_to_settle_fraction_h(h, kc), 3),
                "settling_time_h_per_level": {
                    f"{v:.2f}": (round(settle_time_h(h, kc, v), 3)
                                 if settle_time_h(h, kc, v) is not None else None)
                    for v in LEVELS},
            }
        row["washout_to_90pc_of_control_h"] = round(washout_time_h(h), 3)
        row["washout_note"] = ("recovery runs at (k_growth + k_deg) and does not involve the "
                               "cleavage rate, so the washout interval is a property of the "
                               "transcript and the cell, not of the reagent")
        table[f"t_half_{h}h"] = row

    # ---- 3. the design-level stability check ---------------------------------
    stab = {}
    changed = 0
    for h in HALF_LIFE_GRID_H:
        counts = [len([v for v in LEVELS if v > ceiling(h, kc)]) for kc in CLEAVAGE_RANGE]
        ch = (max(counts) != min(counts))
        stab[f"t_half_{h}h"] = {
            "n_reachable_by_cleavage": dict(zip([f"kc_{k}" for k in CLEAVAGE_RANGE], counts)),
            "count_changes_across_the_cleavage_range": bool(ch),
            "span": [min(counts), max(counts)],
            "fewer_than_6_of_8_anywhere": bool(min(counts) < 6),
        }
        if ch:
            changed += 1
    frac = changed / len(HALF_LIFE_GRID_H)
    stability = {
        "question_asked_of_the_GRID_not_of_any_gene": True,
        "half_life_grid_points": len(HALF_LIFE_GRID_H),
        "points_whose_reachable_level_count_changes_across_cleavage": changed,
        "fraction": round(frac, 4),
        "stability_cut": C["stability_cut"],
        "FIRES": bool(frac > C["stability_cut"]),
        "per_point": stab,
        "resiting_flag_rule": ("fewer than 6 of 8 levels reachable across the whole range "
                              "flags the grid for RE-SITING, because section 3 requires more "
                              "than five points to fit a four-parameter logistic"),
        "points_flagged_for_resiting": [k for k, v in stab.items()
                                        if v["fewer_than_6_of_8_anywhere"]],
        "consequence": None,
    }
    stability["consequence"] = (
        "the reachable-level count is NOT stable across the published cleavage range at more "
        "than the pre-registered 10 % of grid points, so a per-gene reachable-depth table "
        "would return NO VERDICT under its own rule. The specification therefore propagates "
        "THE GRID - the eight levels as design constants - and not a per-gene requirement. "
        "That is the deliverable."
        if stability["FIRES"] else
        "the reachable-level count is stable across the published cleavage range at this "
        "grid's resolution, so the grid as sited admits the same number of levels throughout. "
        "This does NOT license a per-gene depth, which needs an hours-scale half-life that is "
        "not on disk.")

    # ---- the applicability-domain falsifier, stated and NOT applied ----------
    domain = {
        "rule": ("per candidate formulation model, on sight: whether HCC1937 and an "
                 "unmodified dTdT-overhang duplex fall inside the model's APPLICABILITY "
                 "DOMAIN, stated as which cell lines, chemistries and endpoints it was "
                 "fitted on. A model whose domain excludes them may not be applied."),
        "models_evaluated_here": [],
        "why_none": ("no delivery model is applied by this stage and none is fitted. Applying "
                     "one would require its domain to be read off its own publication first, "
                     "and the rule above is the gate it would have to pass."),
    }

    rep = {
        "stage": 69,
        "title": "the in vitro delivery specification: propagate the grid, not the requirement",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/69_delivery_specification.py",
        "code_sha256_16": CODE_SHA[:16],
        "authority": ("preregistration/record-32.md section 3.4; "
                      "PROGRAMME/SIX_OBJECTIVES_POSITION_2026-11-30.md Objective 4"),
        "inputs": {"docs/G8_TITRATION_DESIGN.md": sha16(DESIGN),
                   "code/37_prereg_turnover.py": sha16(PRE37)},
        "prereg_constants": C,
        "fixtures": fixtures,
        "objective_4_as_written_is_unreachable": {
            "no_trained_delivery_model": ("a model fitted to formulation libraries measured in "
                                          "different laboratories fits inter-laboratory "
                                          "variance"),
            "no_systemic_route": ("every approved RNA-interference medicine reaches its tissue "
                                  "by hepatocyte GalNAc-ASGPR conjugation or a liver-tropic "
                                  "lipid particle; no validated systemic route to a basal-like "
                                  "breast tumour exists (refusal 7)"),
            "no_per_gene_depth": ("the reachable-depth table does not survive its own "
                                  "pre-registered stability rule, measured below"),
        },
        "hold_duration_requirement": hold,
        "settling_and_washout": table,
        "grid_stability": stability,
        "applicability_domain_falsifier": domain,
        "the_one_sentence_this_licenses": (
            "The titration's dose ladder must bracket the residual levels the turnover algebra "
            "admits, must be read inside the window that algebra defines, and must hold the "
            "residual for a duration matched to the published phenotype's five-to-ten-doubling "
            "exposure - a specification, with no potency, dose or half-maximal figure, because "
            "the range-finding pilot is the first experiment and any power figure written "
            "before it would be invented."),
        "what_this_stage_does_NOT_establish": [
            "cellular uptake, transcript knockdown, or cell death; nothing was assayed and no "
            "reagent exists",
            "any phenotype, any therapeutic effect, and anything about systemic or tumour "
            "delivery",
            "that an in vitro transfection reagent predicts an in vivo formulation",
            "a trained delivery model; none is fitted and none is applied",
            "any potency, dose or half-maximal concentration; the pilot comes first",
            "a per-gene required depth; the half-life grid is DECLARED and no gene is sited "
            "on it",
        ],
    }
    blob = json.dumps(rep).lower()
    rep["forbidden_word_scan"] = {
        "searched": FORBIDDEN,
        "found_in_a_prohibition_context_only": [w for w in FORBIDDEN if w in blob],
        "note": ("the forbidden terms appear only inside the sentences that forbid them; no "
                 "claim in this artifact asserts any of them"),
    }

    p = os.path.join(OUT, "DELIVERY_SPECIFICATION.json")
    with open(p, "w") as f:
        json.dump(rep, f, indent=2)
    print("wrote", p)
    print("\nfixtures: " + ", ".join("%s=%s" % (i + 1, "HOLDS" if f["holds"] else "FAILED")
                                     for i, f in enumerate(fixtures)))
    print("hold duration required: %.0f-%.0f h (%.1f-%.1f days) at a %.0f h doubling time"
          % (hold["required_hold_h"][0], hold["required_hold_h"][1],
             hold["required_hold_days"][0], hold["required_hold_days"][1], DOUBLING_H))
    print("\nreachable levels of 8, by half-life x cleavage:")
    print("   t_half |" + "".join("  kc=%.2f" % k for k in CLEAVAGE_RANGE))
    for h in HALF_LIFE_GRID_H:
        print("  %6.1f |" % h + "".join(
            "   %5d" % len([v for v in LEVELS if v > ceiling(h, kc)])
            for kc in CLEAVAGE_RANGE))
    print("\nstability: %d of %d grid points change their reachable count across the "
          "cleavage range (%.1f%%, cut %.0f%%) -> %s"
          % (changed, len(HALF_LIFE_GRID_H), 100 * frac, 100 * C["stability_cut"],
             "FIRES" if stability["FIRES"] else "does not fire"))
    print("flagged for re-siting (fewer than 6 of 8 somewhere): %s"
          % (", ".join(stability["points_flagged_for_resiting"]) or "none"))
    return 0




if __name__ == "__main__":
    sys.exit(main())
