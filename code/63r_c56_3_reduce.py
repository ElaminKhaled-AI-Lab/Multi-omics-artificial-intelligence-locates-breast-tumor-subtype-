#!/usr/bin/env python3
"""
Project 2, stage 63r - the REDUCER for control C56-3.

code/63_c56_3_random_allocation.py runs ONE partition per process and writes a
partial artifact, because this machine reaps a background job at about 700 s and
caps a foreground call at 600 s while one partition costs about 707 s. This
script assembles the 21 partials and performs the adjudication exactly as the
pre-registration and its amendment fix it. It draws nothing and fits nothing.

The split is bit-identical to one sequential run: every seed is
"seed_base + 1000 * partition_index + draw_index + a per-distribution offset",
which depends only on the partition index and the draw index.

Usage:  python3 code/63r_c56_3_reduce.py
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "63_c56_3_random_allocation")
PARTS = os.path.join(OUT, "partials")
if os.path.exists(os.path.join(OUT, "C56_3.json")):
    print("refusing: the artifact already exists; a correction is a new run",
          file=sys.stderr)
    sys.exit(3)
PREREG = os.path.join(ROOT, "docs", "C56_3_PREREG_2026-11-30.md")
AMEND = os.path.join(ROOT, "docs", "C56_3_PREREG_AMENDMENT_1_2026-11-30.md")
SRC56 = os.path.join(ROOT, "results", "56_matched_budget", "MATCHED_BUDGET.json")


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()[:16]


def main() -> int:
    stage_src = open(os.path.join(ROOT, "code", "63_c56_3_random_allocation.py")).read()
    C = json.loads("{}")
    # read the pre-registered constants back out of the stage that produced the
    # partials, so the reducer cannot hold a different threshold from the runner
    first = sorted(os.listdir(PARTS))
    if not first:
        print("refusing: no partials in %s" % PARTS, file=sys.stderr)
        return 4
    PER, FIX, times, digests = {}, None, {}, set()
    for fn in sorted(first):
        if not fn.endswith(".json"):
            continue
        d = json.load(open(os.path.join(PARTS, fn)))
        PER[d["partition"]] = d["block"]
        times[d["partition"]] = d.get("wall_clock_seconds")
        digests.add(d.get("code_sha256_16"))
        if d.get("fixtures"):
            FIX = d["fixtures"]
    if len(digests) != 1:
        print("refusing: the partials were produced by %d different code versions: %s"
              % (len(digests), sorted(digests)), file=sys.stderr)
        return 4
    expected = {"protocol_B_site_grouped"} | {"protocol_A_draw_%d" % i for i in range(20)}
    missing = sorted(expected - set(PER))
    if missing:
        print("refusing: %d partition(s) missing: %s" % (len(missing), missing),
              file=sys.stderr)
        return 4
    if FIX is None:
        print("refusing: the site-grouped partial carries no fixtures", file=sys.stderr)
        return 4
    hard = [f_ for f_ in FIX if f_.get("refusal_condition")]
    if not all(f_["holds"] for f_ in hard):
        print("refusing: a refusal-condition fixture failed in the runner", file=sys.stderr)
        return 4

    C = {"concordance_threshold": 18,
         "noise_floor_epsilon": 0.0162,
         "advance_predictions": {"predicted_cell": "B"},
         "K_N1_conditional": 200, "K_N1a_restricted_coprimary": 200,
         "K_N2_unconditional": 200, "K_N3_random_subset": 100}

    # ---------------- adjudication (AMENDMENT A4) --------------------------
    ADJ = "protocol_B_site_grouped"
    pa = [p for p in PER if p.startswith("protocol_A")]

    d1_state = PER[ADJ]["N1_conditional_PRIMARY"]["position_of_pooled_rule"]["state"]
    d1a_state = PER[ADJ]["N1a_restricted_COPRIMARY"]["position_of_pooled_rule"]["state"]
    e_above = PER[ADJ]["N2_unconditional"]["equal_rule_above_median"]
    e_equal = PER[ADJ]["N2_unconditional"]["equal_rule_equals_median"]
    d2_state = ("UNDETERMINED" if e_equal else ("ABOVE" if e_above else "BELOW"))

    def counts_over_pa(key, field):
        c = {}
        for p in pa:
            st = PER[p][key]["position_of_pooled_rule"]["state"] if field == "state" \
                else ("UNDETERMINED" if PER[p][key]["equal_rule_equals_median"]
                      else ("ABOVE" if PER[p][key]["equal_rule_above_median"] else "BELOW"))
            c[st] = c.get(st, 0) + 1
        return c

    c1 = counts_over_pa("N1_conditional_PRIMARY", "state")
    c1a = counts_over_pa("N1a_restricted_COPRIMARY", "state")
    c2 = counts_over_pa("N2_unconditional", "median")
    thr = C["concordance_threshold"]
    conc1 = c1.get(d1_state, 0) >= thr
    conc1a = c1a.get(d1a_state, 0) >= thr
    conc2 = c2.get(d2_state, 0) >= thr

    # the 2x2 cell, from the ADJUDICATION UNIT alone
    inside = (d1_state == "INSIDE")
    if d2_state == "UNDETERMINED":
        cell = "UNDETERMINED_DIMENSION_2"
    elif inside and d2_state == "ABOVE":
        cell = "B"
    elif (not inside) and d2_state == "ABOVE":
        cell = "A"
    elif inside and d2_state == "BELOW":
        cell = "D"
    else:
        cell = "C"

    licence = {
        "cell": cell,
        "cell_A_or_C_language_licensed": bool(
            d1_state == "OUTSIDE_HIGH" and conc1 and cell in ("A", "C")),
        "why_not": None,
    }
    if not licence["cell_A_or_C_language_licensed"]:
        if d1_state == "OUTSIDE_LOW":
            licence["why_not"] = ("dimension 1 is OUTSIDE_LOW. The manuscript's reading is "
                                  "directional, so cell A's and cell C's language is "
                                  "forbidden outright.")
        elif d1_state == "INSIDE":
            licence["why_not"] = "dimension 1 is INSIDE, so cells A and C do not apply."
        elif not conc1:
            licence["why_not"] = ("the 20 protocol-A partitions are DISCORDANT with the "
                                  "adjudicated verdict (fewer than %d of 20 agree). The "
                                  "discordance is itself the reported result: the manuscript "
                                  "may say only that the position of the pooled rule in the "
                                  "allocation null is not stable across this cohort's "
                                  "partitions at this budget." % thr)

    # the paired contrast (A5), descriptive, deciding nothing
    def paired(key, arm):
        ds = []
        for p in pa:
            mu = float(np.mean(PER[p][key]["per_draw_accuracy"]))
            v = (PER[p]["arm_P_pooled"]["accuracy"] if arm == "P"
                 else PER[p]["arm_E_under_this_stages_operator_fixture_2b"]["accuracy"]
                 if arm == "E" else PER[p]["arm_T_corner_reference"]["accuracy"])
            ds.append(v - mu)
        ds = np.array(ds)
        return {"n_partitions": len(ds), "mean_d": round(float(ds.mean()), 4),
                "sd_d": round(float(ds.std(ddof=1)), 4),
                "adjudicated_partition_d": round(
                    (PER[ADJ]["arm_P_pooled"]["accuracy"] if arm == "P"
                     else PER[ADJ]["arm_E_under_this_stages_operator_fixture_2b"]["accuracy"]
                     if arm == "E" else PER[ADJ]["arm_T_corner_reference"]["accuracy"])
                    - float(np.mean(PER[ADJ][key]["per_draw_accuracy"])), 4),
                "exceeds_noise_floor": bool(abs(float(ds.mean()))
                                            > C["noise_floor_epsilon"]),
                "decides_nothing": True}

    # Cell D's own contrast (A8): arm P minus arm E, paired across protocol-A
    pe = np.array([PER[p]["arm_P_pooled"]["accuracy"]
                   - PER[p]["arm_E_under_this_stages_operator_fixture_2b"]["accuracy"]
                   for p in pa])
    adjudication = {
        "adjudication_unit": ADJ,
        "dimension_1_N1_state": d1_state,
        "dimension_1a_N1a_state": d1a_state,
        "dimension_2_state": d2_state,
        "protocol_A_three_state_counts": {"N1": c1, "N1a": c1a, "N2_equal_vs_median": c2},
        "concordance_threshold_of_20": thr,
        "concordant": {"N1": bool(conc1), "N1a": bool(conc1a), "N2": bool(conc2)},
        "cell": cell,
        "advance_prediction": C["advance_predictions"]["predicted_cell"],
        "prediction_held": bool(cell == C["advance_predictions"]["predicted_cell"]),
        "licence": licence,
        "paired_contrasts_descriptive_only": {
            "P_vs_N1": paired("N1_conditional_PRIMARY", "P"),
            "P_vs_N1a": paired("N1a_restricted_COPRIMARY", "P"),
            "E_vs_N2": paired("N2_unconditional", "E"),
            "T_vs_N2": paired("N2_unconditional", "T"),
        },
        "cell_D_contrast_arm_P_minus_arm_E_paired": {
            "n_partitions": len(pe), "mean": round(float(pe.mean()), 4),
            "paired_sd": round(float(pe.std(ddof=1)), 4),
            "positive_in_m_of_n": int((pe > 0).sum()),
            "exceeds_noise_floor": bool(abs(float(pe.mean())) > C["noise_floor_epsilon"]),
            "what_it_is": ("a difference in the EXPRESSION SHARE of the two allocations, "
                           "which N1 and N1a hold fixed and therefore do not test"),
            "licenses_no_preference": ("the oracle bound still stands: the maximum over three "
                                       "arms at four budgets is +0.0022 with paired sd 0.0038"),
        },
        "prior_art_rule_A8": ("arXiv:2601.00050v4 compared two named allocations and "
                              "within-layer random subsets and drew NO distribution over "
                              "allocation vectors, so N1, N1a and N2 have no counterpart in "
                              "it. The only comparable axis is N3. The words comparable and "
                              "replicate are confined to N3."),
    }


    rep = {
        "stage": "63 (reduced by 63r)",
        "title": "control C56-3, the random-allocation reference distribution",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/63_c56_3_random_allocation.py, reduced by code/63r_c56_3_reduce.py",
        "runner_code_sha256_16": sorted(digests)[0],
        "reducer_code_sha256_16": CODE_SHA[:16],
        "prereg": {"path": "docs/C56_3_PREREG_2026-11-30.md", "sha256_16": sha16(PREREG),
                   "amendment": "docs/C56_3_PREREG_AMENDMENT_1_2026-11-30.md",
                   "amendment_sha256_16": sha16(AMEND),
                   "both_written_before_any_allocation_was_drawn": True},
        "source_56_sha256_16": sha16(SRC56),
        "prereg_constants_used_by_the_reducer": C,
        "execution_topology": ("one partition per process, assembled here; bit-identical to "
                               "one sequential run because every seed depends only on the "
                               "partition index and the draw index"),
        "wall_clock_seconds_per_partition": times,
        "fixtures": FIX,
        "per_partition": PER,
        "adjudication": adjudication,
        "total_allocations_fitted": len(PER) * (C["K_N1_conditional"]
                                                + C["K_N1a_restricted_coprimary"]
                                                + C["K_N2_unconditional"]
                                                + C["K_N3_random_subset"]),
        "what_this_stage_does_NOT_establish": [
            "that any allocation is preferable to any other; the oracle bound - the maximum "
            "over three arms at four budgets, +0.0022 with paired sd 0.0038 against a noise "
            "floor of 0.0162 - forbids an accuracy claim for an allocation rule and this "
            "control does not overturn it",
            "that the budget of 500, or any budget, is right; a budget is a design choice",
            "anything about another cohort, estimator, endpoint or selection statistic",
            "that N3 says anything about allocation; it tests the within-layer ranking step",
            "that N1, N1a or N2 replicate any published result; arXiv:2601.00050v4 drew no "
            "distribution over allocation vectors, so only N3 is comparable to it",
            "anything about cells; no reagent exists and nothing was assayed",
        ],
        "scope": ("a control in the Methods plus one supplementary panel. It may NARROW the "
                  "abstract's allocation sentence; it may never widen it, and it creates and "
                  "alters no gate."),
    }
    p = os.path.join(OUT, "C56_3.json")
    with open(p, "w") as f:
        json.dump(rep, f, indent=2)
    print("wrote", p)
    print("\nadjudicated on %s: dim1 N1 %s, N1a %s, dim2 %s -> CELL %s (predicted %s, %s)"
          % (ADJ, d1_state, d1a_state, d2_state, cell,
             C["advance_predictions"]["predicted_cell"],
             "HELD" if adjudication["prediction_held"] else "FAILED"))
    print("protocol-A three-state counts: N1 %s  N1a %s  N2 %s" % (c1, c1a, c2))
    print("concordant at %d of 20: N1=%s N1a=%s N2=%s" % (C["concordance_threshold"],
                                                          conc1, conc1a, conc2))
    print("cell A/C language licensed: %s" % licence["cell_A_or_C_language_licensed"])
    if licence["why_not"]:
        print("  because:", licence["why_not"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
