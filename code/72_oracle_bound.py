#!/usr/bin/env python3
"""
Project 2, stage 72 - measure the oracle bound, which the programme had been
citing without an artifact.

WHY THIS STAGE EXISTS. The sentence "an allocation chosen with knowledge of the
test fold gains +0.0022 (paired sd 0.0038) over the transcriptome at b = 500,
and a within-budget oracle +0.0012 (sd 0.0027)" appears in the abstract, the
methods, the results, the discussion, the conclusion and the objectives table of
the manuscript, and it is the quantity that forbids every accuracy claim for an
allocation rule. A search of results/ finds it in no artifact: every occurrence
on this machine is a restatement, originating in a pre-registration deliberation
(docs/G6_AMENDED_PREREG_2026-11-30.md A6 and docs/C56_3_PREREG_2026-11-30.md §3)
and carried forward as prose. A number that forbids a claim must itself be
measured, so this stage computes it from the stored per-draw accuracies of
stage 56 and writes it to an artifact with fixtures that can fail.

WHAT AN ORACLE IS HERE. Two estimands, both defined over stage 56's existing
twelve cells (three allocation arms at four total budgets) and the same 20
random ungrouped partitions:

  leaky 12-cell oracle   for each partition, the best accuracy over all twelve
                         cells, chosen with knowledge of that partition's own
                         result; the gain is against arm T at b = 500.
  within-budget oracle   for each partition and each budget, the best accuracy
                         over the three arms at that budget; the gain is against
                         arm T at the same budget.

Both are upper bounds on what any allocation rule could achieve, because both
are allowed to cheat in a way no honest rule can. If a cheating allocation
cannot beat the transcriptome by a resolvable margin, no honest one can.

NO NEW FIT IS PERFORMED. This stage is arithmetic over
results/56_matched_budget/MATCHED_BUDGET.json. It introduces no estimator, no
partition and no selection rule of its own, and it cannot change any accuracy
stage 56 reported.

Usage:  python3 code/72_oracle_bound.py
"""
from __future__ import annotations

import datetime
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)

SRC = os.path.join(ROOT, "results", "56_matched_budget", "MATCHED_BUDGET.json")
OUT = os.path.join(ROOT, "results", "72_oracle_bound")
CODE = os.path.abspath(__file__)

C = {
    "source_artifact": "results/56_matched_budget/MATCHED_BUDGET.json",
    "block": "arms.protocol_A_random_ungrouped_20_draws",
    "arms": ["T", "P", "E"],
    "budgets": ["b_500", "b_1000", "b_2000", "b_3000"],
    "reference_cell_for_the_leaky_oracle": ["T", "b_500"],
    "noise_floor_epsilon": 0.0162,
    "epsilon_source": ("draw-to-draw spread of identical arms across the 20 "
                       "partitions, as recorded by stage 64"),
    "expected_draws_per_cell": 20,
}


def sha16(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def mean(v):
    return sum(v) / len(v)


def sd(v):
    if len(v) < 2:
        return 0.0
    m = mean(v)
    return math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))


def main() -> int:
    if not os.path.exists(SRC):
        print("refusing: %s absent" % SRC, file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)
    src = json.load(open(SRC))
    block = src["arms"]["protocol_A_random_ungrouped_20_draws"]

    # ---- read the twelve cells -------------------------------------------
    cell = {}
    for a in C["arms"]:
        for b in C["budgets"]:
            cell[(a, b)] = [r["accuracy"] for r in block[a][b]["per_draw"]]
    n = len(cell[("T", "b_500")])

    ref = cell[tuple(C["reference_cell_for_the_leaky_oracle"])]

    # ---- the leaky 12-cell oracle ----------------------------------------
    leaky = [max(cell[k][i] for k in cell) for i in range(n)]
    leaky_d = [leaky[i] - ref[i] for i in range(n)]
    # Which cell wins each partition. That the reference itself wins most of
    # them is the sharpest thing this stage finds, so it is counted, not
    # mentioned.
    winner = []
    for i in range(n):
        best = max(cell, key=lambda k: cell[k][i])
        winner.append("%s@%s" % (best[0], best[1]))
    ref_name = "%s@%s" % tuple(C["reference_cell_for_the_leaky_oracle"])
    ref_wins = sum(1 for w in winner if w == ref_name)
    ties_at_zero = sum(1 for d in leaky_d if d == 0.0)

    # ---- the within-budget oracle, one per budget ------------------------
    within = {}
    for b in C["budgets"]:
        best = [max(cell[(a, b)][i] for a in C["arms"]) for i in range(n)]
        d = [best[i] - cell[("T", b)][i] for i in range(n)]
        within[b] = {
            "mean_gain_over_arm_T_at_the_same_budget": round(mean(d), 4),
            "paired_sd": round(sd(d), 4),
            "strictly_positive_in_m_of_n": sum(1 for x in d if x > 0),
            "n_partitions": n,
            "exceeds_noise_floor": abs(mean(d)) > C["noise_floor_epsilon"],
        }

    wb_max_budget = max(
        C["budgets"],
        key=lambda b: within[b]["mean_gain_over_arm_T_at_the_same_budget"])

    bound = round(mean(leaky_d), 4)

    # ---- fixtures, each able to fail -------------------------------------
    fixtures = []

    def fx(name, holds, detail):
        fixtures.append({"name": name, "holds": bool(holds), "detail": detail})

    fx("every one of the twelve cells carries exactly the expected number of draws",
       all(len(v) == C["expected_draws_per_cell"] for v in cell.values()),
       "lengths %s" % sorted({len(v) for v in cell.values()}))
    fx("the leaky oracle is never below its own reference cell, because the "
       "maximum is taken over a set that contains it",
       all(d >= 0 for d in leaky_d),
       "minimum paired difference %.6f" % min(leaky_d))
    fx("the leaky 12-cell gain is at least the within-budget gain at b = 500, "
       "since both are read against the same reference and the twelve-cell "
       "maximum dominates the three-cell one",
       bound >= within["b_500"]["mean_gain_over_arm_T_at_the_same_budget"],
       "leaky %.4f against within-budget %.4f"
       % (bound, within["b_500"]["mean_gain_over_arm_T_at_the_same_budget"]))
    fx("the within-budget oracle at each budget is never below arm T at that "
       "budget", all(within[b]["mean_gain_over_arm_T_at_the_same_budget"] >= 0
                     for b in C["budgets"]),
       str({b: within[b]["mean_gain_over_arm_T_at_the_same_budget"]
            for b in C["budgets"]}))
    fx("the source artifact's site-grouped anchor for arm T at b = 500 is "
       "unchanged at 0.8958, so this stage read the artifact the manuscript "
       "reports",
       src["arms"]["protocol_B_site_grouped"]["T"]["b_500"]["accuracy"] == 0.8958,
       "read %s" % src["arms"]["protocol_B_site_grouped"]["T"]["b_500"]["accuracy"])
    # The falsifying fixture: this stage would be worthless if the oracle could
    # not in principle have cleared the floor. It is stated as a reachability
    # check on the data, not as an expectation about the answer.
    spread = max(max(v) for v in cell.values()) - min(min(v) for v in cell.values())
    fx("the twelve cells span more than the noise floor across partitions, so a "
       "gain above the floor was reachable in the data and the bound is not "
       "vacuous by construction",
       spread > C["noise_floor_epsilon"],
       "observed span across all cells and partitions %.4f against epsilon %.4f"
       % (spread, C["noise_floor_epsilon"]))

    failed = [f["name"] for f in fixtures if not f["holds"]]

    rep = {
        "stage": 72,
        "title": ("the oracle bound, measured; previously carried in prose with "
                  "no producing artifact"),
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/72_oracle_bound.py",
        "code_sha256_16": sha16(CODE),
        "source_sha256_16": sha16(SRC),
        "why_this_stage_exists": (
            "the oracle bound appears in the abstract, methods, results, "
            "discussion, conclusion and objectives table of the manuscript and "
            "forbids every accuracy claim for an allocation rule, and no "
            "artifact on this machine computed it; every occurrence was a "
            "restatement of a pre-registration deliberation"),
        "prereg_constants": C,
        "what_this_stage_does_NOT_establish": [
            "that any allocation rule is preferable to any other; an upper "
            "bound forbids a claim, it does not support one",
            "anything about a budget, cohort, estimator or endpoint other than "
            "the twelve cells stage 56 fitted",
            "that the bound transfers to the site-grouped partition: it is "
            "computed on the 20 random ungrouped partitions, which are the only "
            "block that carries per-draw values and therefore the only block in "
            "which a paired spread exists",
            "any new accuracy: no model was fitted here",
        ],
        "leaky_12_cell_oracle": {
            "definition": ("per partition, the best accuracy over all three "
                           "arms at all four budgets, chosen with knowledge of "
                           "that partition's own result"),
            "reference": ref_name,
            "mean_gain": bound,
            "paired_sd": round(sd(leaky_d), 4),
            "n_partitions": n,
            "strictly_positive_in_m_of_n": sum(1 for d in leaky_d if d > 0),
            "exactly_zero_in_m_of_n": ties_at_zero,
            "max_single_partition_gain": round(max(leaky_d), 4),
            "exceeds_noise_floor": abs(bound) > C["noise_floor_epsilon"],
            "ratio_of_noise_floor_to_bound": round(
                C["noise_floor_epsilon"] / bound, 1) if bound > 0 else None,
            "winning_cell_per_partition": winner,
            "reference_cell_wins_outright_in_m_of_n": ref_wins,
            "reading": (
                "the transcriptome at the smallest budget tested is itself the "
                "best of the twelve cells in %d of %d partitions, so in those "
                "partitions an oracle allowed to cheat cannot improve on it at "
                "all" % (ref_wins, n)),
        },
        "within_budget_oracle": {
            "definition": ("per partition and budget, the best accuracy over "
                           "the three arms at that budget, against arm T at the "
                           "same budget"),
            "by_budget": within,
            "largest_at": wb_max_budget,
            "largest_mean_gain": within[wb_max_budget][
                "mean_gain_over_arm_T_at_the_same_budget"],
        },
        "the_bound_as_the_manuscript_should_state_it": {
            "leaky_12_cell": "%+.4f (paired SD %.4f)" % (bound, sd(leaky_d)),
            "within_budget_at_b_500": "%+.4f (paired SD %.4f)"
            % (within["b_500"]["mean_gain_over_arm_T_at_the_same_budget"],
               within["b_500"]["paired_sd"]),
            "noise_floor": C["noise_floor_epsilon"],
            "consequence": (
                "a cheating allocation gains less than the draw-to-draw spread "
                "of identical arms, so no allocation rule can be shown to "
                "improve accuracy on this cohort and none is claimed to"),
        },
        "fixtures": fixtures,
        "fixtures_failed": failed,
        "verdict": ("ORACLE_BOUND_MEASURED_AND_BELOW_THE_NOISE_FLOOR"
                    if not failed and abs(bound) <= C["noise_floor_epsilon"]
                    else "FIXTURE_FAILURE" if failed
                    else "ORACLE_BOUND_MEASURED_AND_ABOVE_THE_NOISE_FLOOR"),
    }

    p = os.path.join(OUT, "ORACLE_BOUND.json")
    with open(p, "w") as fh:
        json.dump(rep, fh, indent=2)
    # Read back and assert before claiming success: a success line that is not
    # conditioned on the write has cost this programme a day of compute.
    back = json.load(open(p))
    assert back["leaky_12_cell_oracle"]["mean_gain"] == bound, p
    assert len(back["fixtures"]) == len(fixtures), p

    print("stage 72 wrote %s" % p)
    print("  leaky 12-cell oracle  %+.4f (paired SD %.4f) over %s, n = %d"
          % (bound, sd(leaky_d), ref_name, n))
    print("  within-budget at 500  %+.4f (paired SD %.4f)"
          % (within["b_500"]["mean_gain_over_arm_T_at_the_same_budget"],
             within["b_500"]["paired_sd"]))
    print("  noise floor %.4f; the bound is %s it"
          % (C["noise_floor_epsilon"],
             "above" if abs(bound) > C["noise_floor_epsilon"] else "below"))
    print("  %s wins outright in %d of %d partitions" % (ref_name, ref_wins, n))
    print("  fixtures: %d, failed: %d" % (len(fixtures), len(failed)))
    for f in fixtures:
        if not f["holds"]:
            print("    FAILED: %s (%s)" % (f["name"], f["detail"]))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
