#!/usr/bin/env python3
"""
Project 2, stage 73 - re-judge the layer-ablation effects on the spread of
their own paired difference, as stage 64 did for the allocation arms.

WHY THIS STAGE EXISTS. Stage 55 reported the six leave-one-layer-out effects as
single numbers read off one partition and compared them to a declared yardstick
of 0.0200. Stage 64 then established, for the allocation arms, that a contrast
must be judged on the standard deviation of its own paired difference and not on
twice one arm's marginal spread, and that doing so can reverse a sign. The same
correction was never applied to the ablation, and the manuscript quotes its four
non-resolvable effects with signs ("0.0000 to -0.0076") taken from the single
site-grouped partition. This stage computes every ablation effect as a paired
difference across the same 20 random ungrouped partitions stage 55 already
fitted, with its own standard deviation and a bootstrap interval.

TWO YARDSTICKS ARE REPORTED, NEVER SILENTLY SWAPPED. Stage 55's declared bar was
0.0200 and the programme's measured accuracy noise floor is 0.0162. Judging
stage 55's effects against 0.0162 would be a re-adjudication under a bar it did
not declare, so both are printed against every effect and the declared one
governs the verdict field.

NO NEW FIT IS PERFORMED. This is arithmetic over
results/55_layer_ablation_fiveclass/LAYER_ABLATION.json, which stores the
per-draw accuracy of all thirteen arms on all 20 partitions. It introduces no
estimator and cannot change any accuracy stage 55 reported.

Usage:  python3 code/73_ablation_paired.py
"""
from __future__ import annotations

import datetime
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

SRC = os.path.join(ROOT, "results", "55_layer_ablation_fiveclass",
                   "LAYER_ABLATION.json")
OUT = os.path.join(ROOT, "results", "73_ablation_paired")
CODE = os.path.abspath(__file__)

LAYERS = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]

C = {
    "source_artifact": "results/55_layer_ablation_fiveclass/LAYER_ABLATION.json",
    "block": "arms.protocol_A_random_ungrouped_20_draws",
    "reference_arm_for_ablation": "all_six_concat",
    "reference_arm_for_the_deficit": "single_expression",
    "declared_bar_of_stage_55": 0.0200,
    "measured_noise_floor_epsilon": 0.0162,
    "which_bar_governs_the_verdict": "declared_bar_of_stage_55",
    "bootstrap_draws": 10000,
    "bootstrap_seed": 73,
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


def boot_ci(diffs, draws, seed):
    """Percentile bootstrap of the mean paired difference over partitions."""
    rng = random.Random(seed)
    n = len(diffs)
    means = []
    for _ in range(draws):
        means.append(mean([diffs[rng.randrange(n)] for _ in range(n)]))
    means.sort()
    lo = means[int(0.025 * draws)]
    hi = means[min(int(0.975 * draws), draws - 1)]
    return round(lo, 4), round(hi, 4)


def pearson(a, b):
    ma, mb = mean(a), mean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = math.sqrt(sum((x - ma) ** 2 for x in a))
    db = math.sqrt(sum((y - mb) ** 2 for y in b))
    return round(num / (da * db), 4) if da > 0 and db > 0 else None


def contrast(name, a, b, label_a, label_b):
    d = [x - y for x, y in zip(a, b)]
    m, s = mean(d), sd(d)
    lo, hi = boot_ci(d, C["bootstrap_draws"], C["bootstrap_seed"])
    return {
        "contrast": name,
        "minuend": label_a,
        "subtrahend": label_b,
        "mean_difference": round(m, 4),
        "sd_of_paired_difference": round(s, 4),
        "bootstrap_ci95_of_mean_difference": [lo, hi],
        "ci_excludes_zero": (lo > 0) or (hi < 0),
        "pearson_r_between_arms_across_draws": pearson(a, b),
        "positive_in_m_of_n": sum(1 for x in d if x > 0),
        "negative_in_m_of_n": sum(1 for x in d if x < 0),
        "exactly_zero_in_m_of_n": sum(1 for x in d if x == 0),
        "n_partitions": len(d),
        "abs_exceeds_declared_bar_0_0200": abs(m) > C["declared_bar_of_stage_55"],
        "abs_exceeds_noise_floor_0_0162": abs(m) > C["measured_noise_floor_epsilon"],
        "per_partition_difference": [round(x, 4) for x in d],
    }


def main() -> int:
    if not os.path.exists(SRC):
        print("refusing: %s absent" % SRC, file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)
    src = json.load(open(SRC))
    A = src["arms"]["protocol_A_random_ungrouped_20_draws"]
    B = src["arms"]["protocol_B_site_grouped"]

    def draws(arm):
        return [r["accuracy"] for r in A[arm]["per_draw"]]

    concat = draws("all_six_concat")
    expr = draws("single_expression")
    n = len(concat)

    # ---- the ablation effects, paired ------------------------------------
    abl = {}
    for L in LAYERS:
        arm = "leave_out_%s" % L
        abl[L] = contrast("leave_out_%s minus all_six_concat" % L,
                          draws(arm), concat, arm, "all_six_concat")
        # The single-partition value the manuscript had been quoting, printed
        # beside the paired one so the two readings can be compared directly.
        abl[L]["site_grouped_single_partition_difference"] = round(
            B[arm]["accuracy"] - B["all_six_concat"]["accuracy"], 4)
        abl[L]["sign_agrees_with_the_single_partition_reading"] = (
            (abl[L]["mean_difference"] > 0) ==
            (abl[L]["site_grouped_single_partition_difference"] > 0)
            if abl[L]["mean_difference"] != 0
            and abl[L]["site_grouped_single_partition_difference"] != 0
            else None)

    # ---- the deficit itself, paired --------------------------------------
    deficit = contrast("all_six_concat minus single_expression", concat, expr,
                       "all_six_concat", "single_expression")
    deficit["site_grouped_single_partition_difference"] = round(
        B["all_six_concat"]["accuracy"] - B["single_expression"]["accuracy"], 4)

    # ---- the single-layer arms, for the figure ---------------------------
    singles = {}
    for L in LAYERS:
        arm = "single_%s" % L
        singles[L] = {
            "site_grouped_accuracy": B[arm]["accuracy"],
            "paired_mean_accuracy_over_20_partitions": round(mean(draws(arm)), 4),
            "sd_across_partitions": round(sd(draws(arm)), 4),
        }

    resolvable = [L for L in LAYERS if abl[L]["abs_exceeds_declared_bar_0_0200"]]
    reversed_sign = [L for L in LAYERS
                     if abl[L]["sign_agrees_with_the_single_partition_reading"]
                     is False]

    # ---- fixtures ---------------------------------------------------------
    fixtures = []

    def fx(name, holds, detail):
        fixtures.append({"name": name, "holds": bool(holds), "detail": detail})

    fx("all thirteen arms carry the same number of per-draw values",
       len({len([r for r in A[a]["per_draw"]]) for a in A}) == 1,
       "lengths %s" % sorted({len(A[a]["per_draw"]) for a in A}))
    fx("the site-grouped anchors stage 55 published are unchanged",
       B["single_expression"]["accuracy"] == 0.8958
       and B["all_six_concat"]["accuracy"] == 0.8428,
       "expression %s, concat %s" % (B["single_expression"]["accuracy"],
                                     B["all_six_concat"]["accuracy"]))
    fx("the paired difference of an arm with itself is exactly zero, which "
       "tests the pairing rather than the data",
       all(x == 0 for x in [c - d for c, d in zip(concat, concat)]),
       "self-contrast of all_six_concat")
    fx("the bootstrap interval of a contrast contains its own mean difference",
       all(abl[L]["bootstrap_ci95_of_mean_difference"][0]
           <= abl[L]["mean_difference"]
           <= abl[L]["bootstrap_ci95_of_mean_difference"][1] for L in LAYERS),
       "checked for all six ablation contrasts")
    # The falsifying fixture: this re-adjudication would be worthless if the
    # paired spread could not in principle change a verdict. It is stated as a
    # reachability check, not as an expectation about the answer.
    fx("at least one ablation effect sits within a paired standard deviation "
       "of the declared bar, so the re-adjudication could have moved a verdict "
       "in either direction",
       any(abs(abs(abl[L]["mean_difference"]) - C["declared_bar_of_stage_55"])
           < abl[L]["sd_of_paired_difference"] for L in LAYERS),
       str({L: (abl[L]["mean_difference"], abl[L]["sd_of_paired_difference"])
            for L in LAYERS}))

    failed = [f["name"] for f in fixtures if not f["holds"]]

    rep = {
        "stage": 73,
        "title": ("layer-ablation effects re-judged on the spread of their own "
                  "paired difference"),
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/73_ablation_paired.py",
        "code_sha256_16": sha16(CODE),
        "source_sha256_16": sha16(SRC),
        "authority": ("stage 64 established the paired rule for the allocation "
                      "arms; this stage applies the same rule to the ablation, "
                      "which stage 55 reported on a single partition"),
        "prereg_constants": C,
        "what_this_stage_does_NOT_establish": [
            "any new accuracy: no model was fitted here",
            "that stage 55's verdict against its own declared bar is wrong; "
            "stage 55 is not reopened and its bar of 0.0200 governs the "
            "verdict field here",
            "that the 20 random ungrouped partitions adjudicate anything: the "
            "site-grouped partition remains this programme's adjudication "
            "unit, and the paired block supplies a spread, not a verdict",
            "that an effect whose interval excludes zero is a difference worth "
            "reporting: a magnitude below the bar is not resolvable however "
            "tight its interval",
        ],
        "deficit_paired": deficit,
        "ablation_effects_paired": abl,
        "single_layer_arms": singles,
        "summary": {
            "n_partitions": n,
            "effects_resolvable_against_the_declared_bar": resolvable,
            "n_resolvable": len(resolvable),
            "effects_whose_sign_reverses_against_the_single_partition_reading":
                reversed_sign,
            "n_sign_reversals": len(reversed_sign),
            "reading": (
                "%d of 6 ablation effects are resolvable against stage 55's "
                "declared bar of 0.0200, and %d change sign between the single "
                "site-grouped partition the manuscript had been quoting and "
                "the paired reading across 20 partitions. A sign that is not "
                "stable across partitions is reported without a direction."
                % (len(resolvable), len(reversed_sign))),
        },
        "fixtures": fixtures,
        "fixtures_failed": failed,
        "verdict": ("ABLATION_RE_ADJUDICATED_PAIRED" if not failed
                    else "FIXTURE_FAILURE"),
    }

    p = os.path.join(OUT, "ABLATION_PAIRED.json")
    with open(p, "w") as fh:
        json.dump(rep, fh, indent=2)
    back = json.load(open(p))
    assert len(back["ablation_effects_paired"]) == 6, p
    assert back["deficit_paired"]["n_partitions"] == n, p

    print("stage 73 wrote %s" % p)
    print("  deficit (concat minus expression) %+.4f (paired SD %.4f), CI %s"
          % (deficit["mean_difference"], deficit["sd_of_paired_difference"],
             deficit["bootstrap_ci95_of_mean_difference"]))
    for L in LAYERS:
        a = abl[L]
        print("  leave out %-11s %+.4f (SD %.4f) CI %s | single partition %+.4f%s"
              % (L, a["mean_difference"], a["sd_of_paired_difference"],
                 a["bootstrap_ci95_of_mean_difference"],
                 a["site_grouped_single_partition_difference"],
                 "  SIGN REVERSES" if a[
                     "sign_agrees_with_the_single_partition_reading"] is False
                 else ""))
    print("  resolvable against the declared bar 0.0200: %s" % (resolvable or "none"))
    print("  fixtures: %d, failed: %d" % (len(fixtures), len(failed)))
    for f in fixtures:
        if not f["holds"]:
            print("    FAILED: %s (%s)" % (f["name"], f["detail"]))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
