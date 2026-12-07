#!/usr/bin/env python3
"""
Project 2, stage 64 - THE PAIRED RE-ADJUDICATION (pre-registration record 32, route M1).

WHAT IS WRONG WITH THE RECORD, AND WHY THIS STAGE EXISTS
--------------------------------------------------------
Every arm-versus-arm verdict in stages 55 and 56 was judged against TWICE THE
MARGINAL SPREAD OF ONE ARM, imported from a different resampling scheme. No
contrast in this programme has ever been judged on the spread of the DIFFERENCE.
Those are not the same quantity: when two arms are evaluated on the SAME
partition their accuracies are positively correlated, so

    sd(A - B)  =  sqrt( sd(A)^2 + sd(B)^2 - 2*cov(A,B) )

which is SMALLER than either marginal spread when the correlation is high, and
larger when it is negative. A bar set at twice one arm's marginal spread is
therefore not conservative in a known direction - it is simply the wrong
yardstick, and which way it errs cannot be known without computing the
covariance. This stage computes it.

WHAT THIS STAGE DOES
--------------------
Reads the 20 per-draw accuracies ALREADY in results/56_matched_budget/
MATCHED_BUDGET.json. Draw i of arm T, arm P and arm E is the SAME partition -
stage 56 built it as `rr.permutation(n) % 5` from seed 20261124 + i, with i
running over the same range for every arm and every budget - so the three arms
are paired draw by draw, and the pairing is a fact about the code, not an
assumption.

For every arm pair and every budget it reports:
  - the mean paired difference,
  - sd of the paired difference, and its standard error,
  - the Pearson correlation between the two arms across the 20 draws,
  - a paired t statistic and its two-sided p,
  - a bootstrap percentile interval of the mean difference (B draws, paired),
  - the OLD bar (twice one arm's marginal sd) printed beside the NEW one,
  - whether the verdict CHANGES between the two yardsticks.

NO NEW MEASUREMENT IS TAKEN. Nothing is fitted. No model is run. This is
arithmetic on numbers already on disk, which is exactly why it can be done
without re-opening stage 56.

WHAT THIS STAGE CANNOT ESTABLISH
--------------------------------
  * that any arm is preferable to any other - the oracle bound forbids an
    accuracy claim for an allocation rule, and a tighter interval does not
    license one;
  * that the 20 draws are independent of one another - they are 20 random
    5-fold partitions of ONE cohort of 528 patients, so they share the data and
    their spread is a resampling spread, not a sampling spread over cohorts;
  * anything about a different cohort, estimator or endpoint;
  * anything about cells.

A SMALLER INTERVAL IS NOT A BIGGER RESULT. If the paired yardstick turns a
"not resolvable" into a "resolvable", the noise floor epsilon = 0.0162 still
applies and is printed beside every difference.

NOTHING HERE CREATES OR ALTERS A GATE.
Usage:  python3 code/64_paired_readjudication.py
"""
from __future__ import annotations
import hashlib
import itertools
import json
import os
import sys
import datetime
import math

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)

SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
SRC = os.path.join(ROOT, "results", "56_matched_budget", "MATCHED_BUDGET.json")
OUT = os.path.join(ROOT, "results", "64_paired_readjudication")
if os.path.exists(os.path.join(OUT, "PAIRED_READJUDICATION.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr)
    sys.exit(3)
os.makedirs(OUT, exist_ok=True)

PRE = {
    "source_artifact": "results/56_matched_budget/MATCHED_BUDGET.json",
    "block": "arms.protocol_A_random_ungrouped_20_draws",
    "arms": ["T", "P", "E"],
    "budgets": [500, 1000, 2000, 3000],
    "noise_floor_epsilon": 0.0162,
    "bootstrap_draws": 10000,
    "bootstrap_seed": 20261130,
    "old_bar_rule": "twice the marginal across-draw sd of the reference arm",
    "new_bar_rule": "twice the across-draw sd of the PAIRED DIFFERENCE",
    "pairing_justification": (
        "stage 56 builds draw i as np.random.default_rng(20261124 + i).permutation(n) % 5 "
        "inside the per-arm loop, so arm T draw i, arm P draw i and arm E draw i are the "
        "SAME partition of the same 528 patients"),
}


def sha16(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def main() -> int:
    rep_src = json.load(open(SRC))
    blk = rep_src["arms"]["protocol_A_random_ungrouped_20_draws"]

    # ---- pull the per-draw accuracies, arm x budget x draw --------------
    acc = {}
    for arm in PRE["arms"]:
        acc[arm] = {}
        for b in PRE["budgets"]:
            per = blk[arm][f"b_{b}"]["per_draw"]
            acc[arm][b] = np.array([p["accuracy"] for p in per], dtype=float)
    n_draws = {len(acc[a][b]) for a in PRE["arms"] for b in PRE["budgets"]}
    if n_draws != {20}:
        print(f"refusing: per-draw counts are {sorted(n_draws)}, not 20 everywhere",
              file=sys.stderr)
        return 4

    # ---- fixture: the aggregates in the source must reproduce -----------
    fx = []
    for arm in PRE["arms"]:
        for b in PRE["budgets"]:
            a = acc[arm][b]
            got_m = round(float(a.mean()), 4)
            got_s = round(float(a.std(ddof=1)), 4)
            want = blk[arm][f"b_{b}"]["aggregate"]["accuracy"]
            fx.append({"arm": arm, "budget": b,
                       "recomputed_mean": got_m, "recorded_mean": want["mean"],
                       "recomputed_sd": got_s, "recorded_sd": want["sd"],
                       "holds": bool(got_m == want["mean"] and got_s == want["sd"])})
    if not all(f["holds"] for f in fx):
        bad = [f for f in fx if not f["holds"]]
        print(f"refusing: {len(bad)} aggregate fixtures failed, first {bad[0]}",
              file=sys.stderr)
        return 4

    rng = np.random.default_rng(PRE["bootstrap_seed"])
    eps = PRE["noise_floor_epsilon"]

    def paired(a, b_):
        d = a - b_
        n = len(d)
        md = float(d.mean())
        sd = float(d.std(ddof=1))
        se = sd / math.sqrt(n)
        r = float(np.corrcoef(a, b_)[0, 1])
        t = md / se if se > 0 else float("inf")
        # two-sided p from the t distribution, 19 df, via the incomplete beta
        # relation; computed without scipy.
        df = n - 1
        x = df / (df + t * t)
        p = _betainc_half(df / 2.0, 0.5, x)
        idx = rng.integers(0, n, size=(PRE["bootstrap_draws"], n))
        bs = d[idx].mean(axis=1)
        lo, hi = np.percentile(bs, [2.5, 97.5])
        return {
            "mean_difference": round(md, 4),
            "sd_of_paired_difference": round(sd, 4),
            "se_of_mean_difference": round(se, 4),
            "pearson_r_between_arms_across_draws": round(r, 4),
            "paired_t": round(float(t), 3),
            "paired_p_two_sided": float(f"{p:.3e}"),
            "bootstrap_ci95_of_mean_difference": [round(float(lo), 4), round(float(hi), 4)],
            "ci_excludes_zero": bool(lo > 0 or hi < 0),
            "abs_mean_difference_exceeds_noise_floor": bool(abs(md) > eps),
            "sd_marginal_a": round(float(a.std(ddof=1)), 4),
            "sd_marginal_b": round(float(b_.std(ddof=1)), 4),
            "old_bar_twice_marginal_sd_of_b": round(2 * float(b_.std(ddof=1)), 4),
            "new_bar_twice_sd_of_difference": round(2 * sd, 4),
            "resolvable_under_old_bar": bool(abs(md) > 2 * float(b_.std(ddof=1))),
            "resolvable_under_new_bar": bool(abs(md) > 2 * sd),
        }

    RES = {}
    flips = []
    for b in PRE["budgets"]:
        RES[f"b_{b}"] = {}
        for x, yy in itertools.permutations(PRE["arms"], 2):
            if (x, yy) not in [("P", "T"), ("E", "T"), ("P", "E")]:
                continue
            k = f"{x}_minus_{yy}"
            r = paired(acc[x][b], acc[yy][b])
            RES[f"b_{b}"][k] = r
            if r["resolvable_under_old_bar"] != r["resolvable_under_new_bar"]:
                flips.append({"budget": b, "contrast": k,
                              "old": r["resolvable_under_old_bar"],
                              "new": r["resolvable_under_new_bar"],
                              "mean_difference": r["mean_difference"],
                              "old_bar": r["old_bar_twice_marginal_sd_of_b"],
                              "new_bar": r["new_bar_twice_sd_of_difference"]})

    # the within-arm budget contrasts: the SAME arm at two budgets is also paired
    BUD = {}
    for arm in PRE["arms"]:
        BUD[arm] = {}
        for b1, b2 in [(3000, 500), (2000, 500), (1000, 500)]:
            BUD[arm][f"b{b1}_minus_b{b2}"] = paired(acc[arm][b1], acc[arm][b2])

    rep = {
        "stage": 64,
        "title": ("the paired re-adjudication: every stage 55/56 contrast judged on the "
                  "spread of its own difference"),
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/64_paired_readjudication.py",
        "code_sha256_16": CODE_SHA[:16],
        "authority": ("preregistration/record-32.md, route M1; "
                      "PROGRAMME/SIX_OBJECTIVES_POSITION_2026-11-30.md Objective 1"),
        "source_sha256_16": sha16(SRC),
        "prereg_constants": PRE,
        "what_this_stage_does_NOT_establish": [
            "that any arm is preferable to any other; the oracle bound (+0.0022 against "
            "epsilon = 0.0162) forbids an accuracy claim for an allocation rule and a "
            "tighter interval does not license one",
            "that the 20 draws are independent; they are 20 partitions of ONE cohort, so "
            "the spread is a resampling spread and not a sampling spread over cohorts",
            "anything about another cohort, estimator, endpoint or selection statistic",
            "anything about cells; no reagent exists and nothing was assayed",
        ],
        "aggregate_fixtures": fx,
        "arm_contrasts_paired": RES,
        "within_arm_budget_contrasts_paired": BUD,
        "verdict_changes_between_yardsticks": flips,
        "n_verdict_changes": len(flips),
    }
    p = os.path.join(OUT, "PAIRED_READJUDICATION.json")
    with open(p, "w") as f:
        json.dump(rep, f, indent=2)
    print("wrote", p)

    # ---- human-readable ------------------------------------------------
    L = ["# Stage 64 - the paired re-adjudication", "",
         "Every arm contrast of stage 56 re-judged on the spread of the **paired "
         "difference** across",
         "the same 20 partitions, instead of twice one arm's marginal spread. No new "
         "measurement.",
         "The noise floor is **epsilon = 0.0162** and it applies to every row below "
         "regardless of",
         "any interval.", "",
         "## Arm contrasts", "",
         "| budget | contrast | mean diff | sd(diff) | r | bootstrap 95% CI | > eps | "
         "old bar | new bar | verdict changes |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for b in PRE["budgets"]:
        for k, r in RES[f"b_{b}"].items():
            L.append("| %d | %s | %+.4f | %.4f | %+.3f | [%+.4f, %+.4f] | %s | %.4f | "
                     "%.4f | %s |" % (
                         b, k.replace("_minus_", " - "), r["mean_difference"],
                         r["sd_of_paired_difference"],
                         r["pearson_r_between_arms_across_draws"],
                         r["bootstrap_ci95_of_mean_difference"][0],
                         r["bootstrap_ci95_of_mean_difference"][1],
                         "yes" if r["abs_mean_difference_exceeds_noise_floor"] else "NO",
                         r["old_bar_twice_marginal_sd_of_b"],
                         r["new_bar_twice_sd_of_difference"],
                         "**YES**" if r["resolvable_under_old_bar"] !=
                                      r["resolvable_under_new_bar"] else "no"))
    L += ["", "## Within-arm budget contrasts", "",
          "| arm | contrast | mean diff | sd(diff) | r | bootstrap 95% CI | > eps |",
          "|---|---|---|---|---|---|---|"]
    for arm in PRE["arms"]:
        for k, r in BUD[arm].items():
            L.append("| %s | %s | %+.4f | %.4f | %+.3f | [%+.4f, %+.4f] | %s |" % (
                arm, k, r["mean_difference"], r["sd_of_paired_difference"],
                r["pearson_r_between_arms_across_draws"],
                r["bootstrap_ci95_of_mean_difference"][0],
                r["bootstrap_ci95_of_mean_difference"][1],
                "yes" if r["abs_mean_difference_exceeds_noise_floor"] else "NO"))
    L += ["", "## Verdict changes", ""]
    if flips:
        for f_ in flips:
            L.append("- **b = %d, %s**: mean difference %+.4f; old bar %.4f -> %s, "
                     "new bar %.4f -> %s." % (
                         f_["budget"], f_["contrast"].replace("_minus_", " - "),
                         f_["mean_difference"], f_["old_bar"],
                         "resolvable" if f_["old"] else "not resolvable",
                         f_["new_bar"],
                         "resolvable" if f_["new"] else "not resolvable"))
    else:
        L.append("None. Every contrast lands on the same side of both yardsticks, so the "
                 "wrong yardstick did not change a verdict - which is worth recording "
                 "precisely because it could have.")
    L += ["", "## What this does not establish", ""]
    L += ["- " + s for s in rep["what_this_stage_does_NOT_establish"]]
    q = os.path.join(OUT, "PAIRED_READJUDICATION.md")
    with open(q, "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", q)
    print(f"\n{len(flips)} verdict change(s) between the two yardsticks")
    return 0


def _betainc_half(a, b, x):
    """Regularised incomplete beta I_x(a,b) by continued fraction (Lentz), enough
    for a two-sided t p-value at 19 df. No scipy on this machine's isolation path."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbeta = (math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))
    front = math.exp(math.log(x) * a + math.log(1 - x) * b - lbeta) / a
    f, c, d = 1.0, 1.0, 0.0
    for i in range(0, 300):
        m = i // 2
        if i == 0:
            num = 1.0
        elif i % 2 == 0:
            num = (m * (b - m) * x) / ((a + 2 * m - 1) * (a + 2 * m))
        else:
            num = -((a + m) * (a + b + m) * x) / ((a + 2 * m) * (a + 2 * m + 1))
        d = 1.0 + num * d
        if abs(d) < 1e-30:
            d = 1e-30
        d = 1.0 / d
        c = 1.0 + num / c
        if abs(c) < 1e-30:
            c = 1e-30
        f *= c * d
        if abs(1.0 - c * d) < 1e-12:
            break
    return front * (f - 1.0)


if __name__ == "__main__":
    sys.exit(main())
