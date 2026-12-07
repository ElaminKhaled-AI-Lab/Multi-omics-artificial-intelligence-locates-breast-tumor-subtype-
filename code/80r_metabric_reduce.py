#!/usr/bin/env python3
"""
Project 2, stage 80r - REDUCE the external allocation chunks and judge them.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md with amendment 1,
both written before any model was fitted.

THIS STAGE REFUSES TO JUDGE AN INCOMPLETE RUN. Every chunk's part file must be
present and every (draw, budget, arm) cell the pre-registration names must be
in it. A missing chunk is a refusal, not a smaller denominator, because a
median over the chunks that happened to finish is a median over a selected set
and this programme has a standing refusal against exactly that.

THE TWO DECLARED BARS, quoted from the pre-registration:

  "The allocation-rule claim replicates if, at a fixed total budget, the
   maximum minus the minimum accuracy across the three allocation rules
   exceeds the noise floor of 0.0162 in at least three of the four budgets."

  "The concatenation deficit replicates if arm E or arm P is below arm T at
   the same total budget by more than 0.0162, at the budget where the TCGA
   deficit was measured (b = 3000)."

Both are judged on the PRIMARY partition (random stratified five-fold, 20
draws). The grouped partition is reported beside it and may not select the
answer.

Usage:  python3 code/80r_metabric_reduce.py
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "80_metabric_external")
PARTS = os.path.join(OUT, "parts")

BUDGETS = [500, 1000, 2000, 3000]
ARMS = ["T", "P", "E"]
N_DRAWS = 20
NOISE_FLOOR = 0.0162
N_CHUNKS = 13


def median(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def sd(v):
    if len(v) < 2:
        return float("nan")
    m = sum(v) / len(v)
    return (sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** 0.5


def main() -> int:
    if os.path.exists(os.path.join(OUT, "METABRIC_ALLOCATION.json")):
        print("refusing: the reduced artifact already exists; a correction is "
              "a new run", file=sys.stderr)
        return 3

    cells = {}
    chunk_meta = []
    for k in range(1, N_CHUNKS + 1):
        p = os.path.join(PARTS, "PART_%d_of_%d.json" % (k, N_CHUNKS))
        if not os.path.exists(p):
            print("refusing: chunk %d of %d is absent, so this run is "
                  "incomplete; judging it would judge a selected subset of "
                  "the pre-registered cells" % (k, N_CHUNKS), file=sys.stderr)
            return 4
        d = json.load(open(p))
        chunk_meta.append({"chunk": k, "n_jobs": d["n_jobs_in_chunk"],
                           "code_sha256_16": d["code_sha256_16"],
                           "generated_utc": d["generated_utc"]})
        for key, v in d["results"].items():
            if key in cells:
                print("refusing: cell %s appears in more than one chunk"
                      % key, file=sys.stderr)
                return 4
            cells[key] = v

    shas = {c["code_sha256_16"] for c in chunk_meta}
    if len(shas) != 1:
        print("refusing: the chunks were produced by %d different versions of "
              "the code: %s" % (len(shas), sorted(shas)), file=sys.stderr)
        return 4

    missing = [("draw_%02d|b_%d|%s" % (d, b, a))
               for d in range(N_DRAWS) for b in BUDGETS for a in ARMS
               if "draw_%02d|b_%d|%s" % (d, b, a) not in cells]
    if missing:
        print("refusing: %d pre-registered cells are missing, first few %s"
              % (len(missing), missing[:5]), file=sys.stderr)
        return 4
    extra = [k for k in cells if k.startswith("draw_")]
    if len(extra) != N_DRAWS * len(BUDGETS) * len(ARMS):
        print("refusing: %d cells present, %d expected"
              % (len(extra), N_DRAWS * len(BUDGETS) * len(ARMS)),
              file=sys.stderr)
        return 4

    # --------------------------------------------------- per-budget summary
    acc = {(b, a): [cells["draw_%02d|b_%d|%s" % (d, b, a)]["accuracy"]
                    for d in range(N_DRAWS)]
           for b in BUDGETS for a in ARMS}

    per_budget = {}
    for b in BUDGETS:
        meds = {a: round(median(acc[(b, a)]), 4) for a in ARMS}
        # The span is computed PER DRAW and then summarised, not as a
        # difference of medians: a difference of medians is not a paired
        # quantity and has no spread of its own.
        per_draw_span = [max(cells["draw_%02d|b_%d|%s" % (d, b, a)]["accuracy"]
                             for a in ARMS)
                         - min(cells["draw_%02d|b_%d|%s" % (d, b, a)]["accuracy"]
                               for a in ARMS)
                         for d in range(N_DRAWS)]
        per_budget["b_%d" % b] = {
            "median_accuracy_per_arm": meds,
            "sd_accuracy_per_arm": {a: round(sd(acc[(b, a)]), 4)
                                    for a in ARMS},
            "span_of_medians": round(max(meds.values()) - min(meds.values()), 4),
            "per_draw_span_median": round(median(per_draw_span), 4),
            "per_draw_span_sd": round(sd(per_draw_span), 4),
            "per_draw_span_min": round(min(per_draw_span), 4),
            "per_draw_span_max": round(max(per_draw_span), 4),
            "n_draws_whose_span_exceeds_the_floor":
                sum(1 for s in per_draw_span if s > NOISE_FLOOR),
            "span_exceeds_floor_on_the_median_draw":
                median(per_draw_span) > NOISE_FLOOR,
        }

    # ----------------------------------------------------------- bar one
    n_budgets_over = sum(1 for b in BUDGETS
                         if per_budget["b_%d" % b][
                             "span_exceeds_floor_on_the_median_draw"])
    bar1 = "PASS" if n_budgets_over >= 3 else "FAIL"

    # ----------------------------------------------------------- bar two
    # Paired, per draw: arm T minus arm E and arm T minus arm P at b=3000.
    defs = {}
    for a in ("E", "P"):
        d3 = [cells["draw_%02d|b_3000|T" % d]["accuracy"]
              - cells["draw_%02d|b_3000|%s" % (d, a)]["accuracy"]
              for d in range(N_DRAWS)]
        defs["T_minus_%s_at_b3000" % a] = {
            "median": round(median(d3), 4), "sd": round(sd(d3), 4),
            "n_draws_positive": sum(1 for x in d3 if x > 0),
            "exceeds_floor_on_the_median_draw": median(d3) > NOISE_FLOOR,
        }
    bar2 = "PASS" if any(v["exceeds_floor_on_the_median_draw"]
                         for v in defs.values()) else "FAIL"

    # ------------------------------------------------------ the secondary
    gp = os.path.join(PARTS, "PART_grouped.json")
    grouped = None
    if os.path.exists(gp):
        g = json.load(open(gp))
        gr = {}
        for b in BUDGETS:
            vals = {a: g["results"]["b_%d|%s" % (b, a)]["accuracy"]
                    for a in ARMS}
            gr["b_%d" % b] = {
                "accuracy_per_arm": vals,
                "span": round(max(vals.values()) - min(vals.values()), 4),
                "span_exceeds_floor":
                    (max(vals.values()) - min(vals.values())) > NOISE_FLOOR,
                "T_minus_E": round(vals["T"] - vals["E"], 4),
                "T_minus_P": round(vals["T"] - vals["P"], 4),
            }
        grouped = {"fold_sizes": g["fold_sizes"], "per_budget": gr,
                   "n_budgets_whose_span_exceeds_the_floor":
                       sum(1 for b in BUDGETS
                           if gr["b_%d" % b]["span_exceeds_floor"]),
                   "this_partition_may_not_select_the_answer": True}

    prep = json.load(open(os.path.join(OUT, "METABRIC_PREPARE.json")))

    rep = {
        "stage": "80r",
        "title": "the allocation comparison on the external three-layer "
                 "cohort, reduced and judged",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/80r_metabric_reduce.py",
        "code_sha256_16": hashlib.sha256(
            open(SELF, "rb").read()).hexdigest()[:16],
        "chunk_code_sha256_16": sorted(shas)[0],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "amendment": "docs/STAGES_80_86_PREREG_AMENDMENT_1_2026-12-01.md",
            "preregistration": "preregistration/record-34.md",
            "written_before_any_model_was_fitted": True,
        },
        "cohort": {
            "source": "cbio_brca_metabric on the read-only store",
            "n": prep["analysis_set"]["n"],
            "class_counts": prep["endpoint"]["class_counts_in_the_analysis_set"],
            "layers": {k: v["n_columns"] for k, v in prep["layers"].items()},
            "zero_TCGA_identifiers": prep["analysis_set"][
                "zero_TCGA_identifiers"],
        },
        "noise_floor": NOISE_FLOOR,
        "completeness": {
            "n_chunks_required": N_CHUNKS, "n_chunks_present": len(chunk_meta),
            "n_cells_required": N_DRAWS * len(BUDGETS) * len(ARMS),
            "n_cells_present": len(extra),
            "chunks": chunk_meta,
        },
        "primary_partition": "random stratified five-fold, 20 draws, seed base "
                             "20261201",
        "per_budget": per_budget,
        "bar_one_allocation_span": {
            "verbatim": "The allocation-rule claim replicates if, at a fixed "
                        "total budget, the maximum minus the minimum accuracy "
                        "across the three allocation rules exceeds the noise "
                        "floor of 0.0162 in at least three of the four "
                        "budgets.",
            "n_budgets_over": n_budgets_over, "required": 3, "verdict": bar1,
        },
        "bar_two_concatenation_deficit": {
            "verbatim": "The concatenation deficit replicates if arm E or arm "
                        "P is below arm T at the same total budget by more "
                        "than 0.0162, at the budget where the TCGA deficit was "
                        "measured (b = 3000).",
            "paired_differences": defs, "verdict": bar2,
        },
        "secondary_partition_grouped_by_COHORT": grouped,
        "the_framing_constraint_that_binds_every_sentence_built_from_this": (
            "pre-registration refusal 63: a result here may not be called validation of "
            "the six-layer finding, in the abstract, a heading, a figure title "
            "or the conclusion. It bears on the budget-and-allocation claim "
            "under a three-layer restriction, on a different platform, against "
            "a differently derived label."),
        "what_this_stage_does_NOT_establish": [
            "that the six-layer result validates externally; three layers are "
            "not six",
            "that the TCGA numbers are reproduced; the platform, gene space, "
            "label derivation and population all differ, and every one of "
            "those differences works against reproducing an effect",
            "that any allocation rule is preferable to any other",
            "that a failure to replicate here means the effect is absent in "
            "this cohort; a cross-platform three-layer restriction is a "
            "harsher test and a negative is ambiguous in a way a positive is "
            "not",
        ],
    }
    with open(os.path.join(OUT, "METABRIC_ALLOCATION.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("stage 80r: n=%d external patients, three layers" % rep["cohort"]["n"])
    for b in BUDGETS:
        v = per_budget["b_%d" % b]
        print("  b=%-5d medians %s  per-draw span %.4f (sd %.4f, %d/%d draws "
              "above the floor)"
              % (b, v["median_accuracy_per_arm"], v["per_draw_span_median"],
                 v["per_draw_span_sd"],
                 v["n_draws_whose_span_exceeds_the_floor"], N_DRAWS))
    print("  bar one (allocation span): %s  (%d of 4 budgets, 3 required)"
          % (bar1, n_budgets_over))
    for k, v in defs.items():
        print("  %s median %+.4f (sd %.4f, positive in %d of %d draws)"
              % (k, v["median"], v["sd"], v["n_draws_positive"], N_DRAWS))
    print("  bar two (concatenation deficit): %s" % bar2)
    if grouped:
        print("  secondary grouped partition: %d of 4 budgets above the floor"
              % grouped["n_budgets_whose_span_exceeds_the_floor"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
