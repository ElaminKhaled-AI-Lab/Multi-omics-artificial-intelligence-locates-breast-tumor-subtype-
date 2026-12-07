#!/usr/bin/env python3
"""
Project 2, stage 81 - THE LABEL-FREE FILTER MOVED INSIDE THE TRAINING FOLD.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md, written before this
ran. Authorised by pre-registration record 34, position 1.

THE LIMITATION THIS ANSWERS. Manuscript v7.0 says: "The label-free variance
filter is computed over the whole cohort rather than inside each training fold,
which cannot leak the outcome but does see every patient's features." That is
an argument, not a measurement. This stage measures it.

THE DECLARED BAR, quoted from the pre-registration:

  "The whole-cohort filter is not driving the result if every arm's accuracy
   moves by less than the noise floor of 0.0162 when the filter moves inside
   the fold, and the sign of the six-layer deficit is unchanged. If any arm
   moves by more than 0.0162, the fold-internal number becomes the number of
   record and the v7.0 figure is withdrawn."

HOW THE CONFOUND IS REMOVED. Both conditions run through the same function in
code/budgetlib.py with one boolean flipped, on the same partition, in the same
process. A difference between them cannot be a difference of implementation.

WHAT THIS STAGE CANNOT ESTABLISH. That no other step sees the whole cohort.
Three whole-cohort operations exist: the cohort definition itself, the
5,000-column variance prefilter addressed here, and the joins. Only the second
is tested. Standardisation and median imputation were already fold-internal.

Usage:  python3 code/81_fold_internal_filter.py
"""
from __future__ import annotations

import datetime
import hashlib
import importlib.util
import json
import os
import sys

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "81_fold_internal_filter")

_spec = importlib.util.spec_from_file_location(
    "budgetlib", os.path.join(ROOT, "code", "budgetlib.py"))
B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B)

# The three arms the abstract carries, with the number v7.0 prints for each.
# These are FIXTURES: the whole-cohort condition must reproduce them, and if it
# does not, this stage refuses rather than reporting a comparison between two
# numbers neither of which is the one on record.
ARMS = [
    ("T_b500", ["expression"], 500, "equal", 0.8958),
    ("E_b3000", B.LAYERS, 3000, "equal", 0.8428),
    ("P_b3000", B.LAYERS, 3000, "pooled", None),
]
FIXTURE_SOURCE = "results/56_matched_budget/MATCHED_BUDGET.json, " \
                 "protocol_B_site_grouped"


def main() -> int:
    if os.path.exists(os.path.join(OUT, "FOLD_INTERNAL_FILTER.json")):
        print("refusing: %s already holds an artifact; a correction is a new "
              "run" % OUT, file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)

    cohort, site, y, classes, imap = B.load_cohort(ROOT)
    print("cohort %d patients, %d site-grouped folds, %d classes"
          % (len(cohort), len(set(site)), len(classes)), flush=True)
    M = B.load_full_layers(ROOT, imap, cohort)
    for nm in B.LAYERS:
        print("  %-12s %s (unfiltered)" % (nm, M[nm].shape), flush=True)

    res, fixtures = {}, {}
    for name, layers, budget, rule, expect in ARMS:
        for inside in (False, True):
            k = "%s|%s" % (name, "fold_internal" if inside else "whole_cohort")
            res[k] = B.run_arm(M, y, site, layers, budget, rule, inside)
            print("  %-26s acc %.4f" % (k, res[k]["accuracy"]), flush=True)
        if expect is not None:
            got = res["%s|whole_cohort" % name]["accuracy"]
            fixtures[name] = {"expected": expect, "got": got,
                              "holds": abs(got - expect) < 1e-9}

    bad = [k for k, v in fixtures.items() if not v["holds"]]
    if bad:
        print("refusing: the whole-cohort condition did not reproduce the "
              "number on record for %s; this stage cannot compare a condition "
              "against a baseline it failed to reproduce" % bad,
              file=sys.stderr)
        json.dump({"fixtures_failed": fixtures, "results": res},
                  open(os.path.join(OUT, "FIXTURE_FAILURE.json"), "w"),
                  indent=2)
        return 4

    # ------------------------------------------------------------- verdict
    moves = {}
    for name, _, _, _, _ in ARMS:
        w = res["%s|whole_cohort" % name]["accuracy"]
        f = res["%s|fold_internal" % name]["accuracy"]
        moves[name] = {"whole_cohort": w, "fold_internal": f,
                       "delta_fold_internal_minus_whole": round(f - w, 4),
                       "abs_delta": round(abs(f - w), 4),
                       "inside_noise_floor": abs(f - w) < B.NOISE_FLOOR}
    def_w = (res["T_b500|whole_cohort"]["accuracy"]
             - res["E_b3000|whole_cohort"]["accuracy"])
    def_f = (res["T_b500|fold_internal"]["accuracy"]
             - res["E_b3000|fold_internal"]["accuracy"])
    all_inside = all(v["inside_noise_floor"] for v in moves.values())
    sign_same = (def_w > 0) == (def_f > 0)
    verdict = "PASS" if (all_inside and sign_same) else "FAIL"

    rep = {
        "stage": 81,
        "title": "the label-free variance filter recomputed inside each "
                 "training fold",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/81_fold_internal_filter.py",
        "code_sha256_16": hashlib.sha256(
            open(SELF, "rb").read()).hexdigest()[:16],
        "shared_machinery": "code/budgetlib.py",
        "shared_machinery_sha256_16": hashlib.sha256(
            open(os.path.join(ROOT, "code", "budgetlib.py"),
                 "rb").read()).hexdigest()[:16],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "preregistration": "preregistration/record-34.md",
            "written_before_this_stage_ran": True,
        },
        "declared_bar_verbatim": (
            "The whole-cohort filter is not driving the result if every arm's "
            "accuracy moves by less than the noise floor of 0.0162 when the "
            "filter moves inside the fold, and the sign of the six-layer "
            "deficit is unchanged. If any arm moves by more than 0.0162, the "
            "fold-internal number becomes the number of record and the v7.0 "
            "figure is withdrawn."),
        "noise_floor": B.NOISE_FLOOR,
        "partition": "site-grouped, splits_primary.tsv, unchanged",
        "n_patients": len(cohort),
        "n_folds": len(set(site.tolist())),
        "fixtures_against_the_record": {
            "source": FIXTURE_SOURCE, "checks": fixtures,
            "all_hold": not bad,
            "why_this_matters": "a comparison is only informative if the "
                                "baseline condition reproduces the published "
                                "number; otherwise the difference could be "
                                "the reimplementation",
        },
        "results": res,
        "movement_per_arm": moves,
        "six_layer_deficit": {
            "whole_cohort_filter": round(def_w, 4),
            "fold_internal_filter": round(def_f, 4),
            "sign_unchanged": sign_same,
            "definition": "transcriptome alone at b=500 minus equal "
                          "allocation at b=3000",
        },
        "verdict": verdict,
        "verdict_meaning": (
            "PASS: moving the label-free filter inside the fold changes no arm "
            "by as much as the noise floor and does not change the deficit's "
            "sign, so the limitation v7.0 names does not drive the result. "
            "FAIL: it does, and the fold-internal numbers replace the v7.0 "
            "numbers under pre-registration refusal 67."),
        "what_this_stage_does_NOT_establish": [
            "that no other step sees the whole cohort; the cohort definition "
            "and the joins still do, and are not tested here",
            "that the fold-internal filter is the better choice; it is the "
            "stricter one, and this stage measures what the stricter choice "
            "costs",
            "anything about the other partitions; only the site-grouped one "
            "was run",
        ],
    }
    with open(os.path.join(OUT, "FOLD_INTERNAL_FILTER.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("\nstage 81 verdict: %s" % verdict)
    for nm, v in moves.items():
        print("  %-10s whole %.4f -> fold-internal %.4f  (delta %+.4f, %s)"
              % (nm, v["whole_cohort"], v["fold_internal"],
                 v["delta_fold_internal_minus_whole"],
                 "inside the floor" if v["inside_noise_floor"]
                 else "OUTSIDE the floor"))
    print("  deficit %.4f -> %.4f" % (def_w, def_f))
    return 0


if __name__ == "__main__":
    sys.exit(main())
