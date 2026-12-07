#!/usr/bin/env python3
"""
Project 2, stage 82 - THE ALLOCATION SPAN WITH THE TRANSCRIPTOME REMOVED.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md, written before this
ran. Authorised by pre-registration record 34, position 3.

THE LIMITATION THIS ANSWERS. Manuscript v7.0 says: "The subtype endpoint is
expression-derived, so an expression layer predicting it well is partly
circular, and the five-class endpoint reduces but does not remove this." If
the allocation effect were an artifact of that circularity, it should vanish
once the layer that generated the label is removed from the predictors.

THE DECLARED BAR, quoted from the pre-registration:

  "The budget effect is not an artifact of the expression-derived endpoint if
   |accuracy(E5) - accuracy(P5)| exceeds the noise floor of 0.0162 at both
   budgets. At one budget only, the finding is reported as holding at that
   budget and not the other. At neither, the circularity objection stands as
   v7.0 states it and the Limitations paragraph keeps it."

JUDGED ON THE CONVENTION OF THE NUMBERS IT IS COMPARED WITH. Stage 56 applied
the variance prefilter once over the whole cohort, so the primary condition
here does the same. The fold-internal condition is run as well and reported,
because stage 81 showed the two differ by less than the noise floor and a
reader should be able to see that here too.

WHAT THIS STAGE CANNOT ESTABLISH. That the endpoint is non-circular; the label
remains expression-derived and this stage removes expression from the
predictors, not from the label's provenance. That the five remaining layers
carry a clinically useful signal: absolute accuracy here is expected to fall
well below the transcriptome's and is not the quantity of interest.

Usage:  python3 code/82_allocation_without_transcriptome.py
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
OUT = os.path.join(ROOT, "results", "82_allocation_no_expression")

_spec = importlib.util.spec_from_file_location(
    "budgetlib", os.path.join(ROOT, "code", "budgetlib.py"))
B = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B)

FIVE = ["methylation", "cnv", "mutation", "mirna", "rppa"]
BUDGETS = [500, 3000]


def main() -> int:
    if os.path.exists(os.path.join(OUT, "ALLOCATION_NO_EXPRESSION.json")):
        print("refusing: %s already holds an artifact; a correction is a new "
              "run" % OUT, file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)

    cohort, site, y, classes, imap = B.load_cohort(ROOT)
    M = B.load_full_layers(ROOT, imap, cohort)
    print("cohort %d, five layers without the transcriptome: %s"
          % (len(cohort), ", ".join(FIVE)), flush=True)

    res = {}
    for b in BUDGETS:
        for rule, nm in (("equal", "E5"), ("pooled", "P5")):
            for inside in (False, True):
                k = "%s|b_%d|%s" % (nm, b,
                                    "fold_internal" if inside
                                    else "whole_cohort")
                res[k] = B.run_arm(M, y, site, FIVE, b, rule, inside)
                print("  %-30s acc %.4f" % (k, res[k]["accuracy"]), flush=True)

    spans = {}
    for b in BUDGETS:
        for cond in ("whole_cohort", "fold_internal"):
            e = res["E5|b_%d|%s" % (b, cond)]["accuracy"]
            p = res["P5|b_%d|%s" % (b, cond)]["accuracy"]
            spans["b_%d|%s" % (b, cond)] = {
                "E5": e, "P5": p, "span": round(abs(e - p), 4),
                "exceeds_noise_floor": abs(e - p) > B.NOISE_FLOOR}

    primary = [spans["b_%d|whole_cohort" % b] for b in BUDGETS]
    n_pass = sum(1 for s in primary if s["exceeds_noise_floor"])
    if n_pass == len(BUDGETS):
        verdict = "PASS"
        meaning = ("the allocation rule alone moves accuracy by more than the "
                   "noise floor at both budgets with the transcriptome absent, "
                   "so the budget effect is not an artifact of the "
                   "expression-derived endpoint")
    elif n_pass == 1:
        verdict = "PARTIAL"
        b_ok = [b for b, s in zip(BUDGETS, primary)
                if s["exceeds_noise_floor"]]
        meaning = ("the span exceeds the noise floor at budget %s and not at "
                   "the other, so the finding is reported as holding at that "
                   "budget only" % b_ok)
    else:
        verdict = "FAIL"
        meaning = ("the span is inside the noise floor at both budgets with "
                   "the transcriptome absent, so this stage does not separate "
                   "the budget effect from the endpoint's circularity and the "
                   "limitation stands as manuscript v7.0 states it")

    rep = {
        "stage": 82,
        "title": "the allocation span over the five layers that did not "
                 "generate the endpoint",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/82_allocation_without_transcriptome.py",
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
            "The budget effect is not an artifact of the expression-derived "
            "endpoint if |accuracy(E5) - accuracy(P5)| exceeds the noise floor "
            "of 0.0162 at both budgets. At one budget only, the finding is "
            "reported as holding at that budget and not the other. At neither, "
            "the circularity objection stands as v7.0 states it and the "
            "Limitations paragraph keeps it."),
        "noise_floor": B.NOISE_FLOOR,
        "layers": FIVE,
        "layer_removed": "expression",
        "why_removed": "the five-class endpoint is derived from expression, so "
                       "removing expression from the predictors removes the "
                       "channel through which the endpoint's derivation could "
                       "produce the effect",
        "budgets": BUDGETS,
        "partition": "site-grouped, splits_primary.tsv, unchanged",
        "primary_condition": "whole_cohort variance prefilter, which is the "
                             "convention of the stage 56 numbers this is "
                             "compared with",
        "results": res,
        "spans": spans,
        "verdict": verdict,
        "verdict_meaning": meaning,
        "what_this_stage_does_NOT_establish": [
            "that the endpoint is non-circular; the label is still "
            "expression-derived and only the predictors changed",
            "that these five layers carry a clinically useful signal; the "
            "absolute accuracies here are far below the transcriptome's and "
            "are not the quantity of interest",
            "that any allocation rule is preferable to any other",
        ],
    }
    with open(os.path.join(OUT, "ALLOCATION_NO_EXPRESSION.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("\nstage 82 verdict: %s" % verdict)
    for k in sorted(spans):
        s = spans[k]
        print("  %-26s E5 %.4f  P5 %.4f  span %.4f  %s"
              % (k, s["E5"], s["P5"], s["span"],
                 "above the floor" if s["exceeds_noise_floor"]
                 else "inside the floor"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
