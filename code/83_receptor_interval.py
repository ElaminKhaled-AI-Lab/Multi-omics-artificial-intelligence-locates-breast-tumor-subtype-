#!/usr/bin/env python3
"""
Project 2, stage 83 - THE TRIPLE-NEGATIVE COUNT AS A TWO-SIDED INTERVAL.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md. Authorised by
pre-registration record 34, position 3.

THE LIMITATION THIS ANSWERS. Manuscript v7.0 says: "The 46 patients whose
receptor status is indeterminate are reported as a third state rather than
imputed, which makes the triple-negative count a lower bound." A lower bound is
weaker than the data supports, because both extremes are computable.

THIS STAGE IS NOT A CRITERION. It is enumeration over a stored table and it
cannot fail. Under this programme's refusal 23 a procedure with only one
possible answer is not a criterion and may not be presented as one. What it
does is replace a one-sided bound with a two-sided interval.

THE ARITHMETIC THAT MATTERS, AND THE TRAP IN IT. The naive upper bound adds all
46 indeterminate patients to the 77 confirmed, giving 123. That is wrong. A
patient with an indeterminate HER2 call but a RESOLVED POSITIVE oestrogen
receptor cannot be triple-negative under any resolution of the missing call.
Only the indeterminate patients whose every RESOLVED receptor is negative are
reachable, so the upper bound is 77 plus that subset, and this stage reports
the subset and the reason each excluded patient is excluded.

Usage:  python3 code/83_receptor_interval.py
"""
from __future__ import annotations

import csv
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
SRC = os.path.join(ROOT, "results", "68_receptor_label",
                   "RECEPTOR_LABEL_per_patient.tsv")
OUT = os.path.join(ROOT, "results", "83_receptor_interval")

POS = "Positive"
NEG = "Negative"
# Every string the stage 68 missing-code policy maps to missing, plus the empty
# cell. A value outside this set and outside {Positive, Negative} is a refusal,
# not a silent third category.
MISSING = {"", "[Not Available]", "[Not Evaluated]", "[Unknown]",
           "[Not Applicable]", "[Discrepancy]", "Indeterminate",
           "Equivocal", "[Pending]"}


def main() -> int:
    if os.path.exists(os.path.join(OUT, "RECEPTOR_INTERVAL.json")):
        print("refusing: artifact exists; a correction is a new run",
              file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)
    if not os.path.exists(SRC):
        print("refusing: %s absent" % SRC, file=sys.stderr)
        return 2

    rows = list(csv.DictReader(open(SRC), delimiter="\t"))
    n = len(rows)
    counts = {}
    for r in rows:
        counts[r["receptor_label"]] = counts.get(r["receptor_label"], 0) + 1

    confirmed = [r for r in rows if r["receptor_label"] == "TNBC"]
    indet = [r for r in rows if r["receptor_label"] == "INDETERMINATE"]
    non = [r for r in rows if r["receptor_label"] == "non-TNBC"]
    if len(confirmed) + len(indet) + len(non) != n:
        print("refusing: the three labels do not partition the table",
              file=sys.stderr)
        return 3

    reachable, blocked, unexpected = [], [], []
    for r in indet:
        # her2_resolved is stage 68's immunohistochemistry call with its FISH
        # rescue already applied; it is the receptor state to read, not the raw
        # her2_status_by_ihc column.
        calls = {"er": r["er_status_by_ihc"].strip(),
                 "pr": r["pr_status_by_ihc"].strip(),
                 "her2": r["her2_resolved"].strip()}
        bad = {k: v for k, v in calls.items()
               if v not in MISSING and v not in (POS, NEG)}
        if bad:
            unexpected.append({"patient": r["patient"], "values": bad})
            continue
        pos = sorted(k for k, v in calls.items() if v == POS)
        unresolved = sorted(k for k, v in calls.items() if v in MISSING)
        rec = {"patient": r["patient"],
               "resolved_positive": pos,
               "unresolved": unresolved,
               "pam50": r["pam50_subtype_selected"]}
        (blocked if pos else reachable).append(rec)

    if unexpected:
        print("refusing: %d indeterminate patients carry a receptor value "
              "outside {Positive, Negative, missing}: %s"
              % (len(unexpected), unexpected[:3]), file=sys.stderr)
        json.dump({"unexpected": unexpected},
                  open(os.path.join(OUT, "UNEXPECTED_VALUES.json"), "w"),
                  indent=2)
        return 4

    lo = len(confirmed)
    hi = lo + len(reachable)

    # Which receptor is the one most often missing among the reachable set?
    by_missing = {}
    for rec in reachable:
        key = "+".join(rec["unresolved"]) or "(none)"
        by_missing[key] = by_missing.get(key, 0) + 1

    rep = {
        "stage": 83,
        "title": "the triple-negative count as a two-sided interval over the "
                 "indeterminate receptor calls",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/83_receptor_interval.py",
        "code_sha256_16": hashlib.sha256(
            open(SELF, "rb").read()).hexdigest()[:16],
        "source_table": "results/68_receptor_label/RECEPTOR_LABEL_per_patient.tsv",
        "source_sha256_16": hashlib.sha256(
            open(SRC, "rb").read()).hexdigest()[:16],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "preregistration": "preregistration/record-34.md",
            "declared_bar": "none; this stage is enumeration and cannot fail",
        },
        "this_is_not_a_criterion": (
            "refusal 23: a procedure with only one possible answer is not a "
            "criterion. This stage is arithmetic over a stored table and is "
            "reported as such"),
        "n_patients": n,
        "label_counts": counts,
        "interval": {
            "lower_bound": lo,
            "upper_bound": hi,
            "width": hi - lo,
            "lower_bound_definition": "patients whose oestrogen receptor, "
                                      "progesterone receptor and resolved "
                                      "HER2 call are all negative",
            "upper_bound_definition": "the lower bound plus every "
                                      "indeterminate patient whose every "
                                      "RESOLVED receptor is negative, so that "
                                      "some resolution of the missing calls "
                                      "would make the patient "
                                      "triple-negative",
            "as_a_fraction_of_the_cohort": {
                "lower": round(lo / n, 4), "upper": round(hi / n, 4)},
        },
        "the_naive_upper_bound_and_why_it_is_wrong": {
            "naive": lo + len(indet),
            "correct": hi,
            "difference": len(blocked),
            "reason": "an indeterminate patient with a resolved POSITIVE "
                      "receptor cannot be triple-negative under any "
                      "resolution of the missing call, so adding every "
                      "indeterminate patient overstates the bound by the "
                      "number of such patients",
        },
        "indeterminate_patients": {
            "n": len(indet),
            "n_reachable": len(reachable),
            "n_blocked_by_a_resolved_positive": len(blocked),
            "which_receptor_is_unresolved_among_the_reachable": by_missing,
            "blocked_by_which_positive_receptor": {
                k: sum(1 for r in blocked if "+".join(r["resolved_positive"]) == k)
                for k in sorted({"+".join(r["resolved_positive"])
                                 for r in blocked})},
            "reachable": reachable,
            "blocked": blocked,
        },
        "what_this_stage_does_NOT_establish": [
            "anything about which end of the interval is nearer the truth; no "
            "resolution of a missing receptor call is attempted and none is "
            "implied",
            "that the interval is a confidence interval; it is the exact range "
            "the data permits, with no sampling model",
            "anything about basal-like status; the programme's standing "
            "constraint that basal-like and triple-negative are different "
            "labels is unaffected",
        ],
    }
    with open(os.path.join(OUT, "RECEPTOR_INTERVAL.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("stage 83: %d patients, labels %s" % (n, counts))
    print("  triple-negative count interval: %d to %d (width %d)"
          % (lo, hi, hi - lo))
    print("  the naive upper bound would be %d; %d indeterminate patients "
          "carry a resolved positive receptor and cannot be triple-negative"
          % (lo + len(indet), len(blocked)))
    print("  unresolved receptor among the reachable: %s" % by_missing)
    return 0


if __name__ == "__main__":
    sys.exit(main())
