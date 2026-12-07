#!/usr/bin/env python3
"""
Project 2, stage 26 - PROGRAMME-WIDE CRITERION AUDIT.

Six of the refusals that caught this programme's eight ill-specified criteria did
not exist when the early gates were fixed. Nobody has re-checked Gate 0, Gate L,
Gate D, Gate D2, X-prime, X-double-prime, X, X-R, X-C or X-C2 against them.
This stage does that mechanically, flags what needs a human read, and takes no
view on any gene or patient.

WHAT IS CHECKED, per verdict-bearing artifact
---------------------------------------------
A  refusal 23: does the artifact carry a CONTROL - a named transformation that
   would have made the criterion fail - in the same artifact?
B  refusal 23 amended: is a NULL DISTRIBUTION reported, with the sample size it
   was computed at?
C  refusal 23 third amendment: where both a threshold and a null are reported, is
   the threshold outside the null ON THE FAILING SIDE? Flagged for a human read
   because which side fails depends on the criterion's direction.
D  refusal 29: any NON-FINITE or null value sitting under a verdict-bearing key -
   a verdict derived from a quantity the run failed to compute.
E  refusal 27: is there an endpoint-admissibility statement?
F  refusal 28: is there a resolution statement or positive control?
G  does the artifact already carry an AMENDMENT, and is it marked SUPERSEDED?

This stage FLAGS; it does not adjudicate. Pre-registration record 20 adjudicates.
Reads only inside Project_2/results. Writes only inside Project_2.
Usage:  python3 code/26_programme_audit.py
"""
from __future__ import annotations
import json, math, os, sys, datetime

CONTROL_WORDS = ("control", "falsif", "power", "permut", "random", "null", "shuffl",
                 "baseline", "matched", "synthetic", "injected", "placebo")
NULL_WORDS = ("null", "permut", "random", "draws", "p95", "p99")
THRESH_WORDS = ("bar", "threshold", "fail_if", "pass_if", "fail_at", "must_be",
                "_min", "_max", "at_or_above", "at_or_below", "below", "above", "target")
ADMISS_WORDS = ("admissib", "inadmissib", "determines", "leading_axis", "provenance")
RESOL_WORDS = ("resolution", "resolved", "unresolv", "positive_control", "detect",
               "power_to_detect", "recovered")

def leaves(o, path=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from leaves(v, f"{path}/{k}")
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from leaves(v, f"{path}[{i}]")
    else:
        yield path, o

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    R = os.path.join(root, "results")
    out = os.path.join(R, "26_programme_audit"); os.makedirs(out, exist_ok=True)

    arts = []
    for dp, _, fns in os.walk(R):
        for fn in sorted(fns):
            if fn.endswith(".json"):
                arts.append(os.path.join(dp, fn))
    arts.sort()

    rows = []
    for p in arts:
        rel = os.path.relpath(p, R)
        try:
            d = json.load(open(p))
        except Exception as e:
            rows.append({"artifact": rel, "unreadable": str(e)[:120]}); continue
        L = list(leaves(d))
        keys = [k for k, _ in L]
        klow = " ".join(keys).lower()
        verdicts = {k: v for k, v in L if "verdict" in k.lower().split("/")[-1]}
        if not verdicts:
            continue
        nonfinite = []
        for k, v in L:
            if v is None:
                nonfinite.append((k, None))
            elif isinstance(v, float) and not math.isfinite(v):
                nonfinite.append((k, str(v)))
        thresholds = [k for k, v in L
                      if isinstance(v, (int, float)) and not isinstance(v, bool)
                      and any(w in k.lower() for w in THRESH_WORDS)]
        row = {
          "artifact": rel,
          "n_verdict_fields": len(verdicts),
          "verdicts": {k.lstrip("/"): (v if isinstance(v, str) else str(v))[:110]
                       for k, v in list(verdicts.items())[:8]},
          "A_has_control_language": any(w in klow for w in CONTROL_WORDS),
          "B_has_null_distribution": any(w in klow for w in NULL_WORDS),
          "C_threshold_keys": len(thresholds),
          "D_nonfinite_or_null_leaves": len(nonfinite),
          "D_examples": [k.lstrip("/") for k, _ in nonfinite[:6]],
          "E_admissibility_language": any(w in klow for w in ADMISS_WORDS),
          "F_resolution_language": any(w in klow for w in RESOL_WORDS),
          "G_has_amendment": any(k.lstrip("/").upper().startswith("AMENDMENT") for k in keys),
          "G_marked_superseded": "supersed" in json.dumps(d).lower(),
        }
        flags = []
        if row["C_threshold_keys"] and not row["A_has_control_language"]:
            flags.append("A: thresholds but no control language (refusal 23)")
        if row["C_threshold_keys"] and not row["B_has_null_distribution"]:
            flags.append("B: thresholds but no null distribution (refusal 23 amended)")
        if row["A_has_control_language"] and row["B_has_null_distribution"]:
            flags.append("C: has a null - needs a human read for WHICH SIDE the "
                         "threshold falls on (refusal 23 third amendment)")
        if row["D_nonfinite_or_null_leaves"]:
            flags.append(f"D: {row['D_nonfinite_or_null_leaves']} non-finite/null leaves "
                         "(refusal 29)")
        if not row["E_admissibility_language"]:
            flags.append("E: no endpoint-admissibility statement (refusal 27)")
        if not row["F_resolution_language"]:
            flags.append("F: no resolution statement or positive control (refusal 28)")
        row["flags"] = flags
        row["priority"] = ("none" if not flags else
                           "high" if any(f.startswith(("A:", "D:")) for f in flags) else
                           "medium")
        rows.append(row)

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "stage": "26 - programme-wide criterion audit",
      "scope": f"{len(arts)} json artifacts scanned, {len(rows)} carry a verdict field",
      "what_this_is": "a mechanical FLAGGING pass against refusals 23 (and its three "
                      "amendments), 27, 28 and 29. It adjudicates nothing: keyword presence is "
                      "not evidence that a control was adequate, and keyword absence is not "
                      "evidence that none was run. Pre-registration record 20 adjudicates.",
      "known_limitation": "this audit cannot tell a real control from the word 'control', nor "
                          "which side of a null a threshold must fall on. Every flag needs a "
                          "human read, and that is the point of producing the list.",
      "artifacts": rows}
    byp = {}
    for r in rows:
        byp.setdefault(r.get("priority", "none"), []).append(r["artifact"])
    rep["summary_by_priority"] = {k: v for k, v in sorted(byp.items())}
    json.dump(rep, open(os.path.join(out, "PROGRAMME_AUDIT.json"), "w"), indent=1)

    print(f"{len(arts)} artifacts scanned, {len(rows)} carry a verdict\n")
    for r in rows:
        if "unreadable" in r: continue
        pr = r["priority"]
        if pr == "none": continue
        print(f"[{pr.upper():6s}] {r['artifact']}")
        for f in r["flags"]:
            print(f"          - {f}")
        if r["D_examples"]:
            print(f"          non-finite/null at: {', '.join(r['D_examples'][:4])}")
    print(f"\nwritten: {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
