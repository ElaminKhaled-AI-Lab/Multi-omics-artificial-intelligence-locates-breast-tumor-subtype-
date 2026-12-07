#!/usr/bin/env python3
"""
Project 2, stage 22b - the THIRD null width Gate C-S needs, and why.

Stage 22 computed the no-signal null at two widths, both of which SELECT their
covariates from 5000 candidates inside the training fold. Those nulls are wide
precisely because selection from 5000 features inflates concordance: single
modality mean 0.5042 sd 0.0576 max 0.6668; concatenation mean 0.4965 sd 0.0612
max 0.7689.

Gate C-S's CS-1 positive control is NOT of that shape. It is two FIXED covariates
- pathologic stage and age - with no screening and no selection. Judging it
against a selection-inflated null would hold the control to a bar it has no
reason to clear, and could declare a resolvable endpoint unresolvable.

Refusal 23 as amended says the null must be computed at the sample size the
criterion will be applied to. This stage records the obvious extension, which the
programme had not written down: **also at the WIDTH, and with the same selection
rule.** A null borrowed across widths is a different criterion.

N5  No-signal null for p FIXED random covariates, no screening, real censoring,
    real site-grouped folds, same ridge Cox, same pooled out-of-fold Harrell's C.
    Computed for p = 2 (the CS-1 control's width) and p = 1 (the width of the
    degenerate k-means baseline, which is a single derived covariate).

Reads the survival table READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/22b_fixed_width_null.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
import numpy as np
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings("ignore")

CFG = {"widths": [1, 2], "n_draws": 400, "ridge_penalty": 1.0, "seed": 20261122}
XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")

import sys as _sys, os as _os
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from coxlib import cox_ridge_fit, harrell_c, validate

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    out = os.path.join(root, "results", "22c_gate_cs_power_corrected"); os.makedirs(out, exist_ok=True)

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]
    fold = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    sp = os.path.join(XENA, "TCGA-BRCA.survival.tsv.gz")
    md5 = hashlib.md5(open(sp, "rb").read()).hexdigest()
    surv = {}
    for r in csv.DictReader(gzip.open(sp, "rt"), delimiter="\t"):
        p = r["_PATIENT"]
        try: tt, ee = float(r["OS.time"]), int(r["OS"])
        except (ValueError, TypeError): continue
        if p not in surv or tt > surv[p][0]: surv[p] = (tt, ee)
    pats = [p for p in cohort if p in surv and surv[p][0] > 0]
    T = np.array([surv[p][0] for p in pats], float)
    E = np.array([surv[p][1] for p in pats], float)
    F = np.array([fold[p] for p in pats]); n = len(pats)
    V = validate()
    if V.get("verdict") != "AGREES":
        print("refusing: estimators not validated", file=sys.stderr); return 5
    print(f"evaluable {n}, events {int(E.sum())}; estimators validated "
          f"(gradient norm {V['our_gradient_norm']:.2e})")

    rng = np.random.default_rng(CFG["seed"])
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "stage": "22b - fixed-width no-signal null",
           "why": "CS-1's positive control is two FIXED covariates with no screening. Stage 22's "
                  "nulls select from 5000 candidates and are inflated by that selection, so they "
                  "are the wrong reference for it. A null borrowed across widths is a different "
                  "criterion.",
           "config": CFG, "survival_source": {"path": sp, "md5": md5},
           "cohort": {"evaluable": n, "events": int(E.sum())},
           "instrument_validation": V, "widths": {}}

    for p in CFG["widths"]:
        cs = []
        for d in range(CFG["n_draws"]):
            X = rng.normal(size=(n, p))
            oof = np.full(n, np.nan)
            for f in sorted(set(F)):
                tr, te = F != f, F == f
                if E[tr].sum() < 2 or te.sum() == 0: continue
                sc = StandardScaler().fit(X[tr])
                b = cox_ridge_fit(sc.transform(X[tr]), T[tr], E[tr], CFG["ridge_penalty"])
                oof[te] = sc.transform(X[te]) @ b
            ok = ~np.isnan(oof)
            c = harrell_c(oof[ok], T[ok], E[ok])
            if np.isfinite(c): cs.append(c)
        cs = np.array(cs)
        rep["widths"][f"p{p}_fixed_no_screening"] = {
            "draws": int(len(cs)), "mean": round(float(cs.mean()), 4),
            "sd": round(float(cs.std(ddof=1)), 4),
            "min": round(float(cs.min()), 4), "max": round(float(cs.max()), 4),
            "p95": round(float(np.quantile(cs, 0.95)), 4),
            "p99": round(float(np.quantile(cs, 0.99)), 4)}
        w = rep["widths"][f"p{p}_fixed_no_screening"]
        print(f"  p={p} fixed, no screening: mean {w['mean']} sd {w['sd']} "
              f"p95 {w['p95']} p99 {w['p99']} max {w['max']}")

    rep["reading"] = ("these nulls are the correct reference for criteria applied to a fixed, "
                      "unscreened covariate set. Stage 22's wider nulls remain the correct "
                      "reference for the screened omics baselines. Each criterion is judged "
                      "against the null of its OWN width and selection rule.")
    pth = os.path.join(out, "GATE_CS_POWER_FIXED_WIDTH.json")
    json.dump(rep, open(pth, "w"), indent=1)
    print("written:", pth)
    return 0

if __name__ == "__main__":
    sys.exit(main())
