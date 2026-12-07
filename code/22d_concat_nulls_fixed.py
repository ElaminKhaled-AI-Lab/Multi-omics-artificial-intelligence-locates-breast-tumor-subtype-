#!/usr/bin/env python3
"""
Project 2, stage 22d - the CONCATENATION nulls, recomputed with the fixed
optimiser, at the two widths Gate C-S will report.

WHY. Stage 22c's concatenation null was computed with plain Newton-Raphson. On
this cohort's real concatenated baseline that optimiser DIVERGES: 60 covariates
against 66 events, |coefficient| reaching 97.6 and a gradient norm of 759 before
overflowing to non-finite, which Gate C-S's first run reported as a nan and - a
reporting defect of its own - printed as "within null". The optimiser is now a
damped Newton with step-halving on the penalised log-likelihood (code/coxlib.py).

Measured consequence, 2026-11-22:
  single modality, p = 10 : 30 draws, max |C_new - C_old| = 0.000e+00
                            -> stage 22c's single-modality null and its bar STAND
  concatenation,  p = 60 : 12 draws, max |C_new - C_old| = 1.064e-01
                            -> stage 22c's concatenation null is INVALID; it
                               characterised a diverging optimiser, not the
                               pipeline, and is recomputed here.

TWO WIDTHS, both declared from the event count and not from performance:
  p = 60  (k = 10 per modality) - what stage 23 first attempted. 1.1 events per
          variable. Reported with its convergence status, never as a bare number.
  p = 12  (k = 2 per modality)  - 5.5 events per variable, the widest
          concatenation this event count supports on the usual rule of thumb.

Reads the survival table READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/22d_concat_nulls_fixed.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
import numpy as np
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coxlib import cox_ridge_fit, cox_score_univariate, harrell_c, validate

CFG = {"per_modality_prefilter": 5000, "n_modalities": 6,
       "widths_k_per_modality": [10, 2], "n_draws": 200,
       "ridge_penalty": 1.0, "seed": 20261122}
XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    out = os.path.join(root, "results", "22c_gate_cs_power_corrected")
    os.makedirs(out, exist_ok=True)

    V = validate()
    if V.get("verdict") != "AGREES":
        print("refusing: estimators not validated", file=sys.stderr); return 5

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
    print(f"evaluable {n}, events {int(E.sum())}; estimators validated "
          f"(gradient norm {V['our_gradient_norm']:.2e})")

    rng = np.random.default_rng(CFG["seed"])
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "stage": "22d - concatenation nulls, fixed optimiser",
           "supersedes": "the 'concatenation' entry of stage 22c's N1_no_signal_null, which was "
                         "computed with a diverging plain Newton; measured difference up to "
                         "0.1064 in Harrell's C over 12 paired draws",
           "single_modality_null_unaffected": "30 paired draws at p=10, max |difference| "
                                              "0.000e+00, so stage 22c's single-modality bar "
                                              "0.6243 stands unchanged",
           "config": CFG, "survival_source": {"path": sp, "md5": md5},
           "instrument_validation": V,
           "cohort": {"evaluable": n, "events": int(E.sum())}, "widths": {}}

    for k in CFG["widths_k_per_modality"]:
        p_total = k * CFG["n_modalities"]
        cs = []; nonconv = 0; fits = 0
        for d in range(CFG["n_draws"]):
            parts = [rng.normal(size=(n, CFG["per_modality_prefilter"])).astype(np.float32)
                     for _ in range(CFG["n_modalities"])]
            oof = np.full(n, np.nan)
            for f in sorted(set(F)):
                tr, te = F != f, F == f
                if E[tr].sum() < 2 or te.sum() == 0: continue
                Ptr, Pte = [], []
                for X in parts:
                    s = cox_score_univariate(X[tr], T[tr], E[tr])
                    idx = np.argsort(-s)[:k]
                    sc = StandardScaler().fit(X[tr][:, idx])
                    Ptr.append(sc.transform(X[tr][:, idx]))
                    Pte.append(sc.transform(X[te][:, idx]))
                A = np.hstack(Ptr); B = np.hstack(Pte)
                b, info = cox_ridge_fit(A, T[tr], E[tr], CFG["ridge_penalty"],
                                        return_info=True)
                fits += 1
                if not info["converged"]: nonconv += 1
                oof[te] = B @ b
            ok = ~np.isnan(oof)
            c = harrell_c(oof[ok], T[ok], E[ok]) if ok.sum() else float("nan")
            if np.isfinite(c): cs.append(c)
            if (d + 1) % 50 == 0:
                print(f"  p={p_total}: {d+1}/{CFG['n_draws']} "
                      f"(non-converged fits {nonconv}/{fits})")
        cs = np.array(cs)
        rep["widths"][f"concat_k{k}_p{p_total}"] = {
            "k_per_modality": k, "p_total": p_total,
            "events_per_variable": round(float(E.sum()) / p_total, 2),
            "draws": int(len(cs)), "non_converged_fits": nonconv, "total_fits": fits,
            "mean": round(float(cs.mean()), 4), "sd": round(float(cs.std(ddof=1)), 4),
            "min": round(float(cs.min()), 4), "max": round(float(cs.max()), 4),
            "p95": round(float(np.quantile(cs, 0.95)), 4),
            "p99": round(float(np.quantile(cs, 0.99)), 4)}
        w = rep["widths"][f"concat_k{k}_p{p_total}"]
        print(f"  p={p_total} (k={k}, {w['events_per_variable']} events/variable): "
              f"mean {w['mean']} sd {w['sd']} p95 {w['p95']} p99 {w['p99']} max {w['max']}; "
              f"non-converged fits {nonconv}/{fits}")

    pth = os.path.join(out, "GATE_CS_POWER_CONCAT_FIXED.json")
    json.dump(rep, open(pth, "w"), indent=1)
    print("written:", pth)
    return 0

if __name__ == "__main__":
    sys.exit(main())
