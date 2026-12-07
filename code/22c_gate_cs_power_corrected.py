#!/usr/bin/env python3
"""
Project 2, stage 22c - GATE C-S POWER COMPUTATION, CORRECTED RUN. No criterion is fixed here.

Refusal 23 as amended (pre-registration record 15) forbids fixing a criterion's
threshold before the null distribution at the applicable sample size is known.
Gate C-S (survival as time-to-event, pre-registration record 15 ruling 4) therefore
cannot be specified until this runs. This script produces the null and nothing
else: it states no verdict and licenses nothing.

WHAT IS MEASURED
----------------
N1  Harrell's C under NO SIGNAL, with the real censoring pattern and the real
    site-grouped folds, on PURE RANDOM features put through the identical
    pipeline the gate will use: in-fold univariate Cox score screen from 5000
    random features to k, in-fold standardisation, ridge Cox, pooled
    out-of-fold risk score, one C over the whole cohort.
    Two widths: k per single modality, and 6k for a concatenation.

N2  Outcome-permutation null on the REAL expression features: the (time, event)
    pairs permuted JOINTLY across patients, which destroys association with the
    predictors while preserving every feature's structure and the censoring
    distribution. Confirms the real-feature pipeline returns null when the
    association is removed.

N3  Instrument validation, via code/coxlib.py's own pre-flight: our gradient
    norm against its own first-order condition (< 1e-8, depending on no other
    software) AND agreement with lifelines fitted at precision 1e-12 (< 1e-6).

WHY THIS RUN SUPERSEDES STAGE 22.
    Stage 22 implemented the risk set by ROW index in the time-sorted array,
    which drops any observation sharing an event's time but sorting before it.
    The Cox convention includes every observation with t_j >= t_i. In this
    cohort **11 censored rows sit at exactly an event time, across 10 of the 66
    event times**, so stage 22's risk sets were wrong for 15 % of event times -
    measured effect on coefficients 7.4e-05, small but real. The estimator is
    now shared with Gate C-S through code/coxlib.py (Efron ties, correct risk
    set), because a gate and the null it reads its bar from must be the same
    pipeline. Stage 22's numbers are NOT edited; they stand in their own
    directory with an amendment pointing here.

N4  The arithmetic: events, events per fold, and events per candidate variable.

Reads Project 1 matrices READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/22_gate_cs_power.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
import numpy as np
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings("ignore")

CFG = {
  "variance_prefilter_per_modality": 5000,
  "features_per_modality_k": 10,          # events-per-variable arithmetic, see N4
  "n_modalities_in_concat": 6,
  "ridge_penalty": 1.0,
  "n1_draws": 200,
  "n2_draws": 100,
  "seed": 20261122,
}
XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")

import sys as _sys, os as _os
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from coxlib import (cox_ridge_fit, cox_score_univariate, harrell_c, validate,
                    breslow_agrees_here)

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    out = os.path.join(root, "results", "22c_gate_cs_power_corrected"); os.makedirs(out, exist_ok=True)

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n0 = len(cohort)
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
    keep = [i for i, p in enumerate(cohort) if p in surv and surv[p][0] > 0]
    pats = [cohort[i] for i in keep]
    T = np.array([surv[p][0] for p in pats], dtype=float)
    E = np.array([surv[p][1] for p in pats], dtype=float)
    F = np.array([fold[p] for p in pats])
    n = len(pats)
    print(f"cohort {n0}; evaluable for time-to-event {n}; events {int(E.sum())}; "
          f"censored {int(n - E.sum())}")
    print(f"median follow-up {np.median(T):.0f} d, max {T.max():.0f} d")

    ci = np.array(imap["maps"]["expression_tumor"]["cohort_column_indices"])[keep]
    a = np.load(os.path.join(P1, "expression_tumor.npy"), mmap_mode="r")
    nR = a.shape[0]; var = np.empty(nR)
    for s in range(0, nR, 40000):
        blk = np.asarray(a[s:s+40000, :][:, ci], dtype=np.float32)
        var[s:s+blk.shape[0]] = np.nanvar(blk, axis=1)
    var[~np.isfinite(var)] = -1
    sel = np.argsort(-var)[:CFG["variance_prefilter_per_modality"]]; sel.sort()
    XE = np.asarray(a[sel, :][:, ci], dtype=np.float32).T
    XE = np.where(np.isfinite(XE), XE, np.nanmedian(XE, axis=0))
    print(f"expression {XE.shape} (variance-prefiltered, label-free)")

    K = CFG["features_per_modality_k"]; LAM = CFG["ridge_penalty"]

    def pipeline(X, t, e, k):
        """the exact pipeline Gate C-S will use: in-fold screen, in-fold scale,
        ridge Cox, pooled out-of-fold risk, one Harrell's C over the cohort."""
        oof = np.full(len(t), np.nan)
        for f in sorted(set(F)):
            tr, te = F != f, F == f
            if e[tr].sum() < 2 or te.sum() == 0: continue
            s = cox_score_univariate(X[tr], t[tr], e[tr])
            idx = np.argsort(-s)[:min(k, X.shape[1])]
            sc = StandardScaler().fit(X[tr][:, idx])
            A, B = sc.transform(X[tr][:, idx]), sc.transform(X[te][:, idx])
            b = cox_ridge_fit(A, t[tr], e[tr], LAM)
            oof[te] = B @ b
        ok = ~np.isnan(oof)
        return harrell_c(oof[ok], t[ok], e[ok])

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "stage": "22c - Gate C-S power computation, corrected run",
           "states_no_verdict": "this script fixes no criterion and licenses nothing; it exists "
                                "so that refusal 23 (amended) can be satisfied before Gate C-S "
                                "is specified",
           "config": CFG,
           "survival_source": {"path": sp, "md5": md5,
                               "note": "read-only; not acquired by this programme"},
           "cohort": {"harmonised": n0, "evaluable_time_to_event": n,
                      "events": int(E.sum()), "censored": int(n - E.sum()),
                      "median_followup_days": float(np.median(T)),
                      "max_followup_days": float(T.max())}}

    # ---- N4 arithmetic ----------------------------------------------------
    perfold = {int(f): {"n": int((F == f).sum()), "events": int(E[F == f].sum())}
               for f in sorted(set(F))}
    rep["N4_arithmetic"] = {
        "events_per_fold": perfold,
        "smallest_fold_event_count": min(v["events"] for v in perfold.values()),
        "events_per_variable_single_modality": round(float(E.sum()) / K, 2),
        "events_per_variable_concatenation":
            round(float(E.sum()) / (K * CFG["n_modalities_in_concat"]), 2),
        "reading": "with this many events the number of covariates a Cox model may honestly "
                   "carry is small; k was set from this arithmetic, not from performance"}
    print("\n=== N4 arithmetic ===")
    for f, v in perfold.items(): print(f"  fold {f}: n={v['n']:>4} events={v['events']:>3}")
    print(f"  events per variable: single {rep['N4_arithmetic']['events_per_variable_single_modality']}, "
          f"concat {rep['N4_arithmetic']['events_per_variable_concatenation']}")

    # ---- N3 instrument validation (coxlib pre-flight) --------------------
    print("\n=== N3 instrument validation ===")
    V = validate()
    for kk in ("our_gradient_norm", "max_abs_coef_difference",
               "max_abs_concordance_difference", "verdict"):
        print(f"  {kk}: {V.get(kk)}")
    if V.get("verdict") != "AGREES":
        print("refusing: estimators not validated", file=sys.stderr); return 5
    rng = np.random.default_rng(CFG["seed"])
    _chk = breslow_agrees_here(StandardScaler().fit_transform(rng.normal(size=(n, 10))),
                               T, E, CFG["ridge_penalty"])
    print(f"  Efron vs row-indexed Breslow on the real outcome: "
          f"{_chk['max_abs_difference_efron_vs_breslow']:.3e} "
          f"(tied event times {_chk['tied_event_times']})")
    rep["N3_instrument_validation"] = V
    rep["N3b_efron_vs_stage22_breslow"] = dict(
        _chk, note="stage 22's risk set was taken by row index, which drops observations "
                   "sharing an event's time; this is the measured size of that defect")

    # ---- N1 no-signal null ------------------------------------------------
    print(f"\n=== N1 no-signal null, {CFG['n1_draws']} draws ===")
    N1 = {}
    for tag, p_in, k_in in (("single_modality", CFG["variance_prefilter_per_modality"], K),
                            ("concatenation", CFG["variance_prefilter_per_modality"]
                             * CFG["n_modalities_in_concat"], K * CFG["n_modalities_in_concat"])):
        cs = []
        for d in range(CFG["n1_draws"]):
            Xr = rng.normal(size=(n, p_in)).astype(np.float32)
            cs.append(pipeline(Xr, T, E, k_in))
            if (d + 1) % 50 == 0: print(f"  {tag}: {d+1}/{CFG['n1_draws']}")
        cs = np.array([c for c in cs if np.isfinite(c)])
        N1[tag] = {"draws": int(len(cs)), "mean": round(float(cs.mean()), 4),
                   "sd": round(float(cs.std(ddof=1)), 4),
                   "min": round(float(cs.min()), 4), "max": round(float(cs.max()), 4),
                   "p05": round(float(np.quantile(cs, 0.05)), 4),
                   "p95": round(float(np.quantile(cs, 0.95)), 4),
                   "p99": round(float(np.quantile(cs, 0.99)), 4)}
        print(f"  {tag}: mean {N1[tag]['mean']} sd {N1[tag]['sd']} "
              f"p95 {N1[tag]['p95']} max {N1[tag]['max']}")
    rep["N1_no_signal_null"] = {
        "design": "pure random-normal features through the identical pipeline, real censoring "
                  "pattern, real site-grouped folds, pooled out-of-fold risk score",
        "widths": N1,
        "reading": "any Gate C-S threshold must lie OUTSIDE these ranges, or the criterion "
                   "cannot distinguish signal from the evaluation design"}

    # ---- N2 outcome-permutation null on real features ---------------------
    print(f"\n=== N2 outcome-permutation null on real expression, {CFG['n2_draws']} draws ===")
    cs = []
    for d in range(CFG["n2_draws"]):
        o = rng.permutation(n)
        cs.append(pipeline(XE, T[o], E[o], K))
        if (d + 1) % 25 == 0: print(f"  {d+1}/{CFG['n2_draws']}")
    cs = np.array([c for c in cs if np.isfinite(c)])
    rep["N2_outcome_permutation_null"] = {
        "design": "(time, event) pairs permuted JOINTLY across patients on the REAL expression "
                  "matrix; destroys association, preserves feature covariance and the censoring "
                  "distribution",
        "draws": int(len(cs)), "mean": round(float(cs.mean()), 4),
        "sd": round(float(cs.std(ddof=1)), 4),
        "min": round(float(cs.min()), 4), "max": round(float(cs.max()), 4),
        "p95": round(float(np.quantile(cs, 0.95)), 4),
        "p99": round(float(np.quantile(cs, 0.99)), 4)}
    print(f"  mean {rep['N2_outcome_permutation_null']['mean']} "
          f"sd {rep['N2_outcome_permutation_null']['sd']} "
          f"p95 {rep['N2_outcome_permutation_null']['p95']} "
          f"max {rep['N2_outcome_permutation_null']['max']}")

    with open(os.path.join(out, "GATE_CS_POWER.json"), "w") as fh:
        json.dump(rep, fh, indent=1)
    print(f"\nwritten: {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
