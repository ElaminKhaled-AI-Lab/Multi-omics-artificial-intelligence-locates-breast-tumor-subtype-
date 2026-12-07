#!/usr/bin/env python3
"""
Project 2, stage 18b - DIAGNOSTIC. Why did Gate C's CC-2 power declaration fire
on endpoint E2 (permuted AUROC max 0.7066 against a 0.60 bar)?

Hypothesis: with 165 evaluable patients and 46 events spread over 5 SITE-GROUPED
folds, the per-fold event rate varies a lot. Pooling out-of-fold predicted
probabilities across folds then makes the pooled score partly a record of FOLD
MEMBERSHIP, which correlates with the fold's event rate - so a pooled-OOF AUROC
can be well above chance even when the label is permuted.

If that is the cause, the fix is an evaluation design change (average AUROC
WITHIN folds instead of pooling across them), not a model change. Either way the
NO VERDICT on E2 stands; this file only supplies the pre-registration record with the facts.

Changes no verdict.
"""
from __future__ import annotations
import csv, gzip, json, os, sys
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")
FY = 1825

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    H = os.path.join(root, "results", "01_harmonise")
    out = os.path.join(root, "results", "18_gate_c")
    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n = len(cohort)
    fold = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    folds = np.array([fold[p] for p in cohort])

    surv = {}
    with gzip.open(os.path.join(XENA, "TCGA-BRCA.survival.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            p = r["_PATIENT"]
            try: t, e = float(r["OS.time"]), int(r["OS"])
            except (ValueError, TypeError): continue
            if p not in surv or t > surv[p][0]: surv[p] = (t, e)
    E2 = np.full(n, np.nan)
    for i, p in enumerate(cohort):
        if p not in surv: continue
        t, e = surv[p]
        if e == 1 and t <= FY: E2[i] = 1.0
        elif t > FY: E2[i] = 0.0

    m = ~np.isnan(E2); y = E2[m]; f = folds[m]
    rep = {"status": "DIAGNOSTIC ONLY. Gate C's NO VERDICT on E2 stands.",
      "evaluable": int(m.sum()), "events": int(y.sum()),
      "excluded_by_the_five_year_binarisation": int((~m).sum()),
      "why_excluded": "censored before 1825 days with no event, so five-year status is unknown",
      "per_fold": {}}
    for k in sorted(set(f)):
        rep["per_fold"][int(k)] = {"n": int((f == k).sum()),
                                   "events": int(y[f == k].sum()),
                                   "event_rate": round(float(y[f == k].mean()), 4)}
    rates = [v["event_rate"] for v in rep["per_fold"].values()]
    rep["event_rate_spread"] = {"min": round(min(rates), 4), "max": round(max(rates), 4),
      "ratio": round(max(rates) / max(min(rates), 1e-9), 2)}

    # can fold membership alone predict the label?
    oh = np.zeros((len(y), len(set(f))))
    for j, k in enumerate(sorted(set(f))): oh[f == k, j] = 1
    rep["auroc_of_fold_membership_alone"] = round(float(roc_auc_score(
        y, LogisticRegression(max_iter=1000).fit(oh, y).predict_proba(oh)[:, 1])), 4)

    # pooled-OOF vs mean-within-fold, under PERMUTED labels, on pure noise features
    rng = np.random.default_rng(20261122)
    pooled, within = [], []
    for _ in range(200):
        yp = rng.permutation(y)
        X = rng.normal(size=(len(yp), 50))
        oof = np.full(len(yp), np.nan); per = []
        for k in sorted(set(f)):
            tr, te = f != k, f == k
            if len(set(yp[tr])) < 2: continue
            mdl = LogisticRegression(max_iter=1000).fit(
                StandardScaler().fit_transform(X[tr]), yp[tr])
            pr = mdl.predict_proba(StandardScaler().fit(X[tr]).transform(X[te]))[:, 1]
            oof[te] = pr
            if len(set(yp[te])) == 2: per.append(roc_auc_score(yp[te], pr))
        ok = ~np.isnan(oof)
        if len(set(yp[ok])) == 2: pooled.append(roc_auc_score(yp[ok], oof[ok]))
        if per: within.append(float(np.mean(per)))
    rep["null_on_pure_noise_features"] = {
      "note": "features are random normals, so ANY departure from 0.50 is an artefact of the "
              "evaluation design, not of the data",
      "pooled_out_of_fold_auroc": {"mean": round(float(np.mean(pooled)), 4),
        "sd": round(float(np.std(pooled)), 4),
        "p95": round(float(np.percentile(pooled, 95)), 4),
        "max": round(float(np.max(pooled)), 4)},
      "mean_within_fold_auroc": {"mean": round(float(np.mean(within)), 4),
        "sd": round(float(np.std(within)), 4),
        "p95": round(float(np.percentile(within, 95)), 4),
        "max": round(float(np.max(within)), 4)}}
    rep["reading"] = ("if pooled out-of-fold AUROC departs from 0.50 on random features while the "
      "mean within-fold AUROC does not, then Gate C's E2 evaluation was measuring fold structure "
      "and the NO VERDICT was correct. The repair is an EVALUATION design change, to be fixed by "
      "a pre-registration record before any E2 number is reported.")
    json.dump(rep, open(os.path.join(out, "E2_LEAK_DIAGNOSIS.json"), "w"), indent=2)
    print(json.dumps({k: rep[k] for k in ("evaluable", "events", "per_fold",
        "event_rate_spread", "auroc_of_fold_membership_alone",
        "null_on_pure_noise_features")}, indent=2))
    return 0

if __name__ == "__main__":
    sys.exit(main())
