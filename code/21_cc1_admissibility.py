#!/usr/bin/env python3
"""
Project 2, stage 21 - CC-1 ADMISSIBILITY AUDIT.

The challenge put to this gate: CC-1 failed. This script asks the question refusal 23 (as
amended at pre-registration record 15) requires and that CC-1 was never asked:

    COULD CC-1 HAVE RETURNED PASS ON ENDPOINT E1?

CC-1 reads: PASS (complexity licensed) only if the best simple baseline's
site-grouped AUROC is < 0.80. On E1 (PAM50 basal-like) the best simple baseline
reached 0.9971. E1's label is a PAM50 call, and PAM50 is a gene-EXPRESSION
centroid classifier, so the label is a function of one of the predictor
modalities offered to the gate. If that makes PASS unreachable, CC-1 returned
no information about integration on E1 and is the SIXTH ill-specified criterion
in this programme - but for a new reason: not bad arithmetic, an INADMISSIBLE
ENDPOINT.

CONTROLS, ALL FIXED BEFORE COMPUTATION
--------------------------------------
A1  CC-1 power control, labels NOT derived from the features.
    Synthetic y ~ Bernoulli(sigmoid(a*z + c)), z a standardised projection of the
    expression matrix on a fixed random direction, c solved for the real
    prevalence (88/528). Sweep a. CC-1 is run unchanged.
    PRE-STATED EXPECTATION: PASS at a=0, FAIL at a=4. If so, CC-1 has power for
    labels of controlled strength and is not an arithmetic identity.

A2  CC-1 against a label that IS a function of the features.
    y = indicator(z above its (1-prev) quantile), then a fraction f of labels
    flipped at random. Sweep f upward and find the smallest f at which CC-1
    first PASSES.
    PRE-STATED EXPECTATION: CC-1 does not pass until the label is heavily
    corrupted. The f at which it first passes is the measured price of
    admissibility.

A3  E1's expression footprint. Re-run the expression baseline with the top-k
    label-associated expression features REMOVED, selection inside the training
    fold only. k in {0, 50, 200, 1000, 5000}. If the AUROC survives large k the
    label is a global property of the expression profile, not a few genes.

A4  Reconstruction. Nearest-centroid on the top-50 in-fold-selected genes, two
    centroids estimated on the training fold, applied to the held-out fold. This
    is the shape of a PAM50 call. If it reproduces E1, E1 is an expression
    summary.

A5  Admissibility statistic. The maximum single-modality AUROC from stage 20,
    reported against the A2 boundary. Proposed to the pre-registration record, not decided here.

E2 (survival) is NOT derived from any omics layer and is therefore admissible in
principle; stage 18b showed it is underpowered, which is a different defect.
This script does not touch E2.

NOTHING HERE CHANGES A VERDICT. Stage 20's Gate C E1 FAIL stands. What may
change, by pre-registration record ruling, is what that FAIL is evidence OF.

Reads Project 1 matrices READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/21_cc1_admissibility.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
import warnings
warnings.filterwarnings("ignore")

GATES = {
  "cc1_pass_if_best_simple_auroc_below": 0.80,     # UNCHANGED from pre-registration record 14 s.4
  "variance_prefilter_per_modality": 5000,         # LABEL-FREE, declared
  "univariate_top_per_modality": 500,              # inside the training fold only
  "a1_signal_levels": [0.0, 0.25, 0.5, 1.0, 2.0, 4.0],
  "a2_flip_fractions": [0.0, 0.10, 0.20, 0.30, 0.40, 0.50],
  "a3_ablation_k": [0, 50, 200, 1000, 5000],
  "a4_centroid_genes": 50,
  "seed": 20261122,
}

def chunked_top_variance(path, col_idx, k, chunk=40000):
    a = np.load(path, mmap_mode="r")
    nR = a.shape[0]
    var = np.empty(nR, dtype=np.float64)
    for s in range(0, nR, chunk):
        blk = np.asarray(a[s:s+chunk, :][:, col_idx], dtype=np.float32)
        var[s:s+blk.shape[0]] = np.nanvar(blk, axis=1)
    var[~np.isfinite(var)] = -1.0
    keep = np.argsort(-var)[:min(k, nR)]
    keep.sort()
    return np.asarray(a[keep, :][:, col_idx], dtype=np.float32).T

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    out = os.path.join(root, "results", "21_cc1_admissibility"); os.makedirs(out, exist_ok=True)

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n = len(cohort)
    fold = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    folds = np.array([fold[p] for p in cohort])
    K = GATES["variance_prefilter_per_modality"]
    ci = np.array(imap["maps"]["expression_tumor"]["cohort_column_indices"])
    XE = chunked_top_variance(os.path.join(P1, "expression_tumor.npy"), ci, K)
    print(f"cohort {n} patients, {len(set(folds))} site-grouped folds, "
          f"expression {XE.shape} (variance-prefiltered, label-free)")

    # ---- E1, verified PanCanAtlas label source (G5 closed, pre-registration record 16) -------
    PCA = os.path.join(root, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    ref = {}
    for r in csv.DictReader(gzip.open(PCA, "rt", errors="replace"), delimiter="\t"):
        s = r.get("Subtype_Selected", "")
        if s.startswith("BRCA.") and r["sampleID"][13:15] == "01":
            ref[r["sampleID"][:12]] = "BRCA_" + s.split(".", 1)[1]
    pam = np.array([ref.get(p, "NO_CALL") for p in cohort])
    E1 = np.where(pam == "BRCA_Basal", 1.0, 0.0)
    E1[pam == "NO_CALL"] = np.nan
    prev = float(np.nansum(E1) / (~np.isnan(E1)).sum())
    print(f"E1 basal-like: {int(np.nansum(E1))} of {int((~np.isnan(E1)).sum())} "
          f"(prevalence {prev:.4f})")

    # ---- the machinery CC-1 uses, unchanged ---------------------------------
    def prep(Xtr, Xte):
        med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(Xtr), Xtr, med); B = np.where(np.isfinite(Xte), Xte, med)
        sc = StandardScaler().fit(A)
        return sc.transform(A), sc.transform(B)

    def uni_d(X, y):
        a, b = X[y == 1], X[y == 0]
        ma, mb = np.nanmean(a, axis=0), np.nanmean(b, axis=0)
        sa, sb = np.nanstd(a, axis=0), np.nanstd(b, axis=0)
        d = np.abs(ma - mb) / np.sqrt(sa**2 / max(len(a), 1) + sb**2 / max(len(b), 1) + 1e-12)
        d[~np.isfinite(d)] = -1
        return d

    def ENET(seed=0):
        return LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=0.1, solver="saga",
                                  max_iter=3000, tol=1e-3, random_state=seed)

    def expr_cv(y, drop_top=0):
        """expression-alone ENET, site-grouped, in-fold selection. drop_top removes
        the k most label-associated features INSIDE the training fold first."""
        kf = GATES["univariate_top_per_modality"]
        m = ~np.isnan(y); yy = y[m]; ff = folds[m]; Xm = XE[m]
        oof = np.full(len(yy), np.nan)
        for f in sorted(set(ff)):
            tr, te = ff != f, ff == f
            if len(set(yy[tr])) < 2 or te.sum() == 0: continue
            d = uni_d(Xm[tr], yy[tr])
            order = np.argsort(-d)
            pool = order[drop_top:] if drop_top else order
            if len(pool) == 0: continue
            sel = pool[:min(kf, len(pool))]
            A, B = prep(Xm[tr][:, sel], Xm[te][:, sel])
            mdl = ENET(GATES["seed"]); mdl.fit(A, yy[tr])
            oof[te] = mdl.predict_proba(B)[:, 1]
        ok = ~np.isnan(oof)
        return (float(roc_auc_score(yy[ok], oof[ok])) if len(set(yy[ok])) == 2 else float("nan"))

    def centroid_cv(y, kg):
        """nearest-centroid on the top-kg in-fold-selected genes - the shape of a
        PAM50 call. Score = correlation to the positive centroid minus the negative."""
        m = ~np.isnan(y); yy = y[m]; ff = folds[m]; Xm = XE[m]
        oof = np.full(len(yy), np.nan)
        for f in sorted(set(ff)):
            tr, te = ff != f, ff == f
            if len(set(yy[tr])) < 2 or te.sum() == 0: continue
            d = uni_d(Xm[tr], yy[tr]); sel = np.argsort(-d)[:kg]
            A, B = prep(Xm[tr][:, sel], Xm[te][:, sel])
            c1 = A[yy[tr] == 1].mean(axis=0); c0 = A[yy[tr] == 0].mean(axis=0)
            def cor(M, c):
                Mc = M - M.mean(axis=1, keepdims=True); cc = c - c.mean()
                num = Mc @ cc
                den = np.linalg.norm(Mc, axis=1) * np.linalg.norm(cc) + 1e-12
                return num / den
            oof[te] = cor(B, c1) - cor(B, c0)
        ok = ~np.isnan(oof)
        return (float(roc_auc_score(yy[ok], oof[ok])) if len(set(yy[ok])) == 2 else float("nan"))

    def cc1(a):
        return ("PASS" if (np.isfinite(a) and a < GATES["cc1_pass_if_best_simple_auroc_below"])
                else "FAIL")

    rng = np.random.default_rng(GATES["seed"])
    # label-generating projection: fixed random direction in the prefiltered space
    Z = StandardScaler().fit_transform(np.where(np.isfinite(XE), XE,
                                                np.nanmedian(XE, axis=0)))
    w = rng.normal(size=Z.shape[1]); w /= np.linalg.norm(w)
    z = Z @ w; z = (z - z.mean()) / z.std()

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "stage": "21 - CC-1 admissibility audit",
           "question": "could CC-1 have returned PASS on endpoint E1?",
           "criteria_and_expectations_fixed_before_computation": True,
           "changes_no_verdict": "stage 20's Gate C E1 FAIL stands unchanged",
           "gates": GATES,
           "E1": {"positives": int(np.nansum(E1)),
                  "evaluable": int((~np.isnan(E1)).sum()), "prevalence": round(prev, 4),
                  "label_source": "verified PanCanAtlas TCGASubtype.20170308 (G5 closed)"}}

    # ---- A1 ---------------------------------------------------------------
    print("\n=== A1  CC-1 power control: labels NOT derived from the features ===")
    A1 = []
    for a in GATES["a1_signal_levels"]:
        lo, hi = -40.0, 40.0
        for _ in range(200):
            c = 0.5 * (lo + hi)
            p = 1.0 / (1.0 + np.exp(-(a * z + c)))
            if p.mean() > prev: hi = c
            else: lo = c
        p = 1.0 / (1.0 + np.exp(-(a * z + c)))
        ys = (rng.random(len(p)) < p).astype(float)
        if ys.sum() < 10 or ys.sum() > len(ys) - 10:
            A1.append({"signal_a": a, "note": "degenerate draw, skipped"}); continue
        au = expr_cv(ys)
        v = cc1(au)
        A1.append({"signal_a": a, "positives": int(ys.sum()), "best_simple_auroc": round(au, 4),
                   "CC_1": v})
        print(f"  a={a:<5} positives={int(ys.sum()):>3}  AUROC {au:.4f}  CC-1 {v}")
    rep["A1_power_control"] = {
        "design": "y ~ Bernoulli(sigmoid(a*z + c)), z a projection of expression on a fixed "
                  "random direction, c solved for E1's prevalence; CC-1 applied unchanged",
        "pre_stated_expectation": "PASS at a=0, FAIL at a=4",
        "levels": A1}
    passes = [r for r in A1 if r.get("CC_1") == "PASS"]
    rep["A1_power_control"]["cc1_can_return_pass"] = bool(passes)
    rep["A1_power_control"]["reading"] = (
        "CC-1 is NOT an arithmetic identity: it returns PASS for weak labels and FAIL for strong "
        "ones. Its defect on E1 is therefore not its threshold." if passes else
        "CC-1 returned FAIL at every signal level including pure noise - it would then be an "
        "identity, a different and worse finding than the one anticipated.")

    # ---- A2 ---------------------------------------------------------------
    print("\n=== A2  CC-1 against a label that IS a function of the features ===")
    thr = np.quantile(z, 1.0 - prev)
    y0 = (z > thr).astype(float)
    A2 = []
    for f in GATES["a2_flip_fractions"]:
        ys = y0.copy()
        if f > 0:
            idx = rng.choice(len(ys), size=int(round(f * len(ys))), replace=False)
            ys[idx] = 1.0 - ys[idx]
        if ys.sum() < 10 or ys.sum() > len(ys) - 10:
            A2.append({"flip_fraction": f, "note": "degenerate draw, skipped"}); continue
        au = expr_cv(ys); v = cc1(au)
        A2.append({"flip_fraction": f, "positives": int(ys.sum()),
                   "best_simple_auroc": round(au, 4), "CC_1": v})
        print(f"  flip={f:<5} positives={int(ys.sum()):>3}  AUROC {au:.4f}  CC-1 {v}")
    firstpass = next((r["flip_fraction"] for r in A2 if r.get("CC_1") == "PASS"), None)
    rep["A2_feature_derived_label"] = {
        "design": "y = indicator(z above its (1-prevalence) quantile), a DETERMINISTIC function "
                  "of the expression matrix, then a fraction of labels flipped at random",
        "pre_stated_expectation": "CC-1 does not pass until the label is heavily corrupted",
        "levels": A2,
        "smallest_flip_fraction_at_which_cc1_passes": firstpass,
        "reading": ("a label that is a function of an offered modality must be corrupted by "
                    f"{firstpass:.0%} random label noise before CC-1 can pass"
                    if firstpass is not None else
                    "CC-1 never passed at any corruption level tested")}

    # ---- A3 ---------------------------------------------------------------
    print("\n=== A3  E1's expression footprint: remove the top-k label-associated features ===")
    A3 = []
    for k in GATES["a3_ablation_k"]:
        au = expr_cv(E1, drop_top=k)
        A3.append({"dropped_top_k": k, "auroc": round(au, 4) if np.isfinite(au) else None,
                   "CC_1": cc1(au)})
        print(f"  drop top {k:>4} AUROC {au:.4f}  CC-1 {cc1(au)}")
    rep["A3_footprint_ablation"] = {
        "design": "expression-alone ENET with the k most label-associated features removed "
                  "inside the training fold before the usual top-500 selection",
        "levels": A3}

    # ---- A4 ---------------------------------------------------------------
    print("\n=== A4  reconstruction: nearest-centroid on 50 in-fold genes ===")
    a4 = centroid_cv(E1, GATES["a4_centroid_genes"])
    print(f"  centroid-50 AUROC {a4:.4f}")
    rep["A4_centroid_reconstruction"] = {
        "design": f"two centroids on the top-{GATES['a4_centroid_genes']} in-fold-selected genes, "
                  "held-out patients scored by correlation difference",
        "auroc": round(a4, 4),
        "reading": "this is the shape of a PAM50 call; a high value means E1 is an expression "
                   "summary rather than an independent clinical fact"}

    # ---- A5 ---------------------------------------------------------------
    s20 = json.load(open(os.path.join(root, "results", "20_gate_c_amended",
                                      "GATE_C_VERDICT.json")))
    b = s20["gate_C_E1"]["baselines"]
    singles = {k: v for k, v in b.items() if k.startswith("B2_single_")}
    rep["A5_admissibility_statistic"] = {
        "stage20_single_modality_aurocs": singles,
        "max_single_modality_auroc": max(singles.values()),
        "modalities_at_or_above_0_95": sorted([k for k, v in singles.items() if v >= 0.95]),
        "proposal_for_pre_registration": "an endpoint is INADMISSIBLE to a model-class gate when any single "
                               "offered modality alone reaches an AUROC at which A2 shows CC-1 "
                               "can no longer return PASS. The pre-registration record decides; this script only "
                               "measures.",
        "E2_note": "E2 (overall survival) is not derived from any omics layer and is admissible "
                   "in principle. Its defect, measured at stage 18b, is power, not admissibility."}

    with open(os.path.join(out, "CC1_ADMISSIBILITY.json"), "w") as fh:
        json.dump(rep, fh, indent=1)
    print(f"\nwritten: {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
