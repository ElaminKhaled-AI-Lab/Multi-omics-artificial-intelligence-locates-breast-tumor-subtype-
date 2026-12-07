#!/usr/bin/env python3
"""
Project 2, stage 21b - ADDITIONAL CONTROL for the CC-1 admissibility audit.

Stage 21's control A2 built a "label derived from the features" as the indicator
of a projection on a RANDOM direction in the 5000-dimensional expression space.
That label reached only AUROC 0.8376 even with no corruption, because a random
direction is not recoverable by a univariate screen plus an elastic net. So A2
tested a label that is a function of the features but a POORLY LEARNABLE one,
and it is the wrong instantiation of the mechanism under test.

This is an ADDITIVE correction. A2 is not withdrawn and nothing is relaxed. The
mechanism actually at issue in E1 is a label derived from a COHERENT, dominant
expression program - which is what a PAM50 subtype call is. A2b builds exactly
that and asks the same question.

CONTROLS, FIXED BEFORE COMPUTATION
----------------------------------
A2b-i   y = indicator(PC1 of the expression matrix above its (1-prevalence)
        quantile). PC1 is the dominant coherent axis of variation and is
        computed WITHOUT any label. Flip a fraction of labels at random and
        sweep. CC-1 applied unchanged.

A2b-ii  y from a 50-gene score: the 50 genes with the largest |loading| on PC1,
        mean standardised expression, thresholded at the same quantile. This is
        the SHAPE of a PAM50 call - a small coherent gene set summarised and cut.
        Same flip sweep.

PRE-STATED EXPECTATION: at zero corruption both reach AUROC >= 0.95 and CC-1
FAILS; CC-1 cannot return PASS until the label is substantially corrupted. If
that holds, a coherent-expression-program label cannot pass CC-1 at any honest
corruption level, and E1 was INADMISSIBLE to the gate rather than merely easy.

A2b-iii How much of E1 IS the dominant axis? The AUROC of PC1 alone, and of the
        50-gene PC1 score alone, against the real E1 label. No model is fitted
        and no label is read: these are unsupervised scores.

Reads Project 1 matrices READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/21b_coherent_axis_control.py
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
  "cc1_pass_if_best_simple_auroc_below": 0.80,
  "variance_prefilter_per_modality": 5000,
  "univariate_top_per_modality": 500,
  "flip_fractions": [0.0, 0.05, 0.10, 0.20, 0.30, 0.40],
  "axis_genes": 50,
  "seed": 20261122,
}

def chunked_top_variance(path, col_idx, k, chunk=40000):
    a = np.load(path, mmap_mode="r"); nR = a.shape[0]
    var = np.empty(nR, dtype=np.float64)
    for s in range(0, nR, chunk):
        blk = np.asarray(a[s:s+chunk, :][:, col_idx], dtype=np.float32)
        var[s:s+blk.shape[0]] = np.nanvar(blk, axis=1)
    var[~np.isfinite(var)] = -1.0
    keep = np.argsort(-var)[:min(k, nR)]; keep.sort()
    return np.asarray(a[keep, :][:, col_idx], dtype=np.float32).T

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    out = os.path.join(root, "results", "21_cc1_admissibility")
    os.makedirs(out, exist_ok=True)

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]
    fold = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    folds = np.array([fold[p] for p in cohort])
    ci = np.array(imap["maps"]["expression_tumor"]["cohort_column_indices"])
    XE = chunked_top_variance(os.path.join(P1, "expression_tumor.npy"), ci,
                              GATES["variance_prefilter_per_modality"])
    print(f"expression {XE.shape} (variance-prefiltered, label-free)")

    PCA_ = os.path.join(root, "results", "02_acquire", "pancan_subtype",
                        "TCGASubtype.20170308.tsv.gz")
    ref = {}
    for r in csv.DictReader(gzip.open(PCA_, "rt", errors="replace"), delimiter="\t"):
        s = r.get("Subtype_Selected", "")
        if s.startswith("BRCA.") and r["sampleID"][13:15] == "01":
            ref[r["sampleID"][:12]] = "BRCA_" + s.split(".", 1)[1]
    pam = np.array([ref.get(p, "NO_CALL") for p in cohort])
    E1 = np.where(pam == "BRCA_Basal", 1.0, 0.0); E1[pam == "NO_CALL"] = np.nan
    prev = float(np.nansum(E1) / (~np.isnan(E1)).sum())
    print(f"E1 basal-like {int(np.nansum(E1))}/{int((~np.isnan(E1)).sum())} prevalence {prev:.4f}")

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

    def expr_cv(y):
        kf = GATES["univariate_top_per_modality"]
        m = ~np.isnan(y); yy = y[m]; ff = folds[m]; Xm = XE[m]
        oof = np.full(len(yy), np.nan)
        for f in sorted(set(ff)):
            tr, te = ff != f, ff == f
            if len(set(yy[tr])) < 2 or te.sum() == 0: continue
            sel = np.argsort(-uni_d(Xm[tr], yy[tr]))[:kf]
            A, B = prep(Xm[tr][:, sel], Xm[te][:, sel])
            mdl = LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=0.1, solver="saga",
                                     max_iter=3000, tol=1e-3, random_state=GATES["seed"])
            mdl.fit(A, yy[tr]); oof[te] = mdl.predict_proba(B)[:, 1]
        ok = ~np.isnan(oof)
        return (float(roc_auc_score(yy[ok], oof[ok])) if len(set(yy[ok])) == 2 else float("nan"))

    def cc1(a):
        return ("PASS" if (np.isfinite(a) and a < GATES["cc1_pass_if_best_simple_auroc_below"])
                else "FAIL")

    rng = np.random.default_rng(GATES["seed"])
    Z = StandardScaler().fit_transform(np.where(np.isfinite(XE), XE, np.nanmedian(XE, axis=0)))
    # PC1, label-free
    U, S, Vt = np.linalg.svd(Z - Z.mean(axis=0), full_matrices=False)
    pc1 = U[:, 0] * S[0]
    load = Vt[0]
    gsel = np.argsort(-np.abs(load))[:GATES["axis_genes"]]
    gscore = (Z[:, gsel] * np.sign(load[gsel])).mean(axis=1)
    varexp = float(S[0]**2 / (S**2).sum())
    print(f"PC1 explains {varexp:.4f} of prefiltered expression variance")

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "stage": "21b - additive control for the CC-1 admissibility audit",
           "corrects": "stage 21 control A2 used a random-direction label, which is a function "
                       "of the features but poorly learnable (AUROC 0.8376 uncorrupted). A2 is "
                       "NOT withdrawn; A2b adds the instantiation the mechanism requires.",
           "gates": GATES,
           "pc1_variance_explained": round(varexp, 4),
           "E1": {"positives": int(np.nansum(E1)), "evaluable": int((~np.isnan(E1)).sum()),
                  "prevalence": round(prev, 4)}}

    for tag, score, desc in (("A2b_i_pc1", pc1, "indicator of PC1 above its (1-prevalence) quantile"),
                             ("A2b_ii_50gene", gscore,
                              f"indicator of a {GATES['axis_genes']}-gene PC1-loading score above "
                              "the same quantile - the shape of a PAM50 call")):
        print(f"\n=== {tag} : {desc} ===")
        thr = np.quantile(score, 1.0 - prev)
        y0 = (score > thr).astype(float)
        lv = []
        for f in GATES["flip_fractions"]:
            ys = y0.copy()
            if f > 0:
                idx = rng.choice(len(ys), size=int(round(f * len(ys))), replace=False)
                ys[idx] = 1.0 - ys[idx]
            if ys.sum() < 10 or ys.sum() > len(ys) - 10:
                lv.append({"flip_fraction": f, "note": "degenerate draw, skipped"}); continue
            au = expr_cv(ys); v = cc1(au)
            lv.append({"flip_fraction": f, "positives": int(ys.sum()),
                       "best_simple_auroc": round(au, 4), "CC_1": v})
            print(f"  flip={f:<5} positives={int(ys.sum()):>3}  AUROC {au:.4f}  CC-1 {v}")
        fp = next((r["flip_fraction"] for r in lv if r.get("CC_1") == "PASS"), None)
        rep[tag] = {"design": desc, "levels": lv,
                    "smallest_flip_fraction_at_which_cc1_passes": fp,
                    "pre_stated_expectation": "AUROC >= 0.95 and CC-1 FAIL at zero corruption"}

    # A2b-iii : unsupervised scores against the real label
    m = ~np.isnan(E1)
    a_pc1 = roc_auc_score(E1[m], pc1[m]); a_pc1 = max(a_pc1, 1 - a_pc1)
    a_g = roc_auc_score(E1[m], gscore[m]); a_g = max(a_g, 1 - a_g)
    print(f"\n=== A2b_iii  unsupervised axis scores against the REAL E1 label ===")
    print(f"  PC1 alone                     AUROC {a_pc1:.4f}")
    print(f"  {GATES['axis_genes']}-gene PC1 score alone      AUROC {a_g:.4f}")
    rep["A2b_iii_unsupervised_vs_E1"] = {
        "design": "no model fitted and no label read; the dominant expression axis scored "
                  "directly against E1, orientation chosen by max(a, 1-a) and declared",
        "pc1_alone_auroc": round(float(a_pc1), 4),
        "fifty_gene_pc1_score_auroc": round(float(a_g), 4),
        "reading": "how far basal-like status IS the dominant axis of the expression matrix"}

    p = os.path.join(out, "CC1_ADMISSIBILITY_A2B.json")
    with open(p, "w") as fh: json.dump(rep, fh, indent=1)
    print(f"\nwritten: {p}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
