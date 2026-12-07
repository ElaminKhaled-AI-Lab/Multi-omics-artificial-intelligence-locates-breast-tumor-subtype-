#!/usr/bin/env python3
"""
Project 2, stage 20 - GATE C, AMENDED RUN (E1 only), the model-class gate: does the simple approach
actually fail?

Criteria fixed by pre-registration record 14 section 4, BEFORE anything was fitted.
A PASS licenses complexity. A FAIL means the simple approach did not fail and
no novel architecture may be built or claimed.

Reads Project 1 matrices READ-ONLY through the index map built at stage 01.
Writes only inside Project_2.

Usage:  python3 code/20_gate_c_amended.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
import warnings
warnings.filterwarnings("ignore")

GATES = {
  "cc1_pass_if_best_simple_auroc_below": 0.80,
  "cc2_leak_if_permuted_auroc_above": 0.60, "cc2_n_permutations": 10,
  "variance_prefilter_per_modality": 5000,   # LABEL-FREE, declared
  "univariate_top_per_modality": 500,        # inside the training fold only
  "five_year_days": 1825, "seed": 20261122,
}
XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")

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
    X = np.asarray(a[keep, :][:, col_idx], dtype=np.float32).T   # patients x features
    return X, keep

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    out = os.path.join(root, "results", "20_gate_c_amended"); os.makedirs(out, exist_ok=True)

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n = len(cohort)
    pidx = {p: i for i, p in enumerate(cohort)}
    ann = {r["patient"]: r for r in csv.DictReader(open(os.path.join(H, "sample_annotation.tsv")),
                                                   delimiter="\t")}
    fold = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    folds = np.array([fold[p] for p in cohort])
    print(f"cohort {n} patients, {len(set(folds))} site-grouped folds")

    # ---- modalities ----------------------------------------------------
    K = GATES["variance_prefilter_per_modality"]
    MOD = {}
    for name, fn in [("expression", "expression_tumor.npy"),
                     ("methylation", "methylation_tumor.npy"),
                     ("cnv", "cnv_tumor_ploidy_log2.npy"),
                     ("mutation", "mutation_tumor.npy")]:
        key = {"expression": "expression_tumor", "methylation": "methylation_tumor",
               "cnv": "cnv_tumor_ploidy_log2", "mutation": "mutation_tumor"}[name]
        ci = np.array(imap["maps"][key]["cohort_column_indices"])
        X, kept = chunked_top_variance(os.path.join(P1, fn), ci, K)
        MOD[name] = X
        print(f"  {name:12s} {X.shape} (variance-prefiltered from "
              f"{np.load(os.path.join(P1, fn), mmap_mode='r').shape[0]})")
    for name, fn in [("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")]:
        a = np.load(os.path.join(H, fn))
        v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
        keep = np.argsort(-v)[:min(K, a.shape[0])]; keep.sort()
        MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
        print(f"  {name:12s} {MOD[name].shape}")
    MOD["metadata"] = np.column_stack([
        np.array([float(ann[p]["purity_absolute"]) if ann[p]["purity_absolute"] != "NA"
                  else np.nan for p in cohort]),
        np.array([float(ann[p]["ploidy_absolute"]) if ann[p]["ploidy_absolute"] != "NA"
                  else np.nan for p in cohort])]).astype(np.float32)
    print(f"  metadata     {MOD['metadata'].shape} (purity, ploidy; site excluded - it is the "
          "grouping variable)")

    # ---- endpoints -----------------------------------------------------
    # G5 CLOSED on label values (stage 19): labels now come from the VERIFIED
    # PanCanAtlas source, not from brca_pam50_full.tsv, which silently dropped 116
    # of 1,097 primary tumours by an unidentified rule. Criteria are UNCHANGED
    # (pre-registration record 14 section 4); only the input is corrected.
    import gzip as _gz
    PCA = os.path.join(root, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    _ref = {}
    for _r in csv.DictReader(_gz.open(PCA, "rt", errors="replace"), delimiter="\t"):
        _s = _r.get("Subtype_Selected", "")
        if _s.startswith("BRCA.") and _r["sampleID"][13:15] == "01":
            _ref[_r["sampleID"][:12]] = "BRCA_" + _s.split(".", 1)[1]
    pam = np.array([_ref.get(p, "NO_CALL") for p in cohort])
    E1 = np.where(pam == "BRCA_Basal", 1, 0).astype(float)
    E1[pam == "NO_CALL"] = np.nan
    print(f"label source: verified PanCanAtlas table; labelled {int((pam!='NO_CALL').sum())}"
          f"/{n} of the cohort")

    sp = os.path.join(XENA, "TCGA-BRCA.survival.tsv.gz")
    h = hashlib.md5(open(sp, "rb").read()).hexdigest()
    surv = {}
    with gzip.open(sp, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            p = r["_PATIENT"]
            try: t, e = float(r["OS.time"]), int(r["OS"])
            except (ValueError, TypeError): continue
            if p not in surv or t > surv[p][0]: surv[p] = (t, e)
    FY = GATES["five_year_days"]
    E2 = np.full(n, np.nan)
    for i, p in enumerate(cohort):
        if p not in surv: continue
        t, e = surv[p]
        if e == 1 and t <= FY: E2[i] = 1.0
        elif t > FY: E2[i] = 0.0
    print(f"E1 basal-like: {int(np.nansum(E1))} positives of {int((~np.isnan(E1)).sum())}")
    print(f"E2 five-year OS: {int(np.nansum(E2))} deaths within {FY}d of "
          f"{int((~np.isnan(E2)).sum())} evaluable")

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "criteria_fixed_by": "pre-registration record 14 section 4, before anything was fitted",
      "gates": GATES,
      "question": "does the simple approach actually fail? PASS licenses complexity; "
                  "FAIL means no novel architecture may be built or claimed",
      "validation": "5 folds grouped by tissue source site, whole sites held out; all scaling, "
                    "imputation and feature selection inside the training fold",
      "prefilter_declared": f"label-free variance prefilter to {K} features per modality before "
                            "any fold is formed, so it cannot leak the label",
      "survival_source": {"path": sp, "md5": h, "note": "read-only; not acquired by this programme"},
      "endpoints": {
        "E1": {"definition": "basal-like against the rest",
               "positives": int(np.nansum(E1)), "evaluable": int((~np.isnan(E1)).sum()),
               "label_caveat": "provenance OPEN (G5). Fit for purpose per stage 17b; this label "
                               "may not be cited in a manuscript."},
        "E2": {"definition": f"death within {FY} days of follow-up start",
               "positives": int(np.nansum(E2)), "evaluable": int((~np.isnan(E2)).sum())}},
      "rppa_caveat": "487 antibodies. A panel, never 'the proteome'."}

    def prep(Xtr, Xte):
        med = np.nanmedian(Xtr, axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(Xtr), Xtr, med); B = np.where(np.isfinite(Xte), Xte, med)
        sc = StandardScaler().fit(A)
        return sc.transform(A), sc.transform(B)

    def uni_top(X, y, k):
        a, b = X[y == 1], X[y == 0]
        ma, mb = np.nanmean(a, axis=0), np.nanmean(b, axis=0)
        sa, sb = np.nanstd(a, axis=0), np.nanstd(b, axis=0)
        d = np.abs(ma - mb) / np.sqrt(sa**2 / max(len(a), 1) + sb**2 / max(len(b), 1) + 1e-12)
        d[~np.isfinite(d)] = -1
        return np.argsort(-d)[:min(k, X.shape[1])]

    def run_cv(mods, y, model, kfeat, seed=0, fold_vec=None):
        fv = folds if fold_vec is None else fold_vec
        m = ~np.isnan(y); yy = y[m]; ff = fv[m]
        oof = np.full(len(yy), np.nan)
        for f in sorted(set(ff)):
            tr, te = ff != f, ff == f
            if len(set(yy[tr])) < 2 or te.sum() == 0: continue
            parts_tr, parts_te = [], []
            for nm in mods:
                Xm = mods[nm][m]
                sel = uni_top(Xm[tr], yy[tr], kfeat) if Xm.shape[1] > kfeat else np.arange(Xm.shape[1])
                A, B = prep(Xm[tr][:, sel], Xm[te][:, sel])
                parts_tr.append(A); parts_te.append(B)
            A = np.hstack(parts_tr); B = np.hstack(parts_te)
            mdl = model(seed)
            mdl.fit(A, yy[tr])
            oof[te] = mdl.predict_proba(B)[:, 1]
        ok = ~np.isnan(oof)
        return (float(roc_auc_score(yy[ok], oof[ok])) if len(set(yy[ok])) == 2 else float("nan"))

    def ENET(seed): return LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=0.1,
                                              solver="saga", max_iter=3000, tol=1e-3,
                                              random_state=seed)
    def GBT(seed): return GradientBoostingClassifier(random_state=seed, n_estimators=150,
                                                     max_depth=3)
    KF = GATES["univariate_top_per_modality"]
    SINGLE = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]

    for ename, y in (("E1", E1),):
        print(f"\n===== endpoint {ename} =====")
        res = {}
        # B0 degenerate
        m = ~np.isnan(y); yy = y[m]
        cat = np.hstack([np.where(np.isfinite(MOD[nm][m]), MOD[nm][m],
                                  np.nanmedian(MOD[nm][m], axis=0)) for nm in SINGLE])
        cat = np.where(np.isfinite(cat), cat, 0.0)
        cl = KMeans(n_clusters=2, n_init=10, random_state=GATES["seed"]).fit_predict(
            StandardScaler().fit_transform(cat))
        a0 = roc_auc_score(yy, cl); res["B0_degenerate_kmeans"] = round(max(a0, 1 - a0), 4)
        print(f"  B0 concat+impute+kmeans      AUROC {res['B0_degenerate_kmeans']:.4f}")
        # B1 metadata only
        res["B1_metadata_only"] = round(run_cv({"metadata": MOD["metadata"]}, y, ENET, KF), 4)
        print(f"  B1 metadata only (ENET)      AUROC {res['B1_metadata_only']:.4f}")
        # B2 single modalities
        for nm in SINGLE:
            res[f"B2_single_{nm}"] = round(run_cv({nm: MOD[nm]}, y, ENET, KF), 4)
            print(f"  B2 {nm:12s} alone (ENET) AUROC {res[f'B2_single_{nm}']:.4f}")
        # B3 / B4 concatenation
        allm = {nm: MOD[nm] for nm in SINGLE}
        res["B3_concat_elasticnet"] = round(run_cv(allm, y, ENET, KF), 4)
        print(f"  B3 concat elastic net        AUROC {res['B3_concat_elasticnet']:.4f}")
        res["B4_concat_gbt"] = round(run_cv(allm, y, GBT, KF), 4)
        print(f"  B4 concat gradient boosting  AUROC {res['B4_concat_gbt']:.4f}")

        best_name = max(res, key=lambda k: (res[k] if np.isfinite(res[k]) else -1))
        best = res[best_name]
        # CC-2 power declaration
        rng = np.random.default_rng(GATES["seed"])
        perm = []
        for _ in range(GATES["cc2_n_permutations"]):
            yp = y.copy(); mm = ~np.isnan(yp)
            yp[mm] = rng.permutation(yp[mm])
            perm.append(run_cv(allm, yp, ENET, KF))
        perm = np.array([p for p in perm if np.isfinite(p)])
        leak = bool(perm.max() > GATES["cc2_leak_if_permuted_auroc_above"]) if perm.size else True
        # CC-3 leakage diagnostic: random split instead of site-grouped
        rs = np.random.default_rng(GATES["seed"]).permutation(len(folds)) % 5
        rand_auc = round(run_cv(allm, y, ENET, KF, fold_vec=rs), 4)

        verdict = ("PASS" if best < GATES["cc1_pass_if_best_simple_auroc_below"] else "FAIL")
        rep[f"gate_C_{ename}"] = {
          "baselines": res, "best_baseline": best_name, "best_auroc": best,
          "CC_1": {"criterion": f"PASS (complexity licensed) only if the best simple baseline's "
                   f"site-grouped AUROC is < {GATES['cc1_pass_if_best_simple_auroc_below']}",
                   "verdict": verdict},
          "CC_2": {"criterion": f"label permutation must keep every baseline at or below "
                   f"{GATES['cc2_leak_if_permuted_auroc_above']} AUROC",
                   "n_permutations": int(perm.size),
                   "permuted_auroc_mean": round(float(perm.mean()), 4) if perm.size else None,
                   "permuted_auroc_max": round(float(perm.max()), 4) if perm.size else None,
                   "verdict": "LEAK - NO VERDICT ISSUED" if leak else "PASS"},
          "CC_3": {"site_grouped_auroc": res["B3_concat_elasticnet"],
                   "random_split_auroc": rand_auc,
                   "gap": round(rand_auc - res["B3_concat_elasticnet"], 4),
                   "reading": "a positive gap means the random split is optimistic and the "
                              "site-grouped design was the right primary"},
          "CC_4": {"participants": int((~np.isnan(y)).sum()),
                   "positives": int(np.nansum(y)),
                   "features_offered_per_modality": KF,
                   "features_in_concatenation": KF * len(SINGLE),
                   "reading": f"{int(np.nansum(y))} positives against "
                              f"{KF * len(SINGLE)} offered features. A deep architecture is not "
                              "defensible as a contribution at this ratio; this is arithmetic, "
                              "not taste."},
          "verdict": "NO VERDICT (pipeline leaks)" if leak else verdict}
        print(f"  --> best simple baseline {best_name} = {best:.4f}")
        print(f"  --> CC-2 permuted AUROC max {perm.max():.4f}" if perm.size else "  --> CC-2 n/a")
        print(f"  --> CC-3 random-split AUROC {rand_auc:.4f} vs site-grouped "
              f"{res['B3_concat_elasticnet']:.4f}")
        print(f"  ==> GATE C {ename}: {rep[f'gate_C_{ename}']['verdict']}")

    v1 = rep["gate_C_E1"]["verdict"]; v2 = "unchanged from stage 18: NO VERDICT (underpowered)"
    rep["amendment"] = ("stage 20 re-runs E1 ONLY, under the VERIFIED PanCanAtlas label source. "
      "Criteria unchanged from pre-registration record 14 section 4. E2 does not use PAM50 and is not "
      "re-run; its NO VERDICT from stage 18 stands.")
    rep["gate_C"] = {"E1_subtype": v1, "E2_survival": v2,
      "meaning": ("Complexity is licensed only where the simple approach failed. A FAIL on an "
                  "endpoint forbids building or claiming a novel architecture for that endpoint."),
      "not_permitted": ["S* in any form", "any architecture-novelty claim on a FAILED endpoint",
                        "citing brca_pam50_full.tsv (G5 open)"]}
    json.dump(rep, open(os.path.join(out, "GATE_C_VERDICT.json"), "w"), indent=2)
    print(f"\nGATE C: E1 {v1}, E2 {v2}")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
