#!/usr/bin/env python3
"""
Project 2, stage 23 - GATE C-S. The model-class gate on an endpoint that is NOT
a function of any predictor.

Criteria CS-0 to CS-5 fixed by pre-registration record 17 section 6, BEFORE anything was
fitted. The CS-2 bar is NOT typed into this file: it is READ AT RUNTIME from
stage 22's null artifact, so the threshold cannot be chosen after seeing a
result. If that artifact is absent, or if its instrument validation did not
agree with lifelines, this script REFUSES TO RUN.

WHY THIS GATE EXISTS. Gate C's subtype endpoint was inadmissible (refusal 27):
basal-like status is the dominant axis of the expression matrix, so CC-1 could
only return FAIL. Overall survival is recorded in clinical follow-up and is not
computed from any omics layer, so the question can actually be put here.

CRITERIA
--------
CS-0  Admissibility. Established BY PROVENANCE: the endpoint comes from the
      clinical follow-up table, md5 recorded, and is not derived from any
      measured modality. The leading-axis diagnostic of refusal 27 is reported
      as SUPPORTING evidence only, with the reading stated: for a censored
      outcome a high unsupervised axis concordance would indicate strong
      association, NOT derivation, and would not by itself make the endpoint
      inadmissible.
CS-1  Resolution (refusal 28). Pathologic stage and age at diagnosis - external
      to every omics layer - must reach a pooled out-of-fold Harrell's C ABOVE
      the no-signal null's p99. If they do not, the gate returns
      NO VERDICT (endpoint unresolvable at this sample size) and NO PASS may be
      issued, whatever the omics baselines do.
CS-2  The model-class question. PASS (complexity licensed) only if the best
      simple baseline's pooled out-of-fold Harrell's C is BELOW the bar, the bar
      being the no-signal null's p99 read from stage 22. A PASS then means: the
      endpoint carries signal (CS-1) and no simple method finds any.
CS-3  Power declaration (refusal 23, amended). Both nulls, and the bar shown to
      lie outside their range. Computed at stage 22 before the bar was chosen.
CS-4  Leakage diagnostic. Random-split against site-grouped C, and the C of fold
      membership alone.
CS-5  Arithmetic, printed with every number.

Reads Project 1 matrices and the clinical table READ-ONLY. Writes only inside
Project_2.
Usage:  python3 code/23_gate_cs.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
import numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
import warnings
warnings.filterwarnings("ignore")

CFG = {
  "variance_prefilter_per_modality": 5000,
  "features_per_modality_k": 10,
  "ridge_penalty": 1.0,
  "seed": 20261122,
}
XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")
STAGE_MAP = {"stage i": 1, "stage ia": 1, "stage ib": 1,
             "stage ii": 2, "stage iia": 2, "stage iib": 2,
             "stage iii": 3, "stage iiia": 3, "stage iiib": 3, "stage iiic": 3,
             "stage iv": 4, "stage x": None}


import sys as _sys
_sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coxlib import cox_ridge_fit, cox_score_univariate, harrell_c, validate

def chunked_top_variance(path, col_idx, k, chunk=40000):
    a = np.load(path, mmap_mode="r"); nR = a.shape[0]
    var = np.empty(nR)
    for s in range(0, nR, chunk):
        blk = np.asarray(a[s:s+chunk, :][:, col_idx], dtype=np.float32)
        var[s:s+blk.shape[0]] = np.nanvar(blk, axis=1)
    var[~np.isfinite(var)] = -1
    keep = np.argsort(-var)[:min(k, nR)]; keep.sort()
    return np.asarray(a[keep, :][:, col_idx], dtype=np.float32).T

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    out = os.path.join(root, "results", "23_gate_cs"); os.makedirs(out, exist_ok=True)

    # ---- estimators validated before use ----------------------------------
    V = validate()
    print(f"estimators validated: gradient norm {V['our_gradient_norm']:.2e}, "
          f"coef agreement {V['max_abs_coef_difference']:.2e}, "
          f"concordance agreement {V['max_abs_concordance_difference']:.2e} -> {V['verdict']}")
    if V.get("verdict") != "AGREES":
        print("refusing: estimators not validated", file=sys.stderr); return 4

    # ---- the bars, read from the nulls and never typed here ---------------
    # Each criterion is judged against the null of ITS OWN width and selection
    # rule. A null borrowed across widths is a different criterion (stage 22b).
    PWD = os.path.join(root, "results", "22c_gate_cs_power_corrected")
    pw_path = os.path.join(PWD, "GATE_CS_POWER.json")
    fw_path = os.path.join(PWD, "GATE_CS_POWER_FIXED_WIDTH.json")
    cc_path = os.path.join(PWD, "GATE_CS_POWER_CONCAT_FIXED.json")
    for pth, what in ((pw_path, "screened-width null (stage 22c)"),
                      (fw_path, "fixed-width null (stage 22b)"),
                      (cc_path, "concatenation null, fixed optimiser (stage 22d)")):
        if not os.path.exists(pth):
            print(f"refusing: {what} absent; the bars cannot be fixed "
                  f"(refusal 23, amended)", file=sys.stderr); return 3
    PW = json.load(open(pw_path)); FW = json.load(open(fw_path))
    CC = json.load(open(cc_path))["widths"]
    if PW.get("N3_instrument_validation", {}).get("verdict") != "AGREES":
        print("refusing: the null was not computed with a validated estimator",
              file=sys.stderr); return 4
    n1 = PW["N1_no_signal_null"]["widths"]; N2 = PW["N2_outcome_permutation_null"]
    fw = FW["widths"]
    # stage 22c's "concatenation" null is SUPERSEDED: it was computed with a
    # diverging plain Newton. The concatenation bars come from stage 22d.
    BARS = {
      "single_modality_screened": n1["single_modality"]["p99"],
      "concatenation_k10_p60": CC["concat_k10_p60"]["p99"],
      "concatenation_k2_p12": CC["concat_k2_p12"]["p99"],
      "two_fixed_covariates": fw["p2_fixed_no_screening"]["p99"],
      "one_fixed_covariate": fw["p1_fixed_no_screening"]["p99"],
    }
    print("CS bars, each from the null of its own width (p99):")
    for kk, vv in BARS.items(): print(f"  {kk:28s} {vv:.4f}")
    print(f"  outcome-permutation null (real expression, screened): mean {N2['mean']} "
          f"sd {N2['sd']} p99 {N2['p99']} max {N2['max']}")

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n0 = len(cohort)
    fold = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    ann = {r["patient"]: r for r in csv.DictReader(
        open(os.path.join(H, "sample_annotation.tsv")), delimiter="\t")}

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
    T = np.array([surv[p][0] for p in pats], float)
    E = np.array([surv[p][1] for p in pats], float)
    F = np.array([fold[p] for p in pats]); n = len(pats)
    print(f"\ncohort {n0}; evaluable for time-to-event {n}; events {int(E.sum())}")

    # ---- clinical positive control (CS-1), external to every omics layer ---
    cp = os.path.join(XENA, "TCGA-BRCA.clinical.tsv.gz")
    cmd5 = hashlib.md5(open(cp, "rb").read()).hexdigest()
    clin = {}
    with gzip.open(cp, "rt", errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        scol = "ajcc_pathologic_stage.diagnoses"
        acol = "age_at_earliest_diagnosis_in_years.diagnoses.xena_derived"
        for r in rd:
            pid = r.get("sample", "")[:12]
            st = STAGE_MAP.get(str(r.get(scol, "")).strip().lower())
            try: ag = float(r.get(acol, ""))
            except (ValueError, TypeError): ag = None
            if pid and (st is not None or ag is not None):
                prev = clin.get(pid, (None, None))
                clin[pid] = (st if st is not None else prev[0],
                             ag if ag is not None else prev[1])
    CL = np.column_stack([
        np.array([clin.get(p, (np.nan, np.nan))[0] if clin.get(p, (None, None))[0] is not None
                  else np.nan for p in pats], float),
        np.array([clin.get(p, (np.nan, np.nan))[1] if clin.get(p, (None, None))[1] is not None
                  else np.nan for p in pats], float)])
    cl_ok = int((~np.isnan(CL).any(axis=1)).sum())
    print(f"clinical control: stage and age present for {cl_ok}/{n}")

    # ---- modalities -------------------------------------------------------
    K = CFG["variance_prefilter_per_modality"]
    ck = {nm: np.array(imap["maps"][key]["cohort_column_indices"])[keep]
          for nm, key in (("expression", "expression_tumor"),
                          ("methylation", "methylation_tumor"),
                          ("cnv", "cnv_tumor_ploidy_log2"),
                          ("mutation", "mutation_tumor"))}
    MOD = {}
    for nm, fn in (("expression", "expression_tumor.npy"),
                   ("methylation", "methylation_tumor.npy"),
                   ("cnv", "cnv_tumor_ploidy_log2.npy"),
                   ("mutation", "mutation_tumor.npy")):
        MOD[nm] = chunked_top_variance(os.path.join(P1, fn), ck[nm], K)
        print(f"  {nm:12s} {MOD[nm].shape}")
    for nm, fn in (("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")):
        a = np.load(os.path.join(H, fn))[:, keep]
        v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
        sel = np.argsort(-v)[:min(K, a.shape[0])]; sel.sort()
        MOD[nm] = np.asarray(a[sel, :], dtype=np.float32).T
        print(f"  {nm:12s} {MOD[nm].shape}")
    META = np.column_stack([
        np.array([float(ann[p]["purity_absolute"]) if ann[p]["purity_absolute"] != "NA"
                  else np.nan for p in pats]),
        np.array([float(ann[p]["ploidy_absolute"]) if ann[p]["ploidy_absolute"] != "NA"
                  else np.nan for p in pats])])
    SINGLE = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]
    k = CFG["features_per_modality_k"]; LAM = CFG["ridge_penalty"]

    def impute_fold(Xtr, Xte):
        med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        return (np.where(np.isfinite(Xtr), Xtr, med),
                np.where(np.isfinite(Xte), Xte, med))

    def impute_global(X):
        """ONLY for the two unsupervised diagnostics (CS-0 leading axis, B0
        k-means), which are computed on the whole cohort by construction and read
        no label. Declared, not hidden."""
        med = np.nanmedian(X, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        return np.where(np.isfinite(X), X, med)

    def pipeline(Xs, kk, fold_vec=None):
        """in-fold screen, in-fold scale, ridge Cox, pooled out-of-fold risk."""
        fv = F if fold_vec is None else fold_vec
        oof = np.full(n, np.nan); fits = []
        for f in sorted(set(fv)):
            tr, te = fv != f, fv == f
            if E[tr].sum() < 2 or te.sum() == 0: continue
            parts_tr, parts_te = [], []
            for X in Xs:
                Atr, Ate = impute_fold(X[tr], X[te])
                if Atr.shape[1] > kk:
                    sc_ = cox_score_univariate(Atr, T[tr], E[tr])
                    idx = np.argsort(-sc_)[:kk]
                else:
                    idx = np.arange(Atr.shape[1])
                sc = StandardScaler().fit(Atr[:, idx])
                parts_tr.append(sc.transform(Atr[:, idx]))
                parts_te.append(sc.transform(Ate[:, idx]))
            A = np.hstack(parts_tr); B = np.hstack(parts_te)
            b, info = cox_ridge_fit(A, T[tr], E[tr], LAM, return_info=True)
            fits.append(info)
            oof[te] = B @ b
        ok = ~np.isnan(oof)
        c = harrell_c(oof[ok], T[ok], E[ok]) if ok.sum() else float("nan")
        return c, {"folds_fitted": len(fits),
                   "non_converged": sum(0 if f["converged"] else 1 for f in fits),
                   "max_abs_coef": (round(max(f["max_abs_coef"] for f in fits), 3)
                                    if fits else None),
                   "max_gradient_norm": (float(max(f["gradient_norm"] for f in fits))
                                         if fits else None),
                   "patients_scored": int(ok.sum()),
                   "reasons": sorted({f["reason"] for f in fits})}

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "stage": "23 - GATE C-S",
      "criteria_fixed_by": "pre-registration record 17 section 6, before anything was fitted",
      "bar_provenance": "CS-2's bar is read at runtime from stage 22's no-signal null p99; it is "
                        "not typed into the gate script",
      "config": CFG, "cs_bars": BARS,
      "bar_rule": "each criterion is judged against the p99 of the no-signal null computed at ITS OWN covariate width and selection rule; a null borrowed across widths is a different criterion",
      "sources": {"survival": {"path": sp, "md5": md5},
                  "clinical": {"path": cp, "md5": cmd5},
                  "note": "read-only; not acquired by this programme"},
      "cohort": {"harmonised": n0, "evaluable": n, "events": int(E.sum()),
                 "censored": int(n - E.sum())},
      "rppa_caveat": "487 antibodies. A panel, never 'the proteome'.",
      "imputation": "median imputation INSIDE the training fold for every fitted model, as Gate C did. The two unsupervised diagnostics - CS-0's leading axis and the B0 k-means baseline - are whole-cohort by construction and use whole-cohort medians; this is declared, reads no label, and does not enter CS-2's comparison except through B0.",
      "null_pipeline_note": "stage 22's no-signal null, from which CS-2's bar is read, ran on random-normal features with no missing values, so the imputation rule cannot shift the bar."}

    # ---- CS-0 admissibility ----------------------------------------------
    print("\n=== CS-0 admissibility ===")
    axis = {}
    for nm in SINGLE:
        Z = StandardScaler().fit_transform(impute_global(MOD[nm]))
        U, S, Vt = np.linalg.svd(Z - Z.mean(axis=0), full_matrices=False)
        pc1 = U[:, 0] * S[0]
        c = harrell_c(pc1, T, E)
        axis[nm] = round(max(c, 1 - c), 4)
        print(f"  {nm:12s} unsupervised PC1 Harrell's C {axis[nm]:.4f}")
    rep["CS_0_admissibility"] = {
      "established_by": "PROVENANCE. Overall survival is recorded in the clinical follow-up "
                        "table and is not computed from any measured modality.",
      "supporting_diagnostic": "leading-axis concordance per modality, label-free, orientation "
                               "taken as max(c, 1-c) and declared",
      "leading_axis_harrell_c": axis,
      "reading": "for a censored outcome a high value would indicate strong ASSOCIATION, not "
                 "derivation, and would not by itself make the endpoint inadmissible. Contrast "
                 "Gate C's E1, where PC1 alone reached AUROC 0.9897 on a label that IS an "
                 "expression centroid call.",
      "verdict": "ADMISSIBLE"}

    # ---- CS-1 resolution --------------------------------------------------
    print("\n=== CS-1 resolution: clinical positive control ===")
    c_clin, i_clin = pipeline([CL], 2)
    BAR_CL = BARS["two_fixed_covariates"]
    print(f"  stage + age (Cox)            C {c_clin:.4f}   bar {BAR_CL:.4f} "
          f"(two fixed covariates, no screening)")
    resolved = bool(np.isfinite(c_clin) and c_clin > BAR_CL)
    rep["CS_1_resolution"] = {
      "control": "pathologic stage (ordinal I-IV) and age at diagnosis, both external to every "
                 "omics layer",
      "patients_with_both": cl_ok,
      "harrell_c": round(float(c_clin), 4) if np.isfinite(c_clin) else None,
      "bar": BAR_CL,
      "bar_source": "stage 22b, no-signal null for TWO FIXED covariates with no screening - the "
                    "control's own width. Judging it against the screened nulls "
                    "(0.6243 single modality, 0.6050 concatenation at p=60) would hold it to a selection-inflated bar it has no reason to clear.",
      "verdict": "RESOLVED" if resolved else "UNRESOLVED",
      "consequence": ("the endpoint carries recoverable signal at this sample size, so a PASS "
                      "would be a licence rather than an absence of evidence"
                      if resolved else
                      "the endpoint is NOT shown to be predictable at this sample size, so under "
                      "refusal 28 the gate returns NO VERDICT and no PASS may be issued")}

    # ---- CS-2 baselines ---------------------------------------------------
    print("\n=== CS-2 baselines ===")
    res = {}; FULL = {}
    cat = np.hstack([impute_global(MOD[nm]) for nm in SINGLE])
    cl2 = KMeans(n_clusters=2, n_init=10, random_state=CFG["seed"]).fit_predict(
        StandardScaler().fit_transform(cat)).astype(float)
    c0 = harrell_c(cl2, T, E); res["B0_degenerate_kmeans"] = round(max(c0, 1 - c0), 4)
    FULL["B0_degenerate_kmeans"] = float(max(c0, 1 - c0))
    INFO0 = {"folds_fitted": 0, "non_converged": 0, "max_abs_coef": None,
             "max_gradient_norm": 0.0, "patients_scored": int(n),
             "reasons": ["no fit: a whole-cohort unsupervised cluster assignment scored "
                         "directly, orientation taken as max(c, 1-c) and declared"]}
    print(f"  B0 concat+impute+kmeans      C {res['B0_degenerate_kmeans']:.4f}")
    _v, _i = pipeline([META], 2); res["B1_metadata_only"] = round(_v, 4)
    FULL["B1_metadata_only"] = float(_v); FULL["B1c_clinical_stage_age"] = float(c_clin)
    INFO = {"B0_degenerate_kmeans": INFO0, "B1_metadata_only": _i,
            "B1c_clinical_stage_age": i_clin}
    print(f"  B1 metadata (purity,ploidy)  C {res['B1_metadata_only']:.4f}")
    res["B1c_clinical_stage_age"] = round(float(c_clin), 4)
    print(f"  B1c clinical stage+age       C {res['B1c_clinical_stage_age']:.4f}")
    for nm in SINGLE:
        _v, _i = pipeline([MOD[nm]], k)
        res[f"B2_single_{nm}"] = round(_v, 4); INFO[f"B2_single_{nm}"] = _i
        FULL[f"B2_single_{nm}"] = float(_v)
        print(f"  B2 {nm:12s} alone        C {res[f'B2_single_{nm}']:.4f}"
              f"{'' if _i['non_converged'] == 0 else '  [NOT ESTIMABLE: '
                + str(_i['non_converged']) + '/' + str(_i['folds_fitted'])
                + ' folds did not converge]'}")
    _v, _i = pipeline([MOD[nm] for nm in SINGLE], k)
    res["B3_concat_k10_p60"] = round(_v, 4) if np.isfinite(_v) else None
    FULL["B3_concat_k10_p60"] = float(_v); INFO["B3_concat_k10_p60"] = _i
    print(f"  B3 concat k=10 (p=60)        C {res['B3_concat_k10_p60']}"
          f"  [{_i['non_converged']}/{_i['folds_fitted']} folds did not converge, "
          f"max|b| {_i['max_abs_coef']}]")
    _v, _i = pipeline([MOD[nm] for nm in SINGLE], 2)
    res["B3b_concat_k2_p12"] = round(_v, 4) if np.isfinite(_v) else None
    FULL["B3b_concat_k2_p12"] = float(_v); INFO["B3b_concat_k2_p12"] = _i
    print(f"  B3b concat k=2  (p=12)       C {res['B3b_concat_k2_p12']}"
          f"  [{_i['non_converged']}/{_i['folds_fitted']} folds did not converge]")

    omics = {kk: v for kk, v in res.items() if kk.startswith(("B0", "B2", "B3"))}
    def bar_for(name):
        if name.startswith("B0"): return BARS["one_fixed_covariate"]
        if name == "B3_concat_k10_p60": return BARS["concatenation_k10_p60"]
        if name == "B3b_concat_k2_p12": return BARS["concatenation_k2_p12"]
        return BARS["single_modality_screened"]
    def estimable(name):
        """A number is a result only if every fold converged and every patient was
        scored. A nan is NEVER read as 'within null' (pre-registration record 17, ruling 6).
        B0 is a direct unsupervised score with no fit, and carries that explicitly."""
        v = FULL.get(name); i = INFO.get(name)
        if i is None:
            return False
        return (v is not None and np.isfinite(v) and i.get("non_converged", 1) == 0
                and i.get("patients_scored", 0) == n)
    status = {}
    print("  baseline against its own-width bar:")
    for kk in omics:
        v = FULL.get(kk, float("nan")); b = bar_for(kk)
        if not estimable(kk):
            status[kk] = "NOT ESTIMABLE"
            i = INFO.get(kk, {})
            print(f"    {kk:28s} {str(v):>8}  bar {b:.4f}  NOT ESTIMABLE "
                  f"({i.get('non_converged')}/{i.get('folds_fitted')} folds, "
                  f"{i.get('patients_scored')}/{n} patients scored)")
        else:
            status[kk] = "ABOVE" if v > b else "within null"
            print(f"    {kk:28s} {v:8.4f}  bar {b:.4f}  {status[kk]}")
    above = sorted([kk for kk in omics if status[kk] == "ABOVE"])
    notest = sorted([kk for kk in omics if status[kk] == "NOT ESTIMABLE"])
    est = {kk: FULL[kk] for kk in omics if status[kk] != "NOT ESTIMABLE"}
    best_name = max(est, key=lambda z: est[z]) if est else None
    best = est[best_name] if best_name else float("nan")
    print(f"  --> best ESTIMABLE simple omics baseline {best_name} = {best:.4f} "
          f"(its bar {bar_for(best_name):.4f})" if best_name else
          "  --> no estimable simple omics baseline")

    # ---- CS-4 leakage -----------------------------------------------------
    print("\n=== CS-4 leakage diagnostic ===")
    rs = np.random.default_rng(CFG["seed"]).permutation(n) % len(set(F))
    c_rand, _ = pipeline([MOD["expression"]], k, fold_vec=rs)
    c_site = res["B2_single_expression"]
    c_fold = harrell_c(F.astype(float), T, E); c_fold = max(c_fold, 1 - c_fold)
    print(f"  random split {c_rand:.4f} vs site-grouped {c_site:.4f} "
          f"(gap {c_rand - c_site:+.4f})")
    print(f"  fold membership alone        C {c_fold:.4f}")

    # ---- verdict ----------------------------------------------------------
    if not resolved:
        verdict = "NO VERDICT (endpoint unresolvable at this sample size)"
    elif above:
        verdict = "FAIL"
    elif notest:
        # a PASS would rest on baselines that produced no number at all
        verdict = ("NO VERDICT (no baseline beat its null, but "
                   + ", ".join(notest) + " produced no estimable number, so a PASS "
                   "would rest on a missing comparison)")
    else:
        verdict = "PASS"
    print(f"\n==> GATE C-S: {verdict}")

    rep["CS_2_model_class"] = {
      "criterion": "PASS only if NO simple omics baseline exceeds the p99 of the no-signal null "
                   "computed at its own covariate width and selection rule",
      "baselines": res,
      "baselines_full_precision": {kk: repr(vv) for kk, vv in FULL.items()},
      "rounding_note": "the four-decimal values are for reading; every comparison against a bar "
                       "uses the full-precision value recorded here. Harrell's C on this cohort "
                       "has 14,971 comparable pairs, so its granularity is 6.68e-05 and two "
                       "baselines can agree to four decimals while differing.",
      "bar_applied_to_each": {kk: bar_for(kk) for kk in omics},
      "status_of_each": status,
      "fit_diagnostics": INFO,
      "estimability_rule": "a number is a result only if every fold converged and every patient "
                           "was scored; a nan is never read as 'within null' (pre-registration record 17 ruling 6)",
      "best_estimable_simple_omics_baseline": best_name,
      "best_harrell_c": best if np.isfinite(best) else None,
      "baselines_above_their_bar": above,
      "baselines_not_estimable": notest,
      "verdict": ("PASS" if (resolved and not above)
                  else ("FAIL" if resolved else "not evaluated - CS-1 unresolved"))}
    rep["CS_3_power_declaration"] = {
      "no_signal_null_screened_single": {"single_modality": n1["single_modality"]},
      "no_signal_null_concatenation_fixed_optimiser": CC,
      "stage22c_concatenation_null_superseded":
          "computed with a diverging plain Newton; 12 paired draws differ by up to 0.1064 in "
          "Harrell's C. Replaced by stage 22d. The single-modality null is unaffected: 30 paired "
          "draws, max difference 0.000e+00.",
      "no_signal_null_fixed_width": fw,
      "outcome_permutation_null": N2, "bars": BARS,
      "bars_are_the_nulls_own_p99": True,
      "concat_bar_at_or_above_permutation_p99":
          bool(BARS["concatenation_k10_p60"] >= N2["p99"]),
      "instrument_validation_in_this_run": V,
      "instrument_validation_in_the_null_run": PW["N3_instrument_validation"]}
    rep["CS_4_leakage"] = {
      "site_grouped_c": c_site, "random_split_c": round(float(c_rand), 4),
      "gap": round(float(c_rand - c_site), 4),
      "fold_membership_alone_c": round(float(c_fold), 4),
      "reading": "a positive gap means the random split is optimistic and the site-grouped "
                 "design was the right primary"}
    perfold = {int(f): {"n": int((F == f).sum()), "events": int(E[F == f].sum())}
               for f in sorted(set(F))}
    rep["CS_5_arithmetic"] = {
      "events": int(E.sum()), "events_per_fold": perfold,
      "events_per_variable_single": round(float(E.sum()) / k, 2),
      "events_per_variable_concat": round(float(E.sum()) / (k * len(SINGLE)), 2),
      "k_set_from": "the event count, not from performance"}
    rep["gate_C_S"] = {"verdict": verdict,
      "meaning": "PASS licenses complexity on this endpoint. FAIL forbids building or claiming a "
                 "novel architecture for it. NO VERDICT means the endpoint could not judge the "
                 "question and neither answer may be reported.",
      "condition_on_any_PASS": "a PASS here means the endpoint carries signal (CS-1, clinical) "
                 "and that no simple OMICS model extracts anything above the no-signal null. It "
                 "licenses building, not succeeding: any architecture built under it must be "
                 "evaluated against the CLINICAL baseline, never against noise, and must beat it "
                 "to be worth reporting. If omics carries no prognostic information at this event "
                 "count, complexity will not recover it, and that too is a reportable result.",
      "not_permitted": ["S* in any form",
                        "any architecture-novelty claim on a FAILED or NO VERDICT endpoint",
                        "re-reading Gate C's subtype FAIL as evidence about integration "
                        "(refusal 27, pre-registration record 17 ruling 3)"]}

    with open(os.path.join(out, "GATE_CS_VERDICT.json"), "w") as fh:
        json.dump(rep, fh, indent=1)
    print(f"written: {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
