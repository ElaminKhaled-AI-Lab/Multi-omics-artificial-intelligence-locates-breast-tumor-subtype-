#!/usr/bin/env python3
"""
Project 2, stage 09 - GATE X-DOUBLE-PRIME, the well-posed circularity test.

Pre-registration record 8 withdrew the INTERPRETATION of Gate X-prime's X'-1 as
ill-posed: the contrast is `CRISPR - RNAi`, an exact linear function of the two
effect magnitudes, so no feature set can separate precision from magnitude on
that target. The well-posed question, fixed in session 8 section 3:

    Given a gene's CRISPR effect, is its RNAi score predicted by the PRECISION
    of the RNAi measurement?

Conditioning on the CRISPR effect leaves the RNAi score free to vary, so the test
can pass. The mechanism under test is DEMETER2's hierarchical shrinkage, which
makes a signed prediction: uncertain RNAi scores are pulled toward zero, so the
posterior SD should correlate NEGATIVELY with the conditioned residual.

Both screens are calibrated per cell line against the EXTERNAL Hart reference
sets - two anchors, no free parameters, same anchors for both screens.

All thresholds are in GATES below, fixed by pre-registration record 8 before this file
read a matrix. The pre-registration record recorded itself SPLIT on the outcome (M5 expects
X''-1 to pass, M4 expects it to fail, M3 expects X''-3 to fail regardless).

Usage:  python3 code/09_gate_x_double_prime.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
import numpy as np

GATES = {
    "x1_fail_r2": 0.20,                   # tighter than X'-1's 0.25
    "x2_fail_partial_spearman_at_or_below": -0.30,
    "x3_min_share_real_dependencies_in_equivalent_class": 0.50,
    "x4_entry_min_share_dep_lines": 0.30,
    "entry_dep_threshold": -0.5,
    "delta_equivalence": 0.25,
    "alpha_one_sided": 0.05,
    "cv_folds": 5,
    "cv_grouping": "chromosome (gnomAD constraint table)",
    "calibration": "per cell line, affine: median(Hart non-essentials) -> 0, "
                   "median(Hart core essentials) -> -1, applied identically to both screens",
    "min_calibration_separation": 0.20,   # a line whose anchors are closer than this is dropped
}
RNAI_PRECISION_FEATURES = [
    "d2_posterior_sd_mean",      # posterior SD of the gene score, the shrinkage quantity
    "n_shrna",                   # distinct hairpins mapped to the gene
    "shrna_multitarget_mean",    # mean number of genes each of those hairpins maps to
    "d2_screen_signal_mean",     # mean DEMETER2 gene_slope of contributing lines
    "n_lines_used",
]
EXCLUDED_FEATURE = ("DEMETER2 Geff hairpin knockdown efficacy - inferred from the phenotype "
                    "being predicted, so circular; excluded on the same ground that "
                    "disqualified DepMap inferred guide efficacy at Gate D2")

def norm_gene(g: str) -> str:
    return g.strip().strip('"').split(" (")[0]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    BL = os.path.join(root, "results", "02_acquire", "baselines_dosage")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "09_gate_x_double_prime"); os.makedirs(out, exist_ok=True)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "criteria_fixed_by": "pre-registration record 8 section 3, before any matrix was read",
           "gates": GATES, "rnai_precision_features": RNAI_PRECISION_FEATURES,
           "excluded_feature": EXCLUDED_FEATURE,
           "era_gap": "DEMETER2 RNAi (2020) against DepMap CRISPR 24Q4 (2024); cross-era."}

    def read_set(p):
        s = set()
        with open(p) as fh:
            next(fh)
            for ln in fh:
                g = ln.split("\t")[0].strip()
                if g: s.add(g)
        return s
    CEG = read_set(os.path.join(RG, "CEGv2.txt")); NEG = read_set(os.path.join(RG, "NEGv1.txt"))
    rep["reference_sets"] = {"hart_core_essential": len(CEG), "hart_non_essential": len(NEG),
        "source": "results/02_acquire/reference_genesets/PROVENANCE.json",
        "why": "external to both screens, which is what makes the calibration non-circular"}

    # ---- shared lines --------------------------------------------------
    models = list(csv.DictReader(open(os.path.join(DM, "Model.csv"), encoding="utf-8")))
    ccle_to_model = {m["CCLEName"]: m["ModelID"] for m in models if m.get("CCLEName")}
    lineage = {m["ModelID"]: m.get("OncotreeLineage", "") for m in models}
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        d2_cols = [c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        cr_hdr = fh.readline().rstrip("\n").split(",")
        cr_models = [ln.split(",", 1)[0] for ln in fh]
    cr_pos = {m: i for i, m in enumerate(cr_models)}
    shared = {c: ccle_to_model[c] for c in d2_cols
              if c in ccle_to_model and ccle_to_model[c] in cr_pos}
    shared_ccle = sorted(shared); model_order = [shared[c] for c in shared_ccle]
    nL = len(shared_ccle)
    print(f"shared lines: {nL} ({sum(1 for m in model_order if lineage.get(m)=='Breast')} breast)")

    # ---- CRISPR matrix -------------------------------------------------
    cr_gene_idx = {norm_gene(g): j for j, g in enumerate(cr_hdr) if j > 0}
    want = {m: i for i, m in enumerate(model_order)}
    CR = np.full((nL, len(cr_hdr)), np.nan)
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            v = rest.rstrip("\n").split(",")
            CR[i, 1:1+len(v)] = [np.nan if x in ("", "NA") else float(x) for x in v]

    # ---- per-line calibration anchors ----------------------------------
    def med_over(cols):
        idx = [cr_gene_idx[g] for g in cols if g in cr_gene_idx]
        return np.nanmedian(CR[:, idx], axis=1)
    cr_neg, cr_ceg = med_over(NEG), med_over(CEG)

    col_pos = {c: i + 1 for i, c in enumerate(d2_cols)}
    keep = np.array([col_pos[c] for c in shared_ccle])
    d2_neg_acc, d2_ceg_acc = [], []
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(","); g = norm_gene(f[0])
            if g not in NEG and g not in CEG: continue
            v = np.array([float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep])
            (d2_neg_acc if g in NEG else d2_ceg_acc).append(v)
    d2_neg = np.nanmedian(np.vstack(d2_neg_acc), axis=0)
    d2_ceg = np.nanmedian(np.vstack(d2_ceg_acc), axis=0)

    sep_cr = cr_neg - cr_ceg; sep_d2 = d2_neg - d2_ceg
    good = (sep_cr >= GATES["min_calibration_separation"]) & (sep_d2 >= GATES["min_calibration_separation"])
    rep["calibration"] = {
        "lines_before": int(nL), "lines_kept": int(good.sum()),
        "lines_dropped": int((~good).sum()),
        "crispr_anchor_separation": {"median": round(float(np.nanmedian(sep_cr)), 4),
            "min": round(float(np.nanmin(sep_cr)), 4)},
        "demeter2_anchor_separation": {"median": round(float(np.nanmedian(sep_d2)), 4),
            "min": round(float(np.nanmin(sep_d2)), 4)},
        "note": "a line whose two anchors are closer than "
                f"{GATES['min_calibration_separation']} cannot be calibrated and is dropped"}
    print(f"calibration: kept {int(good.sum())}/{nL} lines; "
          f"anchor separation median CRISPR {np.nanmedian(sep_cr):.3f}, "
          f"DEMETER2 {np.nanmedian(sep_d2):.3f}")

    def cal_cr(x): return (x - cr_neg) / sep_cr
    def cal_d2(x): return (x - d2_neg) / sep_d2

    # ---- shRNA precision features --------------------------------------
    hp_genes = {}; gene_hp = {}
    with open(os.path.join(D2, "shRNA-mapping.csv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            bc = r["Barcode Sequence"].strip(); g = r["Gene Symbol"].strip()
            hp_genes.setdefault(bc, set()).add(g); gene_hp.setdefault(g, set()).add(bc)
    slope = {}
    with open(os.path.join(D2, "D2_combined_CL_data.csv"), encoding="utf-8") as fh:
        rd = csv.reader(fh); hdr = next(rd); si = hdr.index("gene_slope")
        for row in rd:
            try: slope[row[0].strip().strip('"')] = float(row[si])
            except (ValueError, IndexError): pass
    slope_vec = np.array([slope.get(c, np.nan) for c in shared_ccle])

    # ---- per gene, strict entry, calibrated ----------------------------
    from scipy import stats
    thr = GATES["entry_dep_threshold"]; need = GATES["x4_entry_min_share_dep_lines"]
    delta = GATES["delta_equivalence"]
    rows = []
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fs, \
         open(os.path.join(D2, "D2_combined_gene_dep_score_SDs.csv"), encoding="utf-8") as fd:
        fs.readline(); fd.readline()
        for ls, ld in zip(fs, fd):
            f1 = ls.rstrip("\n").split(","); f2 = ld.rstrip("\n").split(",")
            g = norm_gene(f1[0])
            if norm_gene(f2[0]) != g: raise SystemExit("refusing: score/SD files not aligned")
            j = cr_gene_idx.get(g)
            if j is None: continue
            rv = np.array([float(f1[p]) if f1[p] not in ("", "NA") else np.nan for p in keep])
            sdv = np.array([float(f2[p]) if f2[p] not in ("", "NA") else np.nan for p in keep])
            cv = CR[:, j]
            rc, cc = cal_d2(rv), cal_cr(cv)
            usable = good & ~np.isnan(rc) & ~np.isnan(cc)
            if usable.sum() < 10: continue
            dep = usable & ((rc <= thr) | (cc <= thr))
            if dep.sum() / max(1, usable.sum()) < need: continue   # X''-4 strict entry
            m = dep                                               # contrast on dependency lines only
            d = cc[m] - rc[m]; n = int(m.sum())
            if n < 3: continue
            sd = float(d.std(ddof=1)); se = sd / np.sqrt(n)
            hp = gene_hp.get(g, set())
            rows.append({"gene": g, "n_lines_used": n,
                "share_dep_lines": round(float(dep.sum() / usable.sum()), 4),
                "cr_cal_mean": float(cc[m].mean()), "d2_cal_mean": float(rc[m].mean()),
                "contrast_cal": float(d.mean()), "se_contrast": float(se),
                "d2_posterior_sd_mean": float(np.nanmean(sdv[m])),
                "n_shrna": len(hp),
                "shrna_multitarget_mean": float(np.mean([len(hp_genes[b]) for b in hp])) if hp else np.nan,
                "d2_screen_signal_mean": float(np.nanmean(slope_vec[m]))})
    print(f"genes entering under the STRICT rule: {len(rows)} "
          f"(Gate X-prime's lenient rule gave 3869)")
    if len(rows) < 50:
        rep["gate_X_double_prime"] = {"verdict": "FAIL",
            "reason": f"only {len(rows)} genes survive the strict entry rule"}
        json.dump(rep, open(os.path.join(out, "GATE_X2_VERDICT.json"), "w"), indent=2)
        print("GATE X'': FAIL (too few genes)"); return 0

    genes = [r["gene"] for r in rows]
    cc_m = np.array([r["cr_cal_mean"] for r in rows])
    dc_m = np.array([r["d2_cal_mean"] for r in rows])
    con = np.array([r["contrast_cal"] for r in rows]); se = np.array([r["se_contrast"] for r in rows])
    rep["strict_entry"] = {"criterion": f"dependency <= {thr} in >= {need:.0%} of usable lines, "
            "and the contrast computed only over lines where a screen calls the dependency",
        "genes_entering": len(rows), "genes_under_lenient_rule_at_X_prime": 3869,
        "median_contrast_calibrated": round(float(np.median(con)), 4),
        "mean_cr_cal": round(float(cc_m.mean()), 4), "mean_d2_cal": round(float(dc_m.mean()), 4),
        "verdict": "APPLIED"}

    # ---- conditioning: RNAi score given CRISPR score -------------------
    from sklearn.ensemble import GradientBoostingRegressor, GradientBoostingClassifier
    from sklearn.linear_model import Ridge
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import r2_score
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    cond = GradientBoostingRegressor(random_state=20261121).fit(cc_m.reshape(-1, 1), dc_m)
    resid = dc_m - cond.predict(cc_m.reshape(-1, 1))
    rep["conditioning"] = {
        "target": "residual of the calibrated RNAi score after a flexible fit on the "
                  "calibrated CRISPR score; negative means RNAi weaker than CRISPR predicts",
        "r2_of_crispr_on_rnai": round(float(r2_score(dc_m, cond.predict(cc_m.reshape(-1, 1)))), 4),
        "residual_sd": round(float(resid.std(ddof=1)), 4)}

    chrom = {}; loeuf = {}
    with gzip.open(os.path.join(BL, "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"), "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        gi, ci, li = h.index("gene"), h.index("chromosome"), h.index("oe_lof_upper")
        for ln in fh:
            f = ln.rstrip("\n").split("\t"); chrom[f[gi]] = f[ci]
            try: loeuf[f[gi]] = float(f[li])
            except ValueError: pass
    ph = {}
    with gzip.open(os.path.join(BL, "Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz"), "rt") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split("\t"); ph[f[0]] = (float(f[1]), float(f[2]))

    grp = np.array([chrom.get(g, "UNKNOWN") for g in genes]); ok = grp != "UNKNOWN"
    X = np.nan_to_num(np.array([[r[f] for f in RNAI_PRECISION_FEATURES] for r in rows])[ok], nan=0.0)
    y = resid[ok]; g_ = grp[ok]
    gkf = GroupKFold(n_splits=GATES["cv_folds"])
    def oos_r2(mk, X, y, groups):
        p = np.empty(len(y))
        for tr, te in gkf.split(X, y, groups=groups):
            m = mk(); m.fit(X[tr], y[tr]); p[te] = m.predict(X[te])
        return r2_score(y, p)
    r2_ridge = oos_r2(lambda: make_pipeline(StandardScaler(), Ridge(alpha=1.0)), X, y, g_)
    r2_gb = oos_r2(lambda: GradientBoostingRegressor(random_state=20261121), X, y, g_)
    r2_best = max(r2_ridge, r2_gb)
    rep["X2_1"] = {"criterion": f"out-of-sample R^2 < {GATES['x1_fail_r2']} from RNAi-side "
            "precision features on the conditioned residual",
        "n_genes": int(ok.sum()), "groups": int(len(set(g_))),
        "r2_ridge": round(float(r2_ridge), 4), "r2_gradient_boosting": round(float(r2_gb), 4),
        "r2_best": round(float(r2_best), 4),
        "per_feature_oos_r2": {f: round(float(oos_r2(
            lambda: GradientBoostingRegressor(random_state=20261121),
            X[:, [k]], y, g_)), 4) for k, f in enumerate(RNAI_PRECISION_FEATURES)},
        "verdict": "FAIL" if r2_best >= GATES["x1_fail_r2"] else "PASS"}
    print(f"X''-1: R2 ridge {r2_ridge:.4f}, GB {r2_gb:.4f} -> {rep['X2_1']['verdict']}")

    # ---- X''-2 the shrinkage mechanism, signed --------------------------
    sdv = np.array([r["d2_posterior_sd_mean"] for r in rows])[ok]
    rho = stats.spearmanr(sdv, y).statistic
    rep["X2_2"] = {"criterion": "the hierarchical-shrinkage prediction: posterior SD should "
            "correlate NEGATIVELY with the conditioned residual if shrinkage drives the "
            f"discordance. FAIL at rho <= {GATES['x2_fail_partial_spearman_at_or_below']}",
        "partial_spearman": round(float(rho), 4),
        "verdict": "FAIL" if rho <= GATES["x2_fail_partial_spearman_at_or_below"] else "PASS",
        "reading": ("shrinkage is the mechanism" if rho <= GATES["x2_fail_partial_spearman_at_or_below"]
                    else "the signed shrinkage prediction is not met at the pre-set size")}
    print(f"X''-2: partial Spearman {rho:.4f} -> {rep['X2_2']['verdict']}")

    # ---- X''-3 does the equivalent class contain real dependencies? -----
    dfree = np.array([r["n_lines_used"] for r in rows]) - 1
    crit = stats.t.ppf(1 - GATES["alpha_one_sided"], dfree)
    sev = np.where(se > 0, se, np.nan)
    lo, hi = con - crit * sev, con + crit * sev
    equiv = (lo > -delta) & (hi < delta)
    both_dep = (cc_m <= thr) & (dc_m <= thr)
    share = float((equiv & both_dep).sum() / equiv.sum()) if equiv.sum() else 0.0
    rep["X2_3"] = {"criterion": "at least "
            f"{GATES['x3_min_share_real_dependencies_in_equivalent_class']:.0%} of the "
            "equivalent class must be a dependency in BOTH calibrated screens",
        "equivalent_class_n": int(equiv.sum()),
        "of_which_dependency_in_both": int((equiv & both_dep).sum()),
        "share": round(share, 4),
        "comparison_at_X_prime": {"share": 0.063, "n": 1456},
        "verdict": "FAIL" if share < GATES["x3_min_share_real_dependencies_in_equivalent_class"] else "PASS"}
    print(f"X''-3: equivalent class {int(equiv.sum())}, dependency in both "
          f"{int((equiv & both_dep).sum())} = {share:.1%} -> {rep['X2_3']['verdict']}")

    # ---- baselines on the conditioned residual -------------------------
    def base(fn, cov, name):
        sel = np.array([g in cov for g in np.array(genes)[ok]])
        if sel.sum() < 100: return {"name": name, "n_covered": int(sel.sum()), "note": "too few"}
        Xb = np.array([fn(g) for g in np.array(genes)[ok][sel]])
        return {"name": name, "n_covered": int(sel.sum()),
                "r2": round(float(oos_r2(lambda: make_pipeline(StandardScaler(), Ridge(alpha=1.0)),
                                         Xb, y[sel], g_[sel])), 4)}
    rep["baselines"] = {"loeuf": base(lambda g: [loeuf[g]], loeuf, "LOEUF"),
        "phaplo_ptriplo": base(lambda g: list(ph[g]), ph, "pHaplo / pTriplo"),
        "note": "pHaplo/pTriplo are autosomal only; uncovered is not unconstrained"}
    print("baselines:", json.dumps(rep["baselines"]))

    # ---- the continuous truth comparison, descriptive only -------------
    hm = json.load(open(os.path.join(root, "results", "08_pseudobulk_and_hmr",
                                     "PSEUDOBULK_AND_HMR.json")))
    hmr = {g: v["median_primary"]["hmr"] for g, v in
           hm["part_b_measured_half_maximal_residual"]["per_gene"].items()
           if v["median_primary"]["hmr"] is not None}
    byg = {r["gene"]: r for r in rows}
    pairs = [(g, hmr[g], byg[g]["contrast_cal"]) for g in sorted(hmr) if g in byg]
    tc = {"n_pairs": len(pairs), "quantity": "measured half-maximal residual (NOT called S*; "
          "Gate X has not passed)", "pairs": [{"gene": g, "hmr": h, "contrast_cal": round(c, 4)}
                                              for g, h, c in pairs]}
    if len(pairs) >= 5:
        a = np.array([p[1] for p in pairs]); b = np.array([p[2] for p in pairs])
        r = stats.spearmanr(a, b)
        z = np.arctanh(np.clip(r.statistic, -0.999, 0.999)); sez = 1/np.sqrt(len(pairs)-3)
        tc.update({"spearman": round(float(r.statistic), 4), "p_value": float(r.pvalue),
                   "ci95": [round(float(np.tanh(z-1.96*sez)), 4), round(float(np.tanh(z+1.96*sez)), 4)]})
    tc["binding_caveat"] = ("descriptive only. No threshold is set on this correlation and no "
        "claim rests on it. Gate D3 FAILED; these genes are pan-essential and measured in one "
        "leukaemia line, K562.")
    rep["continuous_truth_check"] = tc
    print("continuous truth check:", {k: tc.get(k) for k in ("n_pairs", "spearman", "ci95")})

    sub = {k: rep[k]["verdict"] for k in ["X2_1", "X2_2", "X2_3"]}
    overall = "PASS" if all(v == "PASS" for v in sub.values()) else "FAIL"
    rep["gate_X_double_prime"] = {"sub_verdicts": sub, "strict_entry": "APPLIED",
        "verdict": overall,
        "no_S_star": "S* may not be named on this output whatever the verdict; Gate X has not run."}
    json.dump(rep, open(os.path.join(out, "GATE_X2_VERDICT.json"), "w"), indent=2)
    with open(os.path.join(out, "gene_contrast_calibrated.tsv"), "w", newline="") as fh:
        flds = list(rows[0].keys()) + ["conditioned_residual", "ci90_lo", "ci90_hi", "equivalent"]
        w = csv.DictWriter(fh, fieldnames=flds, delimiter="\t"); w.writeheader()
        for i, r in enumerate(rows):
            r = dict(r); r.update({"conditioned_residual": round(float(resid[i]), 4),
                "ci90_lo": round(float(lo[i]), 4), "ci90_hi": round(float(hi[i]), 4),
                "equivalent": bool(equiv[i])})
            w.writerow(r)
    print("\nGATE X-DOUBLE-PRIME:", overall, sub)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
