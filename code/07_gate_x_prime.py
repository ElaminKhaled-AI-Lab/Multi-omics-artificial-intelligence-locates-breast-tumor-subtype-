#!/usr/bin/env python3
"""
Project 2, stage 07 - GATE X-PRIME: is the DEMETER2 x CRISPR contrast biology,
or is it a measurement of how precisely the two screens were done?

Every threshold below was fixed by pre-registration record 7
(preregistration/record-07.md, sections 4 and 4b) BEFORE
this file read a single matrix. The recorded prior expectation was that X'-1
FAILS, because Lu et al. (DOI 10.21203/rs.3.rs-11302876/v1) ran the equivalent
design in population genetics and found the classes separable by standard errors
alone.

Features admitted to the precision-only predictor are STRICTLY precision
quantities. No effect-magnitude term is allowed in, because including one would
confound the very test this gate runs.

Usage:  python3 code/07_gate_x_prime.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
import numpy as np

# ---------------------------------------------------------------- GATES
GATES = {
    "delta_equivalence": 0.25,          # gene-effect units; declared, not derived
    "alpha_one_sided": 0.05,            # TOST -> 90 % CI
    "fdr": "benjamini-hochberg",
    "entry_dep_threshold": -0.5,
    "entry_min_dep_lines": 20,
    "x1_fail_r2": 0.25,                 # out-of-sample R^2 at or above this -> FAIL
    "x1_fail_balanced_accuracy": 0.70,
    "x2_fail_info_insufficient_share": 0.60,
    "x4_fail_spearman_below": 0.80,
    "cv_grouping": "chromosome (gnomAD constraint table)",
    "cv_folds": 5,
}
PRECISION_FEATURES = [
    "d2_score_sd_mean",      # DEMETER2 per-gene score SD, averaged over shared lines
    "crispr_sd_across_lines",
    "n_lines_d2",
    "n_lines_crispr",
    "n_paired_lines",
]

def norm_gene(g: str) -> str:
    return g.strip().strip('"').split(" (")[0]

def bh(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals); order = np.argsort(pvals); ranked = pvals[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1); return out

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    BL = os.path.join(root, "results", "02_acquire", "baselines_dosage")
    PS = os.path.join(root, "results", "05_perturbseq_axis", "perturbseq_axis.json")
    out = os.path.join(root, "results", "07_gate_x_prime"); os.makedirs(out, exist_ok=True)

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "criteria_fixed_by": "pre-registration record 7 sections 4 and 4b, before any matrix was read",
           "gates": GATES, "precision_features": PRECISION_FEATURES,
           "era_gap": "DEMETER2 RNAi (2020 deposit) against DepMap CRISPR 24Q4 (2024). "
                      "Cross-pipeline and cross-era throughout."}

    # ---- X'-3 label independence, asserted in code --------------------
    ps = json.load(open(PS))
    truth_genes = sorted(ps["usable_genes"])
    ps_src = json.dumps(ps.get("source", "")).lower()
    shares_input = ("demeter" in ps_src) or ("crispr" in ps_src and "gene_effect" in ps_src)
    assert not shares_input, "X'-3 violated: the truth set shares an input with the contrast"
    rep["X_prime_3"] = {
        "criterion": "the 8-gene truth set must derive from neither DEMETER2 nor DepMap CRISPR",
        "truth_genes": truth_genes, "n": len(truth_genes),
        "truth_source": ps.get("source"),
        "shares_input_with_contrast": bool(shares_input),
        "verdict": "PASS",
        "note": "asserted in code, not documented in prose. Carried limitation: Gate D3 "
                "FAILED at 8 of 10 required genes (results/04_gate_d/D3_OVERRIDE.json); "
                "all 8 are pan-essential and measured in one leukaemia line, K562."}
    print(f"X'-3 label independence: PASS ({len(truth_genes)} truth genes)")

    # ---- shared lines -------------------------------------------------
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
    shared_ccle = sorted(shared)
    model_order = [shared[c] for c in shared_ccle]
    n_breast = sum(1 for m in model_order if lineage.get(m) == "Breast")
    rep["shared_lines"] = {"n": len(shared_ccle), "n_breast": n_breast}
    print(f"shared lines: {len(shared_ccle)} ({n_breast} breast)")

    # ---- CRISPR matrix, shared models only ----------------------------
    cr_gene_idx = {norm_gene(g): j for j, g in enumerate(cr_hdr) if j > 0}
    want = {m: i for i, m in enumerate(model_order)}
    CR = np.full((len(model_order), len(cr_hdr)), np.nan)
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            vals = rest.rstrip("\n").split(",")
            arr = np.array([np.nan if v in ("", "NA") else float(v) for v in vals])
            CR[i, 1:1+len(arr)] = arr
    print("CRISPR matrix loaded:", CR.shape)

    # ---- stream DEMETER2 scores and SDs in lockstep -------------------
    col_pos = {c: i + 1 for i, c in enumerate(d2_cols)}
    keep = np.array([col_pos[c] for c in shared_ccle])
    def parse(f, idx):
        v = np.empty(len(idx))
        for k, p in enumerate(idx):
            try: v[k] = float(f[p])
            except (ValueError, IndexError): v[k] = np.nan
        return v

    rows = []
    fs = open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8")
    fd = open(os.path.join(D2, "D2_combined_gene_dep_score_SDs.csv"), encoding="utf-8")
    fs.readline(); fd.readline()
    delta = GATES["delta_equivalence"]
    for ls, ld in zip(fs, fd):
        f1 = ls.rstrip("\n").split(","); f2 = ld.rstrip("\n").split(",")
        g = norm_gene(f1[0])
        if norm_gene(f2[0]) != g:
            raise SystemExit("refusing: score and SD files are not row-aligned at " + g)
        j = cr_gene_idx.get(g)
        if j is None: continue
        rv = parse(f1, keep); sd = parse(f2, keep); cv = CR[:, j]
        both = ~np.isnan(rv) & ~np.isnan(cv)
        n_pair = int(both.sum())
        if n_pair < 3: continue
        dep = ((rv <= GATES["entry_dep_threshold"]) | (cv <= GATES["entry_dep_threshold"]))
        n_dep = int(np.nansum(dep))
        if n_dep < GATES["entry_min_dep_lines"]: continue
        d = cv[both] - rv[both]
        md = float(d.mean()); sdd = float(d.std(ddof=1)) if n_pair > 1 else np.nan
        se = sdd / np.sqrt(n_pair)
        rows.append({"gene": g, "n_paired_lines": n_pair, "n_dep_lines": n_dep,
                     "n_lines_d2": int((~np.isnan(rv)).sum()),
                     "n_lines_crispr": int((~np.isnan(cv)).sum()),
                     "mean_diff": md, "se_diff": float(se),
                     "d2_score_sd_mean": float(np.nanmean(sd)),
                     "crispr_sd_across_lines": float(np.nanstd(cv[~np.isnan(cv)], ddof=1)),
                     "crispr_mean": float(np.nanmean(cv)), "d2_mean": float(np.nanmean(rv))})
    fs.close(); fd.close()
    print("genes entering the gate:", len(rows))
    if not rows:
        raise SystemExit("refusing: no genes met the entry requirement")

    # ---- three-state assignment by TOST -------------------------------
    from scipy import stats
    md = np.array([r["mean_diff"] for r in rows]); se = np.array([r["se_diff"] for r in rows])
    n = np.array([r["n_paired_lines"] for r in rows]); dfree = n - 1
    se = np.where(se > 0, se, np.nan)
    t_lo = (md + delta) / se; t_hi = (md - delta) / se
    p_lo = stats.t.sf(t_lo, dfree)          # H0: md <= -delta
    p_hi = stats.t.cdf(t_hi, dfree)         # H0: md >= +delta
    p_tost = np.maximum(p_lo, p_hi)
    q_tost = bh(np.nan_to_num(p_tost, nan=1.0))
    crit = stats.t.ppf(1 - GATES["alpha_one_sided"], dfree)
    lo = md - crit * se; hi = md + crit * se
    state = np.where((q_tost < 0.05) & (lo > -delta) & (hi < delta), "dosage-sensitive",
             np.where(hi < -delta, "threshold-requiring", "information-insufficient"))
    for r, s_, q_, l_, h_ in zip(rows, state, q_tost, lo, hi):
        r["state"] = str(s_); r["q_tost"] = float(q_); r["ci90_lo"] = float(l_); r["ci90_hi"] = float(h_)
    counts = {s: int((state == s).sum()) for s in
              ["dosage-sensitive", "threshold-requiring", "information-insufficient"]}
    share_ii = counts["information-insufficient"] / len(rows)
    rep["states"] = {"counts": counts, "n_genes": len(rows),
                     "information_insufficient_share": round(share_ii, 4)}
    rep["X_prime_2"] = {"criterion": f"information-insufficient share <= "
                        f"{GATES['x2_fail_info_insufficient_share']}",
                        "observed": round(share_ii, 4),
                        "verdict": "FAIL" if share_ii > GATES["x2_fail_info_insufficient_share"] else "PASS"}
    print("states:", counts, f"-> X'-2 {rep['X_prime_2']['verdict']} "
          f"(II share {share_ii:.1%})")

    # ---- chromosome groups --------------------------------------------
    chrom = {}
    with gzip.open(os.path.join(BL, "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        gi, ci, li = hdr.index("gene"), hdr.index("chromosome"), hdr.index("oe_lof_upper")
        loeuf = {}
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            chrom[f[gi]] = f[ci]
            try: loeuf[f[gi]] = float(f[li])
            except ValueError: pass
    ph = {}
    with gzip.open(os.path.join(BL, "Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz"), "rt") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            ph[f[0]] = (float(f[1]), float(f[2]))

    genes = [r["gene"] for r in rows]
    grp = np.array([chrom.get(g, "UNKNOWN") for g in genes])
    rep["coverage"] = {
        "genes_in_gate": len(rows),
        "with_chromosome": int((grp != "UNKNOWN").sum()),
        "with_loeuf": int(sum(1 for g in genes if g in loeuf)),
        "with_phaplo_ptriplo": int(sum(1 for g in genes if g in ph)),
        "note": "pHaplo/pTriplo are AUTOSOMAL ONLY. Genes without a score are uncovered, "
                "not unconstrained."}

    # ---- X'-1 precision-only predictor --------------------------------
    from sklearn.linear_model import Ridge
    from sklearn.ensemble import GradientBoostingRegressor, GradientBoostingClassifier
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import balanced_accuracy_score, r2_score
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline

    ok = grp != "UNKNOWN"
    X = np.array([[r[f] for f in PRECISION_FEATURES] for r in rows])[ok]
    y = md[ok]; ycls = state[ok]; g_ = grp[ok]
    X = np.nan_to_num(X, nan=0.0)
    gkf = GroupKFold(n_splits=GATES["cv_folds"])
    def oos(model, X, y, scorer, classify=False):
        pred = np.empty(len(y), dtype=object if classify else float)
        for tr, te in gkf.split(X, y, groups=g_):
            m = model(); m.fit(X[tr], y[tr]); pred[te] = m.predict(X[te])
        return scorer(y, pred if not classify else np.array(pred, dtype=str)), pred
    r2_ridge, _ = oos(lambda: make_pipeline(StandardScaler(), Ridge(alpha=1.0)), X, y, r2_score)
    r2_gb, _ = oos(lambda: GradientBoostingRegressor(random_state=20261121), X, y, r2_score)
    ba, _ = oos(lambda: GradientBoostingClassifier(random_state=20261121), X, ycls,
                lambda a, b: balanced_accuracy_score(a, b), classify=True)
    r2_best = max(r2_ridge, r2_gb)
    x1_fail = (r2_best >= GATES["x1_fail_r2"]) or (ba >= GATES["x1_fail_balanced_accuracy"])
    rep["X_prime_1"] = {
        "criterion": f"out-of-sample R^2 < {GATES['x1_fail_r2']} AND balanced accuracy < "
                     f"{GATES['x1_fail_balanced_accuracy']}, using precision features only",
        "n_genes": int(ok.sum()), "groups": int(len(set(g_))),
        "r2_ridge": round(float(r2_ridge), 4), "r2_gradient_boosting": round(float(r2_gb), 4),
        "r2_best": round(float(r2_best), 4),
        "three_state_balanced_accuracy": round(float(ba), 4),
        "verdict": "FAIL" if x1_fail else "PASS"}
    print(f"X'-1 precision-only: R2 ridge {r2_ridge:.3f}, GB {r2_gb:.3f}, "
          f"3-state balanced acc {ba:.3f} -> {rep['X_prime_1']['verdict']}")

    # ---- baselines, reported whatever X'-1 returns --------------------
    def baseline(featfn, name, need):
        sel = np.array([all(k in need for k in [g]) for g in np.array(genes)[ok]])
        if sel.sum() < 100:
            return {"name": name, "n": int(sel.sum()), "note": "too few covered genes"}
        Xb = np.array([featfn(g) for g in np.array(genes)[ok][sel]])
        yb = y[sel]; yc = ycls[sel]; gb = g_[sel]
        gk = GroupKFold(n_splits=GATES["cv_folds"])
        pr = np.empty(len(yb)); pc = np.empty(len(yb), dtype=object)
        for tr, te in gk.split(Xb, yb, groups=gb):
            m = make_pipeline(StandardScaler(), Ridge(alpha=1.0)); m.fit(Xb[tr], yb[tr])
            pr[te] = m.predict(Xb[te])
            c = GradientBoostingClassifier(random_state=20261121); c.fit(Xb[tr], yc[tr])
            pc[te] = c.predict(Xb[te])
        return {"name": name, "n_covered": int(sel.sum()),
                "r2": round(float(r2_score(yb, pr)), 4),
                "three_state_balanced_accuracy":
                    round(float(balanced_accuracy_score(yc, np.array(pc, dtype=str))), 4)}
    rep["baselines"] = {
        "loeuf": baseline(lambda g: [loeuf[g]], "LOEUF (gnomAD v2.1.1 oe_lof_upper)", loeuf),
        "phaplo_ptriplo": baseline(lambda g: list(ph[g]), "pHaplo / pTriplo (Collins 2022)", ph)}
    print("baselines:", json.dumps(rep["baselines"]))

    # ---- X'-4 scale invariance ----------------------------------------
    cm = np.array([r["crispr_mean"] for r in rows]); dm = np.array([r["d2_mean"] for r in rows])
    zc = (cm - cm.mean()) / cm.std(ddof=1); zd = (dm - dm.mean()) / dm.std(ddof=1)
    rho = stats.spearmanr(md, zc - zd).statistic
    rep["X_prime_4"] = {
        "criterion": f"Spearman rho >= {GATES['x4_fail_spearman_below']} between the raw "
                     "contrast order and the order after per-dataset standardisation",
        "spearman_rho": round(float(rho), 4),
        "verdict": "FAIL" if rho < GATES["x4_fail_spearman_below"] else "PASS"}
    print(f"X'-4 scale invariance: rho {rho:.3f} -> {rep['X_prime_4']['verdict']}")

    # ---- truth-set agreement ------------------------------------------
    byg = {r["gene"]: r for r in rows}
    rep["truth_set_check"] = {
        "genes": {g: ({"state": byg[g]["state"], "mean_diff": round(byg[g]["mean_diff"], 4),
                       "ci90": [round(byg[g]["ci90_lo"], 4), round(byg[g]["ci90_hi"], 4)]}
                      if g in byg else "not in the gate's gene set") for g in truth_genes},
        "caveat": "8 pan-essential genes, one leukaemia line, Gate D3 FAILED. Directional "
                  "check only; no accuracy may be computed from 8 genes."}

    # ---- overall -------------------------------------------------------
    sub = {k: rep[k]["verdict"] for k in ["X_prime_1", "X_prime_2", "X_prime_3", "X_prime_4"]}
    overall = "PASS" if all(v == "PASS" for v in sub.values()) else "FAIL"
    rep["gate_X_prime"] = {"sub_verdicts": sub, "verdict": overall}
    json.dump(rep, open(os.path.join(out, "GATE_X_PRIME_VERDICT.json"), "w"), indent=2)
    with open(os.path.join(out, "gene_contrast.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print("\nGATE X-PRIME:", overall, sub)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
