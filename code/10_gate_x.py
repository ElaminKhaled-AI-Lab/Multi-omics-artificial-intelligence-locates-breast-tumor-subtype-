#!/usr/bin/env python3
"""
Project 2, stage 10 - GATE X: is the screen contrast an artefact?

Criteria fixed by pre-registration record 9, BEFORE any confounder file was joined to the
contrast. Thresholds in GATES below.

Pre-registration record 9 ruling 1 is the design: the contrast is `CRISPR - RNAi`, a
linear function of two effect magnitudes, so any confounder that moves either
magnitude WILL predict it. Predictive R^2 is therefore a diagnostic, not a
verdict. The verdicts turn on ADJUSTMENT STABILITY - how far the gene-level answer
moves when each confounder is removed.

Target: the calibrated contrast on the strict-entry gene set, per-line Hart
anchored, exactly as Gate X-double-prime built it.

Usage:  python3 code/10_gate_x.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings('ignore', category=RuntimeWarning)

GATES = {
    "x2_fail_spearman_below": 0.80, "x2_fail_signflip_above": 0.20,
    "x3_fail_neighbour_rho_at_or_above": 0.30, "x3_caution_band": [0.20, 0.30],
    "x3_n_neighbours": 10,
    "x4_fail_abs_rho_at_or_above": 0.30,
    "x5_fail_spearman_below": 0.80, "x5_fail_class_survival_below": 0.80,
    "x6_fail_spearman_below": 0.70,
    "entry_dep_threshold": -0.5, "entry_min_share_dep_lines": 0.30,
    "delta_equivalence": 0.25, "alpha_one_sided": 0.05,
    "min_calibration_separation": 0.20, "cv_folds": 5,
}
LIMITATIONS = [
    "seed-family abundance: DEMETER2 models seed effects internally and ships seed_dep_scores, "
    "so the dominant seed confound is removed inside the source; a residual after the model's "
    "own correction is not interpretable alone, so seed-family size is a diagnostic here, not a verdict",
    "mismatch tolerance: no per-guide off-target measurement independent of the screen phenotype "
    "exists for Avana; guide multiplicity is the proxy and is labelled as a proxy",
    "assay format (MELK-style): not a covariate but the cross-platform difference itself, already "
    "measured by the external calibration at a 2.68x dynamic-range ratio with 31 % of genes "
    "flipping sign. GATE X CANNOT CLEAR THIS. Only a within-platform graded titration can - G8",
    "p53: a damaging TP53 mutation is a proxy for pathway status, not a functional measurement",
]

def ng(g): return g.strip().strip('"').split(" (")[0]

def resid_flex(y, x):
    """residual of y after a flexible fit on x; NaN-safe, returns NaN where inputs are NaN."""
    out = np.full_like(y, np.nan, dtype=float)
    m = ~np.isnan(y) & ~np.isnan(x)
    if m.sum() < 20: return out
    o = np.argsort(x[m]); xs, ys = x[m][o], y[m][o]
    k = max(5, int(m.sum() / 25))
    sm = np.convolve(ys, np.ones(k) / k, mode="same")
    pred = np.interp(x[m], xs, sm)
    out[m] = y[m] - pred
    return out

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    CF = os.path.join(root, "results", "02_acquire", "confounders")
    BL = os.path.join(root, "results", "02_acquire", "baselines_dosage")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "10_gate_x"); os.makedirs(out, exist_ok=True)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "criteria_fixed_by": "pre-registration record 9, before any confounder file was joined",
           "design": "adjustment stability, not predictive power (session 9 ruling 1)",
           "gates": GATES, "declared_limitations": LIMITATIONS,
           "era_gap": "DEMETER2 RNAi (2020) vs DepMap CRISPR 24Q4 (2024); cross-era."}

    def rs(p):
        s = set()
        with open(p) as fh:
            next(fh)
            for ln in fh:
                g = ln.split("\t")[0].strip()
                if g: s.add(g)
        return s
    CEG, NEG = rs(os.path.join(RG, "CEGv2.txt")), rs(os.path.join(RG, "NEGv1.txt"))

    models = list(csv.DictReader(open(os.path.join(DM, "Model.csv"), encoding="utf-8")))
    c2m = {m["CCLEName"]: m["ModelID"] for m in models if m.get("CCLEName")}
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        d2c = [c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(","); crm = [l.split(",", 1)[0] for l in fh]
    pos = {m: i for i, m in enumerate(crm)}
    shared = {c: c2m[c] for c in d2c if c in c2m and c2m[c] in pos}
    sc = sorted(shared); mo = [shared[c] for c in sc]; nL = len(sc)
    gi = {ng(g): j for j, g in enumerate(hdr) if j > 0}
    want = {m: i for i, m in enumerate(mo)}
    CR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            v = rest.rstrip("\n").split(",")
            CR[i, 1:1+len(v)] = [np.nan if x in ("", "NA") else float(x) for x in v]
    print(f"shared lines {nL}; CRISPR matrix {CR.shape}")

    med = lambda cols: np.nanmedian(CR[:, [gi[g] for g in cols if g in gi]], axis=1)
    cr_neg, cr_ceg = med(NEG), med(CEG)
    cp = {c: i + 1 for i, c in enumerate(d2c)}; keep = np.array([cp[c] for c in sc])
    na, ca = [], []
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(","); g = ng(f[0])
            if g not in NEG and g not in CEG: continue
            v = np.array([float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep])
            (na if g in NEG else ca).append(v)
    d2_neg = np.nanmedian(np.vstack(na), axis=0); d2_ceg = np.nanmedian(np.vstack(ca), axis=0)
    scr, sd2 = cr_neg - cr_ceg, d2_neg - d2_ceg
    good = (scr >= GATES["min_calibration_separation"]) & (sd2 >= GATES["min_calibration_separation"])

    # ---- copy number, aligned to the shared lines --------------------------
    with open(os.path.join(CF, "OmicsAbsoluteCNGene.csv"), encoding="utf-8") as fh:
        cn_hdr = fh.readline().rstrip("\n").split(",")
        cn_gi = {ng(g): j for j, g in enumerate(cn_hdr) if j > 0}
        CN = np.full((nL, len(cn_hdr)), np.nan)
        got = 0
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            v = rest.rstrip("\n").split(",")
            CN[i, 1:1+len(v)] = [np.nan if x in ("", "NA") else float(x) for x in v]
            got += 1
    # The copy-number matrix has its own gene axis (36,700 columns) and must be
    # REINDEXED onto the CRISPR gene order before any per-line fit. Doing the fit on
    # mismatched axes would silently compare different genes.
    CN_al = np.full((nL, len(hdr)), np.nan)
    hit = 0
    for g, j in gi.items():
        jc = cn_gi.get(g)
        if jc is None: continue
        CN_al[:, j] = CN[:, jc]; hit += 1
    del CN; CN = CN_al
    print(f"copy number: {got}/{nL} shared lines present; {hit}/{len(gi)} CRISPR genes "
          f"matched into the copy-number axis")
    rep["copy_number_coverage"] = {"lines_with_cn": got, "lines_total": nL,
        "lines_without_cn": int(nL - got), "genes_in_cn_file": len(cn_gi),
        "crispr_genes_matched": hit, "crispr_genes_total": len(gi),
        "uncomfortable_output": f"{nL - got} of {nL} shared lines have no copy-number profile "
            "in 24Q4, so their contribution to the adjusted contrast is dropped; the "
            "adjusted and unadjusted contrasts are therefore not computed on identical lines "
            "and X-2 is bounded by that"}

    # ---- TP53 damaging status per line -------------------------------------
    tp53 = np.full(nL, np.nan)
    with open(os.path.join(CF, "OmicsSomaticMutationsMatrixDamaging.csv"), encoding="utf-8") as fh:
        h = fh.readline().rstrip("\n").split(",")
        try: tj = h.index("TP53 (7157)")
        except ValueError: raise SystemExit("refusing: TP53 column absent")
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            v = rest.rstrip("\n").split(",")
            x = v[tj - 1] if tj - 1 < len(v) else ""
            tp53[i] = np.nan if x in ("", "NA") else float(x)
    mut = tp53 > 0; wt = tp53 == 0
    print(f"TP53: {int(mut.sum())} damaging, {int(wt.sum())} wild-type, "
          f"{int(np.isnan(tp53).sum())} unknown")
    rep["tp53"] = {"damaging_lines": int(mut.sum()), "wildtype_lines": int(wt.sum()),
                   "unknown": int(np.isnan(tp53).sum())}

    # ---- reagent multiplicity ---------------------------------------------
    gene_guides, guide_genes, guide_align = {}, {}, {}
    with open(os.path.join(CF, "AvanaGuideMap.csv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("UsedByChronos", "").strip() not in ("True", "TRUE", "true"): continue
            g = ng(r["Gene"]); sg = r["sgRNA"]
            gene_guides.setdefault(g, set()).add(sg)
            guide_genes.setdefault(sg, set()).add(g)
            try: guide_align[sg] = float(r.get("nAlignments") or "nan")
            except ValueError: pass

    # ---- paralogues --------------------------------------------------------
    # The FIRST BioMart acquisition (ensembl_paralogs.tsv) silently returned only
    # non-coding RNA families - Metazoa_SRP, U6, Y_RNA - and ZERO paralogues for
    # TP53, CDK4, MTOR, ALDOA. It is retained on disk with that note rather than
    # deleted. The protein-coding query below is the one used.
    par_n, par_id = {}, {}
    with open(os.path.join(CF, "ensembl_paralogs_pc.tsv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 3 or not f[0] or not f[1]: continue
            par_n[f[0]] = par_n.get(f[0], 0) + 1
            try: v = float(f[2])
            except ValueError: continue
            if v > par_id.get(f[0], -1): par_id[f[0]] = v
    fam = {}
    with open(os.path.join(CF, "hgnc_complete_set.txt"), encoding="utf-8") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        sj, gj = h.index("symbol"), h.index("gene_group")
        grp_members = {}
        sym_grp = {}
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) <= max(sj, gj): continue
            sym, gr = f[sj].strip(), f[gj].strip().strip('"')
            if not sym or not gr: continue
            gs = [x.strip() for x in gr.split("|") if x.strip()]
            sym_grp[sym] = gs
            for x in gs: grp_members.setdefault(x, set()).add(sym)
        for sym, gs in sym_grp.items():
            fam[sym] = max(len(grp_members[x]) for x in gs)
    print(f"paralogues: {len(par_n)} genes with at least one protein-coding paralogue; "
          f"HGNC gene-family size for {len(fam)} symbols")

    # ---- coordinates and gene density --------------------------------------
    chrom, start, loeuf = {}, {}, {}
    with gzip.open(os.path.join(BL, "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"), "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        a, b, c, d = h.index("gene"), h.index("chromosome"), h.index("start_position"), h.index("oe_lof_upper")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            chrom[f[a]] = f[b]
            try: start[f[a]] = int(f[c])
            except ValueError: pass
            try: loeuf[f[a]] = float(f[d])
            except ValueError: pass
    dens = {}
    gfz = os.path.join(CF, "gene_features_extracted", "Collins_rCNV_2022.gene_features_matrix",
                       "Collins_rCNV_2022.raw_gene_features.bed.gz")
    with gzip.open(gfz, "rt") as fh:
        h = fh.readline().lstrip("#").rstrip("\n").split("\t")
        gj, dj = h.index("gene"), h.index("genes_within_1mb")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            try: dens[f[gj]] = float(f[dj])
            except (ValueError, IndexError): pass

    # ---- expression --------------------------------------------------------
    expr = {}
    with open(os.path.join(DM, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), encoding="utf-8") as fh:
        eh = fh.readline().rstrip("\n").split(",")
        acc = np.zeros(len(eh)); cnt = np.zeros(len(eh)); nrow = 0
        for ln in fh:
            mid, _, rest = ln.partition(",")
            if mid not in want: continue
            v = rest.rstrip("\n").split(",")
            arr = np.array([np.nan if x in ("", "NA") else float(x) for x in v])
            ok = ~np.isnan(arr)
            acc[1:1+len(arr)][ok] += arr[ok]; cnt[1:1+len(arr)][ok] += 1; nrow += 1
        for j, g in enumerate(eh):
            if j == 0 or cnt[j] == 0: continue
            expr[ng(g)] = acc[j] / cnt[j]
    print(f"expression: averaged over {nrow} shared lines, {len(expr)} genes")

    # ---- per-line copy-number adjustment, done AFTER calibration -----------
    # Calibrate first so the units are the common Hart scale, then remove the
    # per-line copy-number trend across genes and restore the per-line location so
    # the adjusted values stay in calibrated units rather than becoming residuals.
    CRcal = (CR - cr_neg[:, None]) / scr[:, None]
    CRcal_adj = np.full_like(CRcal, np.nan)
    for i in range(nL):
        row = CRcal[i, :]
        r = resid_flex(row, CN[i, :])
        CRcal_adj[i, :] = r + np.nanmean(row)
    print("copy-number adjustment applied per line, after calibration")

    # ---- build the gene table ---------------------------------------------
    thr = GATES["entry_dep_threshold"]; need = GATES["entry_min_share_dep_lines"]
    rows = []
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(","); g = ng(f[0])
            j = gi.get(g)
            if j is None: continue
            rv = np.array([float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep])
            cv = CR[:, j]
            rc = (rv - d2_neg) / sd2; cc = (cv - cr_neg) / scr
            u = good & ~np.isnan(rc) & ~np.isnan(cc)
            if u.sum() < 10: continue
            dep = u & ((rc <= thr) | (cc <= thr))
            if dep.sum() / max(1, u.sum()) < need: continue
            n = int(dep.sum())
            if n < 3: continue
            d = cc[dep] - rc[dep]
            # copy-number-adjusted contrast: both screens residualised per line on CN
            jc = cn_gi.get(g)
            da = CRcal_adj[dep, j] - rc[dep]
            d_adj = da[~np.isnan(da)]
            hp = gene_guides.get(g, set())
            rows.append({"gene": g, "n_lines_used": n,
                "contrast_cal": float(d.mean()),
                "se_contrast": float(d.std(ddof=1) / np.sqrt(n)),
                "contrast_cn_adj": float(d_adj.mean()) if d_adj.size >= 3 else np.nan,
                "cr_cal_mean": float(cc[dep].mean()), "d2_cal_mean": float(rc[dep].mean()),
                "cn_mean": float(np.nanmean(CN[dep, j])) if (jc is not None and np.any(~np.isnan(CN[dep, j]))) else np.nan,
                "n_guides": len(hp),
                "guide_multitarget_mean": float(np.mean([len(guide_genes[s]) for s in hp])) if hp else np.nan,
                "guide_alignments_mean": float(np.nanmean([guide_align.get(s, np.nan) for s in hp])) if hp else np.nan,
                "n_paralogs": par_n.get(g, 0), "closest_paralog_id": par_id.get(g, np.nan),
                "hgnc_family_size": fam.get(g, np.nan),
                "expression_mean": expr.get(g, np.nan),
                "genes_within_1mb": dens.get(g, np.nan), "loeuf": loeuf.get(g, np.nan),
                "chrom": chrom.get(g, "UNKNOWN"), "start": start.get(g, np.nan),
                "contrast_tp53_mut": float((cc[dep & mut] - rc[dep & mut]).mean()) if (dep & mut).sum() >= 5 else np.nan,
                "contrast_tp53_wt": float((cc[dep & wt] - rc[dep & wt]).mean()) if (dep & wt).sum() >= 5 else np.nan})
    print(f"genes entering Gate X: {len(rows)}")
    if len(rows) < 100:
        raise SystemExit("refusing: too few genes entered")

    A = lambda k: np.array([r[k] for r in rows], dtype=float)
    con = A("contrast_cal"); con_adj = A("contrast_cn_adj")
    rep["genes"] = {"n": len(rows), "with_cn_adjusted_contrast": int((~np.isnan(con_adj)).sum())}

    # ---- X-1 diagnostic ----------------------------------------------------
    from sklearn.ensemble import GradientBoostingRegressor
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import r2_score
    FEATS = ["cn_mean", "n_guides", "guide_multitarget_mean", "guide_alignments_mean",
             "n_paralogs", "closest_paralog_id", "hgnc_family_size", "expression_mean",
             "genes_within_1mb", "loeuf"]
    grp = np.array([r["chrom"] for r in rows]); ok = grp != "UNKNOWN"
    X = np.nan_to_num(np.column_stack([A(f) for f in FEATS])[ok], nan=0.0)
    y = con[ok]; g_ = grp[ok]
    gkf = GroupKFold(n_splits=GATES["cv_folds"])
    p = np.empty(len(y))
    for tr, te in gkf.split(X, y, groups=g_):
        m = GradientBoostingRegressor(random_state=20261121); m.fit(X[tr], y[tr]); p[te] = m.predict(X[te])
    r2 = r2_score(y, p)
    per_feat = {}
    for k, f in enumerate(FEATS):
        pp = np.empty(len(y))
        for tr, te in gkf.split(X[:, [k]], y, groups=g_):
            m = GradientBoostingRegressor(random_state=20261121); m.fit(X[tr][:, [k]], y[tr])
            pp[te] = m.predict(X[te][:, [k]])
        per_feat[f] = round(float(r2_score(y, pp)), 4)
    rep["X_1"] = {"criterion": "diagnostic only, by session 9 ruling 1", "features": FEATS,
                  "block_oos_r2": round(float(r2), 4), "per_feature_oos_r2": per_feat,
                  "verdict": "DIAGNOSTIC"}
    print(f"X-1 diagnostic: block R2 {r2:.4f}; top features "
          f"{sorted(per_feat.items(), key=lambda t: -t[1])[:3]}")

    # ---- X-2 copy-number adjustment stability ------------------------------
    m2 = ~np.isnan(con_adj)
    rho2 = stats.spearmanr(con[m2], con_adj[m2]).statistic
    flip = float((np.sign(con[m2]) != np.sign(con_adj[m2])).mean())
    f2 = (rho2 < GATES["x2_fail_spearman_below"]) or (flip > GATES["x2_fail_signflip_above"])
    rep["X_2"] = {"criterion": f"Spearman >= {GATES['x2_fail_spearman_below']} and sign-flip "
            f"share <= {GATES['x2_fail_signflip_above']} after per-line copy-number adjustment",
        "n": int(m2.sum()), "spearman": round(float(rho2), 4), "sign_flip_share": round(flip, 4),
        "median_contrast_raw": round(float(np.median(con[m2])), 4),
        "median_contrast_cn_adjusted": round(float(np.median(con_adj[m2])), 4),
        "asymmetry_declared": "the CRISPR side is residualised on copy number per line; the "
            "RNAi side is not, because DEMETER2 scores are posterior means from a model with "
            "its own per-line terms and residualising them again would double-correct. The "
            "asymmetry is stated rather than hidden and bounds this criterion.",
        "verdict": "FAIL" if f2 else "PASS"}
    print(f"X-2: rho {rho2:.4f}, sign flips {flip:.1%} -> {rep['X_2']['verdict']}")

    # ---- X-3 proximity bias -------------------------------------------------
    nb_self, nb_mean = [], []
    byc = {}
    for i, r in enumerate(rows):
        if r["chrom"] == "UNKNOWN" or np.isnan(r["start"]): continue
        byc.setdefault(r["chrom"], []).append((r["start"], i))
    K = GATES["x3_n_neighbours"]
    for c, lst in byc.items():
        lst.sort()
        idx = [i for _, i in lst]
        for k, i in enumerate(idx):
            lo, hi = max(0, k - K // 2), min(len(idx), k + K // 2 + 1)
            nb = [idx[t] for t in range(lo, hi) if t != k]
            if len(nb) < 4: continue
            nb_self.append(con[i]); nb_mean.append(float(np.nanmean(con[nb])))
    rho3 = stats.spearmanr(nb_self, nb_mean).statistic
    band = GATES["x3_caution_band"]
    rep["X_3"] = {"criterion": f"Spearman with the mean contrast of the {K} nearest genomic "
            f"neighbours, self excluded, must be < {GATES['x3_fail_neighbour_rho_at_or_above']}",
        "n_genes": len(nb_self), "spearman": round(float(rho3), 4),
        "verdict": "FAIL" if rho3 >= GATES["x3_fail_neighbour_rho_at_or_above"] else "PASS",
        "caution": bool(band[0] <= rho3 < band[1]),
        "note": "a value in the 0.20-0.30 band is reported as a caution rather than a silent "
                "pass; neighbouring genes do share real biology (M5, session 9)"}
    print(f"X-3: neighbour rho {rho3:.4f} -> {rep['X_3']['verdict']}"
          f"{' (CAUTION BAND)' if rep['X_3']['caution'] else ''}")

    # ---- X-4 reagent multiplicity -------------------------------------------
    r4 = {}
    for f in ("n_guides", "guide_multitarget_mean", "guide_alignments_mean"):
        v = A(f); m = ~np.isnan(v) & ~np.isnan(con)
        r4[f] = round(float(stats.spearmanr(v[m], con[m]).statistic), 4)
    worst = max(abs(x) for x in r4.values())
    rep["X_4"] = {"criterion": f"|Spearman| < {GATES['x4_fail_abs_rho_at_or_above']} for guides "
            "per gene and mean genes per guide", "spearman": r4,
        "max_abs": round(float(worst), 4),
        "verdict": "FAIL" if worst >= GATES["x4_fail_abs_rho_at_or_above"] else "PASS"}
    print(f"X-4: {r4} -> {rep['X_4']['verdict']}")

    # ---- X-5 paralogue covariate --------------------------------------------
    pn, pi = A("n_paralogs"), A("closest_paralog_id")
    pi = np.nan_to_num(pi, nan=0.0)
    fs = np.nan_to_num(A("hgnc_family_size"), nan=1.0)
    # sequential adjustment on three operationalisations of paralogue buffering:
    # Ensembl paralogue count, closest-paralogue identity, HGNC gene-family size
    comb = resid_flex(con, pn)
    comb = np.where(np.isnan(comb), con, comb)
    comb = resid_flex(comb, pi); comb = np.where(np.isnan(comb), con, comb)
    comb = resid_flex(comb, fs); comb = np.where(np.isnan(comb), con, comb)
    m5 = ~np.isnan(comb)
    rho5 = stats.spearmanr(con[m5], comb[m5]).statistic
    dfree = A("n_lines_used") - 1; crit = stats.t.ppf(1 - GATES["alpha_one_sided"], dfree)
    se = A("se_contrast"); delta = GATES["delta_equivalence"]
    eq = (con - crit * se > -delta) & (con + crit * se < delta)
    eq_adj = (comb - crit * se > -delta) & (comb + crit * se < delta)
    surv = float((eq & eq_adj).sum() / eq.sum()) if eq.sum() else 0.0
    f5 = (rho5 < GATES["x5_fail_spearman_below"]) or (surv < GATES["x5_fail_class_survival_below"])
    rep["X_5"] = {"criterion": f"Spearman >= {GATES['x5_fail_spearman_below']} after adjusting "
            "for paralogue count and closest-paralogue identity, and equivalence-class survival "
            f">= {GATES['x5_fail_class_survival_below']}",
        "spearman": round(float(rho5), 4), "equivalent_class_n": int(eq.sum()),
        "equivalent_class_surviving": int((eq & eq_adj).sum()), "class_survival": round(surv, 4),
        "genes_with_a_paralogue": int((pn > 0).sum()), "genes_without": int((pn == 0).sum()),
        "role": "COVARIATE ONLY here (pre-registration record 7 ruling 3). A mechanistic reading is "
                "permitted afterwards only for genes whose contrast survived this adjustment, "
                "and must be written as consistent with rather than demonstrating the mechanism.",
        "verdict": "FAIL" if f5 else "PASS"}
    print(f"X-5: rho {rho5:.4f}, class survival {surv:.1%} -> {rep['X_5']['verdict']}")

    # ---- X-6 p53 subset agreement -------------------------------------------
    cm, cw = A("contrast_tp53_mut"), A("contrast_tp53_wt")
    m6 = ~np.isnan(cm) & ~np.isnan(cw)
    rho6 = stats.spearmanr(cm[m6], cw[m6]).statistic if m6.sum() > 10 else np.nan
    rep["X_6"] = {"criterion": f"Spearman >= {GATES['x6_fail_spearman_below']} between the "
            "gene-level contrast computed in TP53-damaging lines and in TP53-wild-type lines",
        "n_genes": int(m6.sum()), "spearman": round(float(rho6), 4),
        "mean_contrast_tp53_mutant": round(float(np.nanmean(cm[m6])), 4),
        "mean_contrast_tp53_wildtype": round(float(np.nanmean(cw[m6])), 4),
        "verdict": "FAIL" if (np.isnan(rho6) or rho6 < GATES["x6_fail_spearman_below"]) else "PASS"}
    print(f"X-6: rho {rho6:.4f} -> {rep['X_6']['verdict']}")

    sub = {k: rep[k]["verdict"] for k in ["X_2", "X_3", "X_4", "X_5", "X_6"]}
    overall = "PASS" if all(v == "PASS" for v in sub.values()) else "FAIL"
    rep["gate_X"] = {"sub_verdicts": sub, "x1": "DIAGNOSTIC", "verdict": overall,
        "permitted_sentence_on_pass": (
            "a screen-contrast estimate of the suppression requirement, adjusted for copy "
            "number, genomic position, reagent multiplicity, paralogue dosage, expression and "
            "p53 status, in pan-cancer cell lines, whose agreement with a measured suppression "
            "requirement is untested at adequate power"),
        "not_permitted": ["S* for gene X", "dosage-sensitive", "any weakening of G8's priority"],
        "assay_format_caveat": "Gate X cannot clear the assay-format concern; only G8 can."}
    json.dump(rep, open(os.path.join(out, "GATE_X_VERDICT.json"), "w"), indent=2)
    with open(os.path.join(out, "gene_confounders.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print("\nGATE X:", overall, sub)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
