#!/usr/bin/env python3
"""
Project 2 - shared loader and calibration for the two-point screen contrast.

ONE copy, imported by every stage that touches the CRISPR/RNAi contrast, so a
gate and its controls cannot drift apart (refusal 30). Extracted from stage 16's
loader without change of behaviour; the extraction is checked by reproducing
stage 16's published numbers.

Nothing here applies an entry rule or computes a verdict. Entry is the caller's
decision, and it is the thing Gate X-E is about.
"""
from __future__ import annotations
import csv, os
import numpy as np

def ng(g):
    return g.strip().strip('"').split(" (")[0]

def read_geneset(p):
    s = set()
    with open(p) as fh:
        next(fh)
        for ln in fh:
            g = ln.split("\t")[0].strip()
            if g:
                s.add(g)
    return s

def load_screens(root):
    """CRISPR 24Q4 gene effect and DEMETER2 2020 RNAi, on their SHARED cell lines.
    Returns a dict; CR and DR are lines x genes in the CRISPR header's gene order."""
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    CEG = sorted(read_geneset(os.path.join(RG, "CEGv2.txt")))
    NEG = sorted(read_geneset(os.path.join(RG, "NEGv1.txt")))
    models = list(csv.DictReader(open(os.path.join(DM, "Model.csv"), encoding="utf-8")))
    c2m = {m["CCLEName"]: m["ModelID"] for m in models if m.get("CCLEName")}
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        d2c = [c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        crm = [l.split(",", 1)[0] for l in fh]
    cpos = {m: i for i, m in enumerate(crm)}
    shared = {c: c2m[c] for c in d2c if c in c2m and c2m[c] in cpos}
    sc = sorted(shared); mo = [shared[c] for c in sc]; nL = len(sc)
    gi = {ng(g): j for j, g in enumerate(hdr) if j > 0}
    want = {m: i for i, m in enumerate(mo)}
    CR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None:
                continue
            v = rest.rstrip("\n").split(",")
            CR[i, 1:1+len(v)] = [np.nan if x in ("", "NA") else float(x) for x in v]
    cp = {c: i + 1 for i, c in enumerate(d2c)}
    keep = np.array([cp[c] for c in sc])
    DR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(",")
            j = gi.get(ng(f[0]))
            if j is None:
                continue
            DR[:, j] = [float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep]
    return {"CR": CR, "DR": DR, "gi": gi, "ccle_names": sc, "model_ids": mo,
            "n_lines": nL, "CEG": CEG, "NEG": NEG}

def calibrate(S, genes, sep_min=0.20):
    """External per-line Hart calibration: affine, median(NEG) -> 0,
    median(CEG) -> -1, identical anchors in both screens, no free parameters,
    lines dropped when anchor separation < sep_min. This requirement is
    Krill-Burger et al. 2023's, NOT ours (pre-registration record 13)."""
    CR, DR, gi = S["CR"], S["DR"], S["gi"]
    jx = np.array([gi[g] for g in genes])
    cidx = np.array([gi[g] for g in S["CEG"] if g in gi])
    nidx = np.array([gi[g] for g in S["NEG"] if g in gi])
    hnC = np.nanmedian(CR[:, nidx], axis=1); hcC = np.nanmedian(CR[:, cidx], axis=1)
    hnD = np.nanmedian(DR[:, nidx], axis=1); hcD = np.nanmedian(DR[:, cidx], axis=1)
    sepC, sepD = hnC - hcC, hnD - hcD
    goodl = (sepC >= sep_min) & (sepD >= sep_min)
    cc = (CR[:, jx] - hnC[:, None]) / sepC[:, None]
    rc = (DR[:, jx] - hnD[:, None]) / sepD[:, None]
    usable = goodl[:, None] & ~np.isnan(cc) & ~np.isnan(rc)
    return {"cc": cc, "rc": rc, "usable": usable, "sepC": sepC, "sepD": sepD,
            "lines_kept": int(goodl.sum()), "gene_cols": jx,
            "ceg_cols": cidx, "neg_cols": nidx}

def contrast_over(mask, cc, rc):
    """Mean of (calibrated CRISPR - calibrated RNAi) over the admitted lines of
    each gene, plus the admitting-line count. The ENTRY MASK is an argument: this
    function takes no view on how entry was decided."""
    d = np.where(mask, cc - rc, np.nan)
    with np.errstate(invalid="ignore"):
        con = np.nanmean(d, axis=0)
    return con, mask.sum(axis=0).astype(float)

def route_shares(mask, depC, depR):
    """Among each gene's ADMITTED lines, the share called a dependency by CRISPR
    only, by RNAi only, and by both."""
    nd = mask.sum(axis=0).astype(float)
    den = np.where(nd > 0, nd, np.nan)
    return ((depC & ~depR & mask).sum(axis=0) / den,
            (depR & ~depC & mask).sum(axis=0) / den,
            (depC & depR & mask).sum(axis=0) / den)

def load_expression(root, model_ids, genes):
    """DepMap 24Q4 OmicsExpressionProteinCodingGenesTPMLogp1, log2(TPM+1), read
    for the given ModelIDs and gene symbols only.

    This is the modality Gate X-E's entry rule uses. It is INDEPENDENT of both
    screens: it is an RNA measurement, not a perturbation readout. Returns
    (matrix aligned to model_ids x genes, dict of coverage counts)."""
    p = os.path.join(root, "results", "02_acquire", "depmap_24Q4",
                     "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    want = {m: i for i, m in enumerate(model_ids)}
    gset = {g: j for j, g in enumerate(genes)}
    X = np.full((len(model_ids), len(genes)), np.nan)
    with open(p, encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        cols = []
        for k, h in enumerate(hdr):
            if k == 0:
                continue
            j = gset.get(ng(h))
            if j is not None:
                cols.append((k, j))
        seen = 0
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid.strip())
            if i is None:
                continue
            f = rest.rstrip("\n").split(",")
            seen += 1
            for k, j in cols:
                v = f[k - 1]
                if v not in ("", "NA"):
                    X[i, j] = float(v)
    cov = {"expression_rows_matched": seen, "model_ids_requested": len(model_ids),
           "gene_columns_matched": len({j for _, j in cols}),
           "genes_requested": len(genes),
           "genes_with_no_expression_column": int(len(genes) - len({j for _, j in cols}))}
    return X, cov

def load_d2_sds(root, ccle_names, gi, n_gene_cols):
    """DEMETER2 posterior standard deviations, the shrinkage quantity Gate
    X-double-prime's X''-2 used. Aligned to the same lines and gene columns."""
    p = os.path.join(root, "results", "02_acquire", "demeter2_rnai",
                     "D2_combined_gene_dep_score_SDs.csv")
    with open(p, encoding="utf-8") as fh:
        cols = [c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
        cp = {c: i + 1 for i, c in enumerate(cols)}
        if not all(c in cp for c in ccle_names):
            return None
        keep = np.array([cp[c] for c in ccle_names])
        SD = np.full((len(ccle_names), n_gene_cols), np.nan)
        for ln in fh:
            f = ln.rstrip("\n").split(",")
            j = gi.get(ng(f[0]))
            if j is None:
                continue
            SD[:, j] = [float(f[q]) if f[q] not in ("", "NA") else np.nan for q in keep]
    return SD

def three_state(con, sd, nn, delta, alpha):
    """The programme's three-state output, by two one-sided equivalence tests
    inside a pre-specified margin with Benjamini-Hochberg control.
    Non-significance is NEVER equivalence - that is what the third state is for.

    Returns an array of 'equivalent', 'differs', 'information-insufficient'."""
    from scipy import stats as _st
    out = np.full(len(con), "information-insufficient", dtype=object)
    se = np.where(nn > 1, sd / np.sqrt(np.maximum(nn, 1)), np.nan)
    df = np.maximum(nn - 1, 1)
    ok = np.isfinite(con) & np.isfinite(se) & (se > 0) & (nn > 2)
    if ok.sum() == 0:
        return out, se, ok
    # equivalence: both one-sided tests must reject
    ta = (con[ok] + delta) / se[ok]
    tb = (delta - con[ok]) / se[ok]
    p_eq = np.maximum(1 - _st.t.cdf(ta, df[ok]), 1 - _st.t.cdf(tb, df[ok]))
    # difference beyond the margin
    td = (np.abs(con[ok]) - delta) / se[ok]
    p_df = 1 - _st.t.cdf(td, df[ok])

    def bh(p):
        m = len(p); o = np.argsort(p); r = np.empty(m)
        r[o] = (p[o] * m / (np.arange(m) + 1))
        return np.minimum.accumulate(r[o[::-1]])[::-1][np.argsort(o)]

    q_eq, q_df = bh(p_eq), bh(p_df)
    lab = np.full(ok.sum(), "information-insufficient", dtype=object)
    lab[q_df < alpha] = "differs"
    lab[q_eq < alpha] = "equivalent"
    out[ok] = lab
    return out, se, ok
