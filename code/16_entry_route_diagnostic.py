#!/usr/bin/env python3
"""
Project 2, stage 16 - DIAGNOSTIC. Why is the contrast ~0 for pan-dependent genes
and +0.62 for the rest? Gate X-P's direction is the reverse of what saturation
predicts, so the mechanism is something else. Hypothesis to test: the ENTRY RULE
admits a gene if EITHER screen calls it a dependency, and the contrast then
measures the difference BETWEEN the screens. A gene admitted on the RNAi side
alone has a large positive contrast by construction.

Changes no verdict. Measures only.
"""
from __future__ import annotations
import csv, json, os, sys
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

def ng(g): return g.strip().strip('"').split(" (")[0]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "16_entry_route"); os.makedirs(out, exist_ok=True)
    def rs(p):
        s = set()
        with open(p) as fh:
            next(fh)
            for ln in fh:
                g = ln.split("\t")[0].strip()
                if g: s.add(g)
        return s
    CEG, NEG = sorted(rs(os.path.join(RG, "CEGv2.txt"))), sorted(rs(os.path.join(RG, "NEGv1.txt")))
    models = list(csv.DictReader(open(os.path.join(DM, "Model.csv"), encoding="utf-8")))
    c2m = {m["CCLEName"]: m["ModelID"] for m in models if m.get("CCLEName")}
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        d2c = [c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(","); crm = [l.split(",", 1)[0] for l in fh]
    cpos = {m: i for i, m in enumerate(crm)}
    shared = {c: c2m[c] for c in d2c if c in c2m and c2m[c] in cpos}
    sc = sorted(shared); mo = [shared[c] for c in sc]; nL = len(sc)
    gi = {ng(g): j for j, g in enumerate(hdr) if j > 0}; want = {m: i for i, m in enumerate(mo)}
    CR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            v = rest.rstrip("\n").split(",")
            CR[i, 1:1+len(v)] = [np.nan if x in ("", "NA") else float(x) for x in v]
    cp = {c: i + 1 for i, c in enumerate(d2c)}; keep = np.array([cp[c] for c in sc])
    DR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(","); g = ng(f[0]); j = gi.get(g)
            if j is None: continue
            DR[:, j] = [float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep]
    ent = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                "gene_confounders.tsv")), delimiter="\t"))
    genes = [r["gene"] for r in ent]; jx = np.array([gi[g] for g in genes])
    cidx = np.array([gi[g] for g in CEG if g in gi]); nidx = np.array([gi[g] for g in NEG if g in gi])
    hnC = np.nanmedian(CR[:, nidx], axis=1); hcC = np.nanmedian(CR[:, cidx], axis=1)
    hnD = np.nanmedian(DR[:, nidx], axis=1); hcD = np.nanmedian(DR[:, cidx], axis=1)
    sepC, sepD = hnC - hcC, hnD - hcD
    goodl = (sepC >= 0.20) & (sepD >= 0.20)
    cc = (CR[:, jx] - hnC[:, None]) / sepC[:, None]
    rc = (DR[:, jx] - hnD[:, None]) / sepD[:, None]
    usable = goodl[:, None] & ~np.isnan(cc) & ~np.isnan(rc)
    depC = usable & (cc <= -0.5); depR = usable & (rc <= -0.5)
    DEP = depC | depR
    d = np.where(DEP, cc - rc, np.nan); con = np.nanmean(d, axis=0)

    nu = usable.sum(axis=0).astype(float)
    shC = depC.sum(axis=0) / np.where(nu > 0, nu, np.nan)
    shR = depR.sum(axis=0) / np.where(nu > 0, nu, np.nan)
    # of the lines that ADMITTED each gene, what share were admitted by RNAi only?
    nd = DEP.sum(axis=0).astype(float)
    only_r = (depR & ~depC).sum(axis=0) / np.where(nd > 0, nd, np.nan)
    only_c = (depC & ~depR).sum(axis=0) / np.where(nd > 0, nd, np.nan)
    both = (depC & depR).sum(axis=0) / np.where(nd > 0, nd, np.nan)

    ok = ~np.isnan(con) & ~np.isnan(only_r)
    rep = {"question": "does the contrast track WHICH screen admitted the gene?",
      "n": int(ok.sum()),
      "spearman_contrast_vs_share_of_admitting_lines_that_were_RNAi_only":
          round(float(stats.spearmanr(con[ok], only_r[ok]).statistic), 4),
      "spearman_contrast_vs_share_CRISPR_only":
          round(float(stats.spearmanr(con[ok], only_c[ok]).statistic), 4),
      "spearman_contrast_vs_share_both":
          round(float(stats.spearmanr(con[ok], both[ok]).statistic), 4),
      "spearman_contrast_vs_crispr_dep_share": round(float(stats.spearmanr(con[ok], shC[ok]).statistic), 4),
      "spearman_contrast_vs_rnai_dep_share": round(float(stats.spearmanr(con[ok], shR[ok]).statistic), 4)}
    # stratify by dominant entry route
    route = np.full(len(genes), "mixed", dtype=object)
    route[only_r >= 0.80] = "RNAi-only"
    route[only_c >= 0.80] = "CRISPR-only"
    route[both >= 0.80] = "both-screens"
    rep["by_entry_route"] = {}
    for r in ["RNAi-only", "CRISPR-only", "both-screens", "mixed"]:
        m = (route == r) & ok
        if m.sum():
            rep["by_entry_route"][r] = {"n": int(m.sum()),
              "median_contrast": round(float(np.median(con[m])), 4),
              "share_of_entry_set": round(float(m.sum() / ok.sum()), 4)}
    rep["reading"] = ("the entry rule admits a gene if EITHER screen calls it a dependency, and "
      "the contrast then measures the difference BETWEEN the screens. A gene admitted on the RNAi "
      "side alone has a large positive contrast by construction; one admitted by both has a "
      "contrast near zero. If the stratification below separates cleanly, the contrast is largely "
      "a record of its own selection rule and not a property of the gene.")
    json.dump(rep, open(os.path.join(out, "ENTRY_ROUTE.json"), "w"), indent=2)
    print(json.dumps(rep, indent=2))
    return 0

if __name__ == "__main__":
    sys.exit(main())
