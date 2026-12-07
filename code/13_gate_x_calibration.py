#!/usr/bin/env python3
"""
Project 2, stage 13 - GATE X-C: is the classification stable under legitimate
variation in the CALIBRATION itself?

Pre-registration record 11. Gate X-R's calibration-stability criterion was ill-posed: it
compared class membership under the calibrated contrast, which has a unit, against
class membership under the RAW contrast, which has none - the same nominal margin
of 0.25 is 0.181 anchor-units on the raw CRISPR scale and 0.486 on the raw
DEMETER2 scale. **Gate X-R's FAIL stands and is not reopened**; its interpretation
is withdrawn. The sign result survives untouched, because a sign needs no unit.

This gate asks the well-posed version. Every quantity in it is on the same
anchored scale. The ENTRY SET IS HELD FIXED at Gate X's 2,460 genes with their
dependency-line masks, so only the calibration varies.

Criteria fixed by session 11 ruling 2 before this file read a matrix.

Usage:  python3 code/13_gate_x_calibration.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

GATES = {
    "xc1_n_resamples": 200, "xc1_stable_if_agreement_at_least": 0.95,
    "xc1_fail_stable_share_below": 0.80,
    "xc2_fail_agreement_below": 0.80,
    "xc3_fail_signflip_above": 0.20,
    "xc4_core_essential_must_be_below": -0.5,
    "xc4_non_essential_must_be_within": 0.2,
    "not_expressed_log2tpm1_max": 0.1,
    "not_expressed_min_genes_per_line": 500,
    "delta_equivalence": 0.25, "alpha_one_sided": 0.05,
    "entry_dep_threshold": -0.5, "entry_min_share_dep_lines": 0.30,
    "seed": 20261122,
}

def ng(g): return g.strip().strip('"').split(" (")[0]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "13_gate_x_calibration"); os.makedirs(out, exist_ok=True)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "criteria_fixed_by": "pre-registration record 11 ruling 2, before any matrix was read",
      "gates": GATES,
      "gate_X_R_status": "FAIL stands (results/11_gate_x_restricted/GATE_X_R.md). Its "
        "calibration-stability criterion is ill-posed and its interpretation withdrawn; the "
        "raw contrast has no unit. The 31 % SIGN result is unaffected - a sign needs no unit.",
      "gate_X_status": "FAIL on paralogue buffering (results/10_gate_x/GATE_X.md), untouched "
        "by anything here. S* remains forbidden whatever this gate returns.",
      "entry_set": "held fixed at Gate X's 2,460 genes with their dependency-line masks, so "
                   "only the calibration varies"}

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

    # DEMETER2, aligned onto the CRISPR gene axis so both screens share one index
    cp = {c: i + 1 for i, c in enumerate(d2c)}; keep = np.array([cp[c] for c in sc])
    DR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(","); g = ng(f[0]); j = gi.get(g)
            if j is None: continue
            DR[:, j] = [float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep]
    print(f"shared lines {nL}; both screens aligned on one {len(hdr)}-column gene axis")

    # expression, per line per gene, for the not-expressed anchor
    EX = np.full((nL, len(hdr)), np.nan); nrow = 0
    with open(os.path.join(DM, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), encoding="utf-8") as fh:
        eh = fh.readline().rstrip("\n").split(",")
        emap = {}
        for j, g in enumerate(eh):
            if j == 0: continue
            k = gi.get(ng(g))
            if k is not None: emap[j] = k
        for ln in fh:
            mid, _, rest = ln.partition(",")
            i = want.get(mid)
            if i is None: continue
            v = rest.rstrip("\n").split(",")
            for j, k in emap.items():
                x = v[j - 1] if j - 1 < len(v) else ""
                if x not in ("", "NA"): EX[i, k] = float(x)
            nrow += 1
    print(f"expression loaded for {nrow} shared lines")

    # ---- the fixed entry set, from Gate X ------------------------------
    ent = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                "gene_confounders.tsv")), delimiter="\t"))
    genes = [r["gene"] for r in ent]
    jx = np.array([gi[g] for g in genes])
    se_fixed = np.array([float(r["se_contrast"]) for r in ent])
    nl_fixed = np.array([float(r["n_lines_used"]) for r in ent])
    npar = np.array([float(r["n_paralogs"]) for r in ent])

    # dependency-line masks, reconstructed under the Hart anchoring exactly as Gate X did
    cidx = [gi[g] for g in CEG if g in gi]; nidx = [gi[g] for g in NEG if g in gi]
    hart_negC = np.nanmedian(CR[:, nidx], axis=1); hart_cegC = np.nanmedian(CR[:, cidx], axis=1)
    hart_negD = np.nanmedian(DR[:, nidx], axis=1); hart_cegD = np.nanmedian(DR[:, cidx], axis=1)
    sepC, sepD = hart_negC - hart_cegC, hart_negD - hart_cegD
    goodl = (sepC >= 0.20) & (sepD >= 0.20)
    thr, need = GATES["entry_dep_threshold"], GATES["entry_min_share_dep_lines"]
    ccH = (CR[:, jx] - hart_negC[:, None]) / sepC[:, None]
    rcH = (DR[:, jx] - hart_negD[:, None]) / sepD[:, None]
    usable = goodl[:, None] & ~np.isnan(ccH) & ~np.isnan(rcH)
    DEP = usable & ((ccH <= thr) | (rcH <= thr))
    print(f"entry set {len(genes)} genes; dependency lines per gene: median "
          f"{int(np.median(DEP.sum(axis=0)))}")

    crit = stats.t.ppf(1 - GATES["alpha_one_sided"], nl_fixed - 1)
    delta = GATES["delta_equivalence"]

    def contrast_and_class(negC, sepC_, negD, sepD_):
        cc = (CR[:, jx] - negC[:, None]) / sepC_[:, None]
        rc = (DR[:, jx] - negD[:, None]) / sepD_[:, None]
        d = np.where(DEP, cc - rc, np.nan)
        con = np.nanmean(d, axis=0)
        eq = (con - crit * se_fixed > -delta) & (con + crit * se_fixed < delta)
        return con, eq

    def anchor_check(negC, sepC_, negD, sepD_, label):
        o = {}
        for nm, M, neg, sep in (("crispr", CR, negC, sepC_), ("demeter2", DR, negD, sepD_)):
            cal = (M - neg[:, None]) / sep[:, None]
            o[nm] = {"core_essential_median": round(float(np.nanmedian(cal[:, cidx])), 4),
                     "non_essential_median": round(float(np.nanmedian(cal[:, nidx])), 4)}
        ok = all(o[n]["core_essential_median"] < GATES["xc4_core_essential_must_be_below"]
                 and abs(o[n]["non_essential_median"]) <= GATES["xc4_non_essential_must_be_within"]
                 for n in o)
        return {"scheme": label, "medians": o, "verdict": "PASS" if ok else "FAIL"}

    conH, eqH = contrast_and_class(hart_negC, sepC, hart_negD, sepD)
    checkH = anchor_check(hart_negC, sepC, hart_negD, sepD, "Hart CEGv2 / NEGv1")

    # ---- the not-expressed anchor -------------------------------------
    ne_mask = EX <= GATES["not_expressed_log2tpm1_max"]
    per_line = ne_mask.sum(axis=1)
    enough = per_line >= GATES["not_expressed_min_genes_per_line"]
    ne_negC = np.full(nL, np.nan); ne_negD = np.full(nL, np.nan)
    for i in range(nL):
        if not enough[i]: continue
        m = ne_mask[i, :]
        ne_negC[i] = np.nanmedian(CR[i, m]); ne_negD[i] = np.nanmedian(DR[i, m])
    ne_sepC = ne_negC - hart_cegC; ne_sepD = ne_negD - hart_cegD
    okl = enough & (ne_sepC >= 0.20) & (ne_sepD >= 0.20)
    rep["not_expressed_anchor"] = {
      "rule": f"genes with log2(TPM+1) <= {GATES['not_expressed_log2tpm1_max']} in that line; "
              "a gene that is not transcribed cannot be a dependency in that line",
      "median_genes_per_line": int(np.median(per_line)),
      "lines_with_enough": int(enough.sum()), "lines_usable_after_separation": int(okl.sum()),
      "why_independent": "derived from expression, not from anyone's curated essential-gene "
                         "list, so agreement with the Hart anchor is not agreement between two "
                         "versions of the same opinion"}
    print(f"not-expressed anchor: median {int(np.median(per_line))} genes per line, "
          f"{int(okl.sum())}/{nL} lines usable")

    # recompute with the not-expressed zero anchor, on the lines where it is defined
    negC2 = np.where(okl, ne_negC, np.nan); negD2 = np.where(okl, ne_negD, np.nan)
    sepC2 = np.where(okl, ne_sepC, np.nan); sepD2 = np.where(okl, ne_sepD, np.nan)
    conE, eqE = contrast_and_class(negC2, sepC2, negD2, sepD2)
    checkE = anchor_check(negC2, sepC2, negD2, sepD2, "not-expressed zero / Hart CEGv2 minus-one")

    rep["XC_4"] = {"criterion": f"under each scheme the Hart core-essential median must sit "
            f"below {GATES['xc4_core_essential_must_be_below']} and the non-essential median "
            f"within +/-{GATES['xc4_non_essential_must_be_within']} of zero",
        "hart_scheme": checkH, "not_expressed_scheme": checkE,
        "verdict": "PASS" if (checkH["verdict"] == "PASS" and checkE["verdict"] == "PASS") else "FAIL"}
    print(f"XC-4 anchors behave like anchors: Hart {checkH['verdict']}, "
          f"not-expressed {checkE['verdict']} -> {rep['XC_4']['verdict']}")

    # ---- XC-1 anchor resampling ---------------------------------------
    rng = np.random.default_rng(GATES["seed"])
    B = GATES["xc1_n_resamples"]
    agree = np.zeros(len(genes))
    for b in range(B):
        ci = rng.choice(cidx, size=len(cidx), replace=True)
        ni = rng.choice(nidx, size=len(nidx), replace=True)
        nC = np.nanmedian(CR[:, ni], axis=1); eC = np.nanmedian(CR[:, ci], axis=1)
        nD = np.nanmedian(DR[:, ni], axis=1); eD = np.nanmedian(DR[:, ci], axis=1)
        sC, sD = nC - eC, nD - eD
        sC = np.where(sC >= 0.20, sC, np.nan); sD = np.where(sD >= 0.20, sD, np.nan)
        _, eqb = contrast_and_class(nC, sC, nD, sD)
        agree += (eqb == eqH)
    agree /= B
    stable = agree >= GATES["xc1_stable_if_agreement_at_least"]
    share = float(stable.mean())
    rep["XC_1"] = {"criterion": f"share of genes whose class membership is unchanged in >= "
            f"{GATES['xc1_stable_if_agreement_at_least']:.0%} of {B} anchor-set resamples must "
            f"be >= {GATES['xc1_fail_stable_share_below']}",
        "n_resamples": B, "stable_share": round(share, 4),
        "median_agreement": round(float(np.median(agree)), 4),
        "equivalent_genes_stable": int((stable & eqH).sum()),
        "equivalent_genes_total": int(eqH.sum()),
        "verdict": "FAIL" if share < GATES["xc1_fail_stable_share_below"] else "PASS"}
    print(f"XC-1 resampling: stable share {share:.4f}, median agreement "
          f"{np.median(agree):.4f} -> {rep['XC_1']['verdict']}")

    # ---- XC-2 anchor choice, XC-3 sign across anchorings ---------------
    m2 = ~np.isnan(conH) & ~np.isnan(conE)
    ag2 = float((eqH[m2] == eqE[m2]).mean())
    flip = float((np.sign(conH[m2]) != np.sign(conE[m2])).mean())
    rep["XC_2"] = {"criterion": f"class-membership agreement between the Hart-anchored and the "
            f"not-expressed-anchored calibration >= {GATES['xc2_fail_agreement_below']}",
        "n": int(m2.sum()), "agreement": round(ag2, 4),
        "spearman_of_contrasts": round(float(stats.spearmanr(conH[m2], conE[m2]).statistic), 4),
        "equivalent_hart": int(eqH[m2].sum()), "equivalent_not_expressed": int(eqE[m2].sum()),
        "verdict": "FAIL" if ag2 < GATES["xc2_fail_agreement_below"] else "PASS"}
    rep["XC_3"] = {"criterion": f"sign-flip share between the two ANCHORINGS <= "
            f"{GATES['xc3_fail_signflip_above']}",
        "sign_flip_share": round(flip, 4),
        "for_reference_anchored_vs_unanchored": 0.3106,
        "reading": "this is the comparison the 31 % figure could not make: that one compared "
                   "anchored against UNANCHORED, which is a comparison against a unitless "
                   "quantity. This compares one anchoring against another.",
        "verdict": "FAIL" if flip > GATES["xc3_fail_signflip_above"] else "PASS"}
    print(f"XC-2 anchor choice: agreement {ag2:.4f} -> {rep['XC_2']['verdict']}")
    print(f"XC-3 sign across anchorings: flips {flip:.4f} -> {rep['XC_3']['verdict']}")

    # paralogue-free subset, reported because Gate X-R's scope was defined on it
    pf = (npar == 0) & m2
    if pf.sum() > 50:
        rep["paralogue_free_subset"] = {"n": int(pf.sum()),
            "XC_1_stable_share": round(float(stable[pf].mean()), 4),
            "XC_2_agreement": round(float((eqH[pf] == eqE[pf]).mean()), 4),
            "XC_3_sign_flip_share": round(float((np.sign(conH[pf]) != np.sign(conE[pf])).mean()), 4)}
        print("paralogue-free subset:", json.dumps(rep["paralogue_free_subset"]))

    sub = {k: rep[k]["verdict"] for k in ["XC_1", "XC_2", "XC_3", "XC_4"]}
    overall = "PASS" if all(v == "PASS" for v in sub.values()) else "FAIL"
    rep["gate_X_C"] = {"sub_verdicts": sub, "verdict": overall,
      "permitted_claim_on_pass": "the classification is stable to legitimate variation in the "
        "calibration - stated alongside Gate X's FAIL on paralogue buffering, which this does "
        "not touch",
      "not_permitted": ["S* in any form (session 11 ruling 3)",
                        "any claim that Gate X or Gate X-R passed",
                        "any validity claim: the measured-truth comparison is null at every n"]}
    json.dump(rep, open(os.path.join(out, "GATE_XC_VERDICT.json"), "w"), indent=2)
    with open(os.path.join(out, "class_stability.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "contrast_hart", "contrast_not_expressed", "equivalent_hart",
                    "equivalent_not_expressed", "resample_agreement", "stable", "n_paralogs"])
        for k, g in enumerate(genes):
            w.writerow([g, round(float(conH[k]), 4),
                        "" if np.isnan(conE[k]) else round(float(conE[k]), 4),
                        bool(eqH[k]), bool(eqE[k]), round(float(agree[k]), 4),
                        bool(stable[k]), int(npar[k])])
    print("\nGATE X-C:", overall, sub)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
