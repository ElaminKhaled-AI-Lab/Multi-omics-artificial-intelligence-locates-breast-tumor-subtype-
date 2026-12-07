#!/usr/bin/env python3
"""
Project 2, stage 14 - DIAGNOSTIC (not a gate): is Gate X-C's XC-4 falsifiable,
and do XC-1/XC-2/XC-3 inherit the same defect?

Raised by the operator: "no way XC-4 should successfully pass".

This file only MEASURES. It cannot change Gate X-C's verdict. Under the standing
rule from pre-registration record 7, a defect discovered by inspecting a gate's own
output goes to the pre-registration record, which fixes a SUCCESSOR gate's criteria before any
successor runs. Nothing here is a repair.

Usage:  python3 code/14_calibration_identity_audit.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

SEED = 20261122
N_RANDOM_ANCHOR_DRAWS = 200
SEP_MIN = 0.20
DELTA = 0.25
ALPHA = 0.05
DEP_THR = -0.5

def ng(g): return g.strip().strip('"').split(" (")[0]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "14_calibration_audit"); os.makedirs(out, exist_ok=True)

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
    cp = {c: i + 1 for i, c in enumerate(d2c)}; keep = np.array([cp[c] for c in sc])
    DR = np.full((nL, len(hdr)), np.nan)
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split(","); g = ng(f[0]); j = gi.get(g)
            if j is None: continue
            DR[:, j] = [float(f[p]) if f[p] not in ("", "NA") else np.nan for p in keep]
    EX = np.full((nL, len(hdr)), np.nan)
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
    print(f"loaded: {nL} shared lines, {len(hdr)}-column gene axis")

    ent = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                "gene_confounders.tsv")), delimiter="\t"))
    genes = [r["gene"] for r in ent]
    jx = np.array([gi[g] for g in genes])
    se_fixed = np.array([float(r["se_contrast"]) for r in ent])
    nl_fixed = np.array([float(r["n_lines_used"]) for r in ent])
    npar = np.array([float(r["n_paralogs"]) for r in ent])
    crit = stats.t.ppf(1 - ALPHA, nl_fixed - 1)

    cidx = np.array([gi[g] for g in CEG if g in gi])
    nidx = np.array([gi[g] for g in NEG if g in gi])
    hart_negC = np.nanmedian(CR[:, nidx], axis=1); hart_cegC = np.nanmedian(CR[:, cidx], axis=1)
    hart_negD = np.nanmedian(DR[:, nidx], axis=1); hart_cegD = np.nanmedian(DR[:, cidx], axis=1)
    sepC, sepD = hart_negC - hart_cegC, hart_negD - hart_cegD
    goodl = (sepC >= SEP_MIN) & (sepD >= SEP_MIN)
    ccH = (CR[:, jx] - hart_negC[:, None]) / sepC[:, None]
    rcH = (DR[:, jx] - hart_negD[:, None]) / sepD[:, None]
    usable = goodl[:, None] & ~np.isnan(ccH) & ~np.isnan(rcH)
    DEP = usable & ((ccH <= DEP_THR) | (rcH <= DEP_THR))

    def cls(negC, sC, negD, sD):
        cc = (CR[:, jx] - negC[:, None]) / sC[:, None]
        rc = (DR[:, jx] - negD[:, None]) / sD[:, None]
        d = np.where(DEP, cc - rc, np.nan)
        con = np.nanmean(d, axis=0)
        eq = (con - crit * se_fixed > -DELTA) & (con + crit * se_fixed < DELTA)
        return con, eq

    conH, eqH = cls(hart_negC, sepC, hart_negD, sepD)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "status": "DIAGNOSTIC ONLY - changes no verdict",
           "question": "is XC-4 falsifiable, and do XC-1/2/3 inherit the defect?"}

    # ---- 1. the identity proof -----------------------------------------
    def medians_under(negC, sC, negD, sD, ci, ni):
        o = {}
        for nm, M, neg, sep in (("crispr", CR, negC, sC), ("demeter2", DR, negD, sD)):
            cal = (M - neg[:, None]) / sep[:, None]
            o[nm] = {"ceg_median": float(np.nanmedian(cal[:, ci])),
                     "neg_median": float(np.nanmedian(cal[:, ni]))}
        return o
    mh = medians_under(hart_negC, sepC, hart_negD, sepD, cidx, nidx)
    rep["identity_proof"] = {
      "algebra": ("the Hart map is x -> (x - med_NEG)/(med_NEG - med_CEG) per line. Evaluated at "
                  "the NEG median it returns 0 for every line; evaluated at the CEG median it "
                  "returns (med_CEG - med_NEG)/(med_NEG - med_CEG) = -1 for every line. Both are "
                  "identities in the map's own definition and hold for ANY two gene sets "
                  "whatsoever, including random ones."),
      "numerically": mh,
      "max_abs_deviation_from_identity": float(max(
          abs(mh["crispr"]["ceg_median"] + 1), abs(mh["crispr"]["neg_median"]),
          abs(mh["demeter2"]["ceg_median"] + 1), abs(mh["demeter2"]["neg_median"]))),
      "xc4_numbers_that_are_identities": 6,
      "xc4_numbers_that_are_measurements": 2,
      "which_are_measured": ("only the NEG median under the not-expressed scheme, one per screen: "
                            "0.0008 (CRISPR) and 0.0178 (DEMETER2). Everything else XC-4 printed "
                            "is its own arithmetic read back.")}
    print(f"\n1. identity: Hart-scheme medians deviate from (-1, 0) by at most "
          f"{rep['identity_proof']['max_abs_deviation_from_identity']:.2e}")

    # ---- 2. how different are the two anchorings, really? ---------------
    ne_mask = EX <= 0.1
    per_line = ne_mask.sum(axis=1); enough = per_line >= 500
    ne_negC = np.full(nL, np.nan); ne_negD = np.full(nL, np.nan)
    for i in range(nL):
        if not enough[i]: continue
        m = ne_mask[i, :]
        ne_negC[i] = np.nanmedian(CR[i, m]); ne_negD[i] = np.nanmedian(DR[i, m])
    ne_sepC = ne_negC - hart_cegC; ne_sepD = ne_negD - hart_cegD
    okl = enough & (ne_sepC >= SEP_MIN) & (ne_sepD >= SEP_MIN)
    dz_C = (ne_negC - hart_negC) / sepC; dz_D = (ne_negD - hart_negD) / sepD
    rep["how_different_are_the_two_anchorings"] = {
      "shared_component": ("both schemes use the SAME minus-one anchor, the per-line Hart CEGv2 "
                           "median. Only the zero anchor differs. XC-2 and XC-3 therefore vary "
                           "ONE of the two anchor points, not the calibration as a whole."),
      "zero_shift_in_hart_anchor_units": {
        "crispr": {"median": round(float(np.nanmedian(dz_C)), 4),
                   "p95_abs": round(float(np.nanpercentile(np.abs(dz_C), 95)), 4)},
        "demeter2": {"median": round(float(np.nanmedian(dz_D)), 4),
                     "p95_abs": round(float(np.nanpercentile(np.abs(dz_D), 95)), 4)}},
      "scale_ratio_not_expressed_over_hart": {
        "crispr_median": round(float(np.nanmedian(ne_sepC / sepC)), 4),
        "demeter2_median": round(float(np.nanmedian(ne_sepD / sepD)), 4)},
      "reading": ("if the zero shift is a small fraction of an anchor unit and the scale ratio is "
                  "near 1, then XC-2's agreement is close to a restatement that the two zero "
                  "anchors nearly coincide, not independent corroboration of the classification.")}
    print(f"2. zero shift (CRISPR) median {np.nanmedian(dz_C):+.4f} anchor-units, "
          f"p95 |shift| {np.nanpercentile(np.abs(dz_C),95):.4f}; "
          f"scale ratio {np.nanmedian(ne_sepC/sepC):.4f}")

    # ---- 3. negative control A: swap the anchor roles -------------------
    swC = hart_cegC - hart_negC   # = -sepC
    swD = hart_cegD - hart_negD
    conA, eqA = cls(hart_cegC, swC, hart_cegD, swD)
    mA = ~np.isnan(conH) & ~np.isnan(conA)
    checkA = medians_under(hart_cegC, swC, hart_cegD, swD, cidx, nidx)
    rep["NC_A_role_swap"] = {
      "what": "zero <- CEG median, minus-one <- NEG median; a deliberately wrong anchoring",
      "xc4_style_medians": checkA,
      "would_pass_xc4": bool(all(checkA[n]["ceg_median"] < -0.5 and abs(checkA[n]["neg_median"]) <= 0.2
                                 for n in checkA)),
      "class_agreement_with_hart": round(float((eqA[mA] == eqH[mA]).mean()), 4),
      "sign_flip_share_vs_hart": round(float((np.sign(conA[mA]) != np.sign(conH[mA])).mean()), 4)}
    print(f"3. NC-A role swap: would pass XC-4? {rep['NC_A_role_swap']['would_pass_xc4']}; "
          f"class agreement with Hart {rep['NC_A_role_swap']['class_agreement_with_hart']:.4f}")

    # ---- 4. negative control B: size-matched RANDOM anchor sets ---------
    rng = np.random.default_rng(SEED)
    pool = np.array([j for j in range(1, len(hdr))
                     if j not in set(cidx.tolist()) | set(nidx.tolist())])
    pool = np.array([j for j in pool if np.isfinite(CR[:, j]).sum() > nL * 0.5
                     and np.isfinite(DR[:, j]).sum() > nL * 0.5])
    usable_draws, agrees, flips, xc4_passes, seps = 0, [], [], 0, []
    for b in range(N_RANDOM_ANCHOR_DRAWS):
        pc = rng.choice(pool, size=len(cidx), replace=False)
        pn = rng.choice(np.setdiff1d(pool, pc), size=len(nidx), replace=False)
        nC = np.nanmedian(CR[:, pn], axis=1); eC = np.nanmedian(CR[:, pc], axis=1)
        nD = np.nanmedian(DR[:, pn], axis=1); eD = np.nanmedian(DR[:, pc], axis=1)
        sC, sD = nC - eC, nD - eD
        seps.append([float(np.nanmedian(np.abs(sC))), float(np.nanmedian(np.abs(sD)))])
        chk = medians_under(nC, sC, nD, sD, pc, pn)
        if all(chk[n]["ceg_median"] < -0.5 and abs(chk[n]["neg_median"]) <= 0.2 for n in chk):
            xc4_passes += 1
        frac_ok = float(((sC >= SEP_MIN) & (sD >= SEP_MIN)).mean())
        if frac_ok < 0.90:
            continue
        usable_draws += 1
        sCm = np.where(sC >= SEP_MIN, sC, np.nan); sDm = np.where(sD >= SEP_MIN, sD, np.nan)
        cb, eb = cls(nC, sCm, nD, sDm)
        m = ~np.isnan(conH) & ~np.isnan(cb)
        agrees.append(float((eb[m] == eqH[m]).mean()))
        flips.append(float((np.sign(cb[m]) != np.sign(conH[m])).mean()))
    seps = np.array(seps)
    rep["NC_B_random_anchors"] = {
      "what": f"{N_RANDOM_ANCHOR_DRAWS} draws of size-matched random gene sets "
              f"({len(cidx)} pseudo-core-essential, {len(nidx)} pseudo-non-essential) from the "
              "gene axis with the true anchors excluded; the SAME affine map is built from them",
      "draws_passing_xc4_as_written": xc4_passes,
      "draws_passing_xc4_share": round(xc4_passes / N_RANDOM_ANCHOR_DRAWS, 4),
      "median_absolute_separation_achieved": {"crispr": round(float(np.median(seps[:, 0])), 4),
                                              "demeter2": round(float(np.median(seps[:, 1])), 4)},
      "draws_clearing_the_separation_guard_on_90pct_of_lines": usable_draws,
      "class_agreement_with_hart_among_those": (
          {"median": round(float(np.median(agrees)), 4),
           "p05": round(float(np.percentile(agrees, 5)), 4),
           "p95": round(float(np.percentile(agrees, 95)), 4)} if agrees else "none clear the guard"),
      "sign_flip_share_among_those": ({"median": round(float(np.median(flips)), 4)}
                                      if flips else "none clear the guard")}
    print(f"4. NC-B random anchors: {xc4_passes}/{N_RANDOM_ANCHOR_DRAWS} would PASS XC-4; "
          f"{usable_draws} clear the separation guard")

    # ---- 5. negative control C: global rather than per-line -------------
    gC = np.full(nL, float(np.nanmedian(CR[:, nidx]))); gCe = float(np.nanmedian(CR[:, cidx]))
    gD = np.full(nL, float(np.nanmedian(DR[:, nidx]))); gDe = float(np.nanmedian(DR[:, cidx]))
    conC, eqC = cls(gC, np.full(nL, gC[0] - gCe), gD, np.full(nL, gD[0] - gDe))
    mC = ~np.isnan(conH) & ~np.isnan(conC)
    rep["NC_C_global_not_per_line"] = {
      "what": "one scalar anchoring for all lines (pooled medians) instead of per-line",
      "class_agreement_with_hart": round(float((eqC[mC] == eqH[mC]).mean()), 4),
      "sign_flip_share_vs_hart": round(float((np.sign(conC[mC]) != np.sign(conH[mC])).mean()), 4),
      "reading": "measures how much of the calibration's work is per-line rather than global"}
    print(f"5. NC-C global anchoring: class agreement {rep['NC_C_global_not_per_line']['class_agreement_with_hart']:.4f}, "
          f"sign flips {rep['NC_C_global_not_per_line']['sign_flip_share_vs_hart']:.4f}")

    # ---- 6. the non-identity version of XC-4: split-half ----------------
    rng2 = np.random.default_rng(SEED + 1)
    pc_ = rng2.permutation(cidx); pn_ = rng2.permutation(nidx)
    cA, cB = pc_[:len(pc_)//2], pc_[len(pc_)//2:]
    nA, nB = pn_[:len(pn_)//2], pn_[len(pn_)//2:]
    aC = np.nanmedian(CR[:, nA], axis=1); aCe = np.nanmedian(CR[:, cA], axis=1)
    aD = np.nanmedian(DR[:, nA], axis=1); aDe = np.nanmedian(DR[:, cA], axis=1)
    sA_C, sA_D = aC - aCe, aD - aDe
    held = medians_under(aC, sA_C, aD, sA_D, cB, nB)
    rep["split_half_non_identity_check"] = {
      "what": ("calibrate with HALF of each anchor set, then read the medians of the OTHER, "
               "disjoint half. These numbers are not identities and can fail."),
      "n_calibrating": {"ceg": int(len(cA)), "neg": int(len(nA))},
      "n_held_out": {"ceg": int(len(cB)), "neg": int(len(nB))},
      "held_out_medians": {k: {kk: round(vv, 4) for kk, vv in v.items()} for k, v in held.items()},
      "deviation_from_minus_one": {k: round(abs(v["ceg_median"] + 1), 4) for k, v in held.items()},
      "deviation_from_zero": {k: round(abs(v["neg_median"]), 4) for k, v in held.items()}}
    print(f"6. split-half held-out medians: "
          f"CRISPR CEG {held['crispr']['ceg_median']:+.4f} / NEG {held['crispr']['neg_median']:+.4f}; "
          f"D2 CEG {held['demeter2']['ceg_median']:+.4f} / NEG {held['demeter2']['neg_median']:+.4f}")

    # ---- 7. XC-2 redone with NO shared anchor ---------------------------
    # scheme P: zero <- NEG half A, minus-one <- CEG half A
    # scheme Q: zero <- not-expressed, minus-one <- CEG half B   (disjoint from P throughout)
    bCe = np.nanmedian(CR[:, cB], axis=1); bDe = np.nanmedian(DR[:, cB], axis=1)
    qC, qD = ne_negC, ne_negD
    sQ_C, sQ_D = qC - bCe, qD - bDe
    okq = enough & (sQ_C >= SEP_MIN) & (sQ_D >= SEP_MIN)
    sQ_Cm = np.where(okq, sQ_C, np.nan); sQ_Dm = np.where(okq, sQ_D, np.nan)
    sA_Cm = np.where(sA_C >= SEP_MIN, sA_C, np.nan); sA_Dm = np.where(sA_D >= SEP_MIN, sA_D, np.nan)
    conP, eqP = cls(aC, sA_Cm, aD, sA_Dm)
    conQ, eqQ = cls(np.where(okq, qC, np.nan), sQ_Cm, np.where(okq, qD, np.nan), sQ_Dm)
    mPQ = ~np.isnan(conP) & ~np.isnan(conQ)
    rep["XC_2_with_no_shared_anchor"] = {
      "scheme_P": "zero <- Hart NEG half A, minus-one <- Hart CEG half A",
      "scheme_Q": "zero <- not-expressed genes in that line, minus-one <- Hart CEG half B",
      "gene_sets_disjoint": True,
      "n": int(mPQ.sum()),
      "class_agreement": round(float((eqP[mPQ] == eqQ[mPQ]).mean()), 4),
      "sign_flip_share": round(float((np.sign(conP[mPQ]) != np.sign(conQ[mPQ])).mean()), 4),
      "spearman": round(float(stats.spearmanr(conP[mPQ], conQ[mPQ]).statistic), 4),
      "paralogue_free_class_agreement": round(float((eqP[(npar == 0) & mPQ] ==
                                                     eqQ[(npar == 0) & mPQ]).mean()), 4)}
    print(f"7. XC-2 with no shared anchor: agreement "
          f"{rep['XC_2_with_no_shared_anchor']['class_agreement']:.4f}, sign flips "
          f"{rep['XC_2_with_no_shared_anchor']['sign_flip_share']:.4f}")

    # ---- 8. what the raw scales already are -----------------------------
    rep["raw_scale_facts"] = {
      "note": ("needed to state the calibration claim accurately. DepMap's own Chronos pipeline "
               "already scales CRISPR gene effect using ITS common-essential list; DEMETER2 does "
               "not use Hart CEGv2. These are the per-line medians BEFORE any calibration here."),
      "crispr": {"ceg_median_of_per_line": round(float(np.median(hart_cegC)), 4),
                 "neg_median_of_per_line": round(float(np.median(hart_negC)), 4),
                 "separation_median": round(float(np.median(sepC)), 4)},
      "demeter2": {"ceg_median_of_per_line": round(float(np.median(hart_cegD)), 4),
                   "neg_median_of_per_line": round(float(np.median(hart_negD)), 4),
                   "separation_median": round(float(np.median(sepD)), 4)},
      "dynamic_range_ratio": round(float(np.median(sepC) / np.median(sepD)), 4)}
    print(f"8. raw separations: CRISPR {np.median(sepC):.4f}, DEMETER2 {np.median(sepD):.4f}, "
          f"ratio {np.median(sepC)/np.median(sepD):.4f}")

    json.dump(rep, open(os.path.join(out, "CALIBRATION_AUDIT.json"), "w"), indent=2)
    print("\nwritten:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
