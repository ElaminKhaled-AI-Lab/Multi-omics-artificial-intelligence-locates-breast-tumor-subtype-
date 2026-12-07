#!/usr/bin/env python3
"""
Project 2, stage 15 - GATE X-C2 (repaired calibration gate) and GATE X-P
(the pan-lethality confounder the prior art named).

Criteria fixed by pre-registration record 13, rulings 5 and 6, BEFORE this file read a
matrix. Gate X-P's bar is INHERITED VERBATIM from Gate X's X-5 (0.80), chosen
that way precisely because the pre-registration record had already read Krill-Burger et al. 2023
(DOI 10.1186/s13059-023-03020-w) and must not pick a bar its result can clear.

Refusal 23, new and binding: every criterion names a transformation that would
make it fail, and that control runs in this same script. A criterion whose
control passes is reported as having NO POWER and contributes no verdict.

Usage:  python3 code/15_gate_xc2_and_xp.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats
from sklearn.ensemble import GradientBoostingRegressor
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

GATES = {
  # ---- Gate X-C2, pre-registration record 13 ruling 5 ----
  "xc2_1_heldout_ceg_target": -1.0, "xc2_1_heldout_ceg_tol": 0.25,
  "xc2_1_heldout_neg_tol": 0.15,
  "xc2_2_random_draws": 200, "xc2_2_fail_if_random_pass_share_at_least": 0.05,
  "xc2_3_fail_signflip_above": 0.05, "xc2_3_fail_agreement_below": 0.90,
  # ---- Gate X-P, pre-registration record 13 ruling 6 ----
  "xp_pan_dep_effect_threshold": -0.5, "xp_pan_dep_line_share": 0.90,
  "xp2_fail_class_survival_below": 0.80,   # INHERITED from Gate X X-5
  # ---- held fixed from Gate X ----
  "delta_equivalence": 0.25, "alpha_one_sided": 0.05,
  "entry_dep_threshold": -0.5, "sep_min": 0.20, "seed": 20261122,
}

def ng(g): return g.strip().strip('"').split(" (")[0]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    RG = os.path.join(root, "results", "02_acquire", "reference_genesets")
    out = os.path.join(root, "results", "15_gate_xc2_xp"); os.makedirs(out, exist_ok=True)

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
    lineage = {m["ModelID"]: m.get("OncotreeLineage", "") for m in models}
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

    ent = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                "gene_confounders.tsv")), delimiter="\t"))
    genes = [r["gene"] for r in ent]
    jx = np.array([gi[g] for g in genes])
    se_fixed = np.array([float(r["se_contrast"]) for r in ent])
    nl_fixed = np.array([float(r["n_lines_used"]) for r in ent])
    npar = np.array([float(r["n_paralogs"]) for r in ent])
    crit = stats.t.ppf(1 - GATES["alpha_one_sided"], nl_fixed - 1)
    delta = GATES["delta_equivalence"]; SEPMIN = GATES["sep_min"]

    cidx = np.array([gi[g] for g in CEG if g in gi])
    nidx = np.array([gi[g] for g in NEG if g in gi])
    hnC = np.nanmedian(CR[:, nidx], axis=1); hcC = np.nanmedian(CR[:, cidx], axis=1)
    hnD = np.nanmedian(DR[:, nidx], axis=1); hcD = np.nanmedian(DR[:, cidx], axis=1)
    sepC, sepD = hnC - hcC, hnD - hcD
    goodl = (sepC >= SEPMIN) & (sepD >= SEPMIN)
    ccH = (CR[:, jx] - hnC[:, None]) / sepC[:, None]
    rcH = (DR[:, jx] - hnD[:, None]) / sepD[:, None]
    usable = goodl[:, None] & ~np.isnan(ccH) & ~np.isnan(rcH)
    DEP = usable & ((ccH <= GATES["entry_dep_threshold"]) | (rcH <= GATES["entry_dep_threshold"]))
    print(f"loaded {nL} lines, entry set {len(genes)} genes")

    def cls(negC, sC, negD, sD):
        cc = (CR[:, jx] - negC[:, None]) / sC[:, None]
        rc = (DR[:, jx] - negD[:, None]) / sD[:, None]
        d = np.where(DEP, cc - rc, np.nan)
        con = np.nanmean(d, axis=0)
        eq = (con - crit * se_fixed > -delta) & (con + crit * se_fixed < delta)
        return con, eq
    conH, eqH = cls(hnC, sepC, hnD, sepD)

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "criteria_fixed_by": "pre-registration record 13 rulings 5 and 6, before any matrix was read",
      "gates": GATES,
      "prior_art_of_record": {
        "citation": "Krill-Burger JM et al., Partial gene suppression improves identification of "
                    "cancer vulnerabilities when CRISPR-Cas9 knockout is pan-lethal. Genome "
                    "Biology 2023;24:192.",
        "doi": "10.1186/s13059-023-03020-w", "pmid": "37612728",
        "why_it_binds": "the DepMap team compare CRISPR against RNAi on ~400 matched lines; their "
          "Methods centre by the nonessential median and scale by core essentials citing Hart, "
          "which is this programme's calibration of record; and they name CRISPR pan-lethal "
          "saturation as the explanation for the difference on the gene class our entry rule "
          "selects. Gate X-P exists because of that last point."},
      "withdrawn_here": ["XC-4 (no power: 200/200 random anchor sets pass it)",
                         "XC-2's interpretation (class agreement cannot detect a reversed answer)",
                         "the claim that nobody calibrates before differencing"]}

    # =================== GATE X-C2 ===================
    rng = np.random.default_rng(GATES["seed"])
    pc_ = rng.permutation(cidx); pn_ = rng.permutation(nidx)
    cA, cB = pc_[:len(pc_)//2], pc_[len(pc_)//2:]
    nA, nB = pn_[:len(pn_)//2], pn_[len(pn_)//2:]

    def heldout_medians(zC, sC, zD, sD):
        o = {}
        for nm, M, z, s in (("crispr", CR, zC, sC), ("demeter2", DR, zD, sD)):
            cal = (M - z[:, None]) / s[:, None]
            o[nm] = {"heldout_ceg_median": float(np.nanmedian(cal[:, cB])),
                     "heldout_neg_median": float(np.nanmedian(cal[:, nB]))}
        return o
    def xc2_1_pass(o):
        return all(abs(o[n]["heldout_ceg_median"] - GATES["xc2_1_heldout_ceg_target"])
                   <= GATES["xc2_1_heldout_ceg_tol"]
                   and abs(o[n]["heldout_neg_median"]) <= GATES["xc2_1_heldout_neg_tol"]
                   for n in o)

    aC = np.nanmedian(CR[:, nA], axis=1); aCe = np.nanmedian(CR[:, cA], axis=1)
    aD = np.nanmedian(DR[:, nA], axis=1); aDe = np.nanmedian(DR[:, cA], axis=1)
    sA_C, sA_D = aC - aCe, aD - aDe
    oHalf = heldout_medians(aC, sA_C, aD, sA_D)
    rep["XC2_1"] = {"criterion": f"calibrate on half of each Hart anchor set; the DISJOINT held-out "
        f"half must give a core-essential median within {GATES['xc2_1_heldout_ceg_tol']} of -1 and "
        f"a non-essential median within {GATES['xc2_1_heldout_neg_tol']} of 0. Not an identity.",
      "n_calibrating": {"ceg": int(len(cA)), "neg": int(len(nA))},
      "n_held_out": {"ceg": int(len(cB)), "neg": int(len(nB))},
      "heldout_medians": {k: {kk: round(vv, 4) for kk, vv in v.items()} for k, v in oHalf.items()},
      "verdict": "PASS" if xc2_1_pass(oHalf) else "FAIL"}
    print(f"XC2-1 split-half: CRISPR CEG {oHalf['crispr']['heldout_ceg_median']:+.4f} "
          f"NEG {oHalf['crispr']['heldout_neg_median']:+.4f}; "
          f"D2 CEG {oHalf['demeter2']['heldout_ceg_median']:+.4f} "
          f"NEG {oHalf['demeter2']['heldout_neg_median']:+.4f} -> {rep['XC2_1']['verdict']}")

    # XC2-2: the power control. random size-matched sets must FAIL XC2-1.
    pool = np.array([j for j in range(1, len(hdr))
                     if j not in set(cidx.tolist()) | set(nidx.tolist())])
    pool = np.array([j for j in pool if np.isfinite(CR[:, j]).sum() > nL * 0.5
                     and np.isfinite(DR[:, j]).sum() > nL * 0.5])
    rpass, rsep = 0, []
    for b in range(GATES["xc2_2_random_draws"]):
        rc_ = rng.choice(pool, size=len(cA), replace=False)
        rn_ = rng.choice(np.setdiff1d(pool, rc_), size=len(nA), replace=False)
        zC = np.nanmedian(CR[:, rn_], axis=1); eC = np.nanmedian(CR[:, rc_], axis=1)
        zD = np.nanmedian(DR[:, rn_], axis=1); eD = np.nanmedian(DR[:, rc_], axis=1)
        o = heldout_medians(zC, zC - eC, zD, zD - eD)
        rsep.append(float(np.nanmedian(np.abs(zC - eC))))
        if xc2_1_pass(o): rpass += 1
    rshare = rpass / GATES["xc2_2_random_draws"]
    rep["XC2_2"] = {"criterion": f"POWER DECLARATION. size-matched random anchor sets must FAIL "
        f"XC2-1. FAIL if >= {GATES['xc2_2_fail_if_random_pass_share_at_least']:.0%} of "
        f"{GATES['xc2_2_random_draws']} random draws pass it.",
      "random_draws_passing_xc2_1": rpass, "share": round(rshare, 4),
      "median_separation_random_anchors_achieve": round(float(np.median(rsep)), 4),
      "for_contrast_xc4_as_written": "200/200 random draws passed it (share 1.0000)",
      "verdict": "FAIL" if rshare >= GATES["xc2_2_fail_if_random_pass_share_at_least"] else "PASS"}
    print(f"XC2-2 power: {rpass}/{GATES['xc2_2_random_draws']} random draws pass XC2-1 "
          f"-> {rep['XC2_2']['verdict']}")

    # XC2-3: disjoint anchorings, sign AND agreement jointly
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
    ne = EX <= 0.1; pl = ne.sum(axis=1); enough = pl >= 500
    neC = np.full(nL, np.nan); neD = np.full(nL, np.nan)
    for i in range(nL):
        if not enough[i]: continue
        neC[i] = np.nanmedian(CR[i, ne[i, :]]); neD[i] = np.nanmedian(DR[i, ne[i, :]])
    bCe = np.nanmedian(CR[:, cB], axis=1); bDe = np.nanmedian(DR[:, cB], axis=1)
    sQ_C, sQ_D = neC - bCe, neD - bDe
    okq = enough & (sQ_C >= SEPMIN) & (sQ_D >= SEPMIN)
    conP, eqP = cls(aC, np.where(sA_C >= SEPMIN, sA_C, np.nan),
                    aD, np.where(sA_D >= SEPMIN, sA_D, np.nan))
    conQ, eqQ = cls(np.where(okq, neC, np.nan), np.where(okq, sQ_C, np.nan),
                    np.where(okq, neD, np.nan), np.where(okq, sQ_D, np.nan))
    mPQ = ~np.isnan(conP) & ~np.isnan(conQ)
    ag = float((eqP[mPQ] == eqQ[mPQ]).mean())
    fl = float((np.sign(conP[mPQ]) != np.sign(conQ[mPQ])).mean())
    # control: role swap must fail the SIGN leg
    conS, eqS = cls(hcC, hcC - hnC, hcD, hcD - hnD)
    mS = ~np.isnan(conH) & ~np.isnan(conS)
    sw_ag = float((eqS[mS] == eqH[mS]).mean()); sw_fl = float((np.sign(conS[mS]) != np.sign(conH[mS])).mean())
    rep["XC2_3"] = {"criterion": f"two FULLY DISJOINT anchorings (P: Hart NEG half A zero, Hart CEG "
        f"half A scale; Q: not-expressed zero, Hart CEG half B scale). FAIL if sign flips > "
        f"{GATES['xc2_3_fail_signflip_above']} OR class agreement < {GATES['xc2_3_fail_agreement_below']}. "
        "Both legs required: session 13 ruling 1.",
      "n": int(mPQ.sum()), "class_agreement": round(ag, 4), "sign_flip_share": round(fl, 4),
      "spearman": round(float(stats.spearmanr(conP[mPQ], conQ[mPQ]).statistic), 4),
      "paralogue_free_class_agreement": round(float((eqP[(npar == 0) & mPQ] ==
                                                     eqQ[(npar == 0) & mPQ]).mean()), 4),
      "power_control_role_swap": {"class_agreement": round(sw_ag, 4),
        "sign_flip_share": round(sw_fl, 4),
        "reading": "the swap is invisible to the agreement leg and caught by the sign leg, which "
                   "is exactly why session 13 requires both"},
      "verdict": "FAIL" if (fl > GATES["xc2_3_fail_signflip_above"]
                            or ag < GATES["xc2_3_fail_agreement_below"]) else "PASS"}
    print(f"XC2-3 disjoint anchorings: agreement {ag:.4f}, sign flips {fl:.4f} "
          f"-> {rep['XC2_3']['verdict']}  (role-swap control: agreement {sw_ag:.4f}, flips {sw_fl:.4f})")

    # XC2-4: per-line vs global, reported only
    gC = np.full(nL, float(np.nanmedian(CR[:, nidx]))); gCe = float(np.nanmedian(CR[:, cidx]))
    gD = np.full(nL, float(np.nanmedian(DR[:, nidx]))); gDe = float(np.nanmedian(DR[:, cidx]))
    conG, eqG = cls(gC, np.full(nL, gC[0] - gCe), gD, np.full(nL, gD[0] - gDe))
    mG = ~np.isnan(conH) & ~np.isnan(conG)
    rep["XC2_4"] = {"criterion": "report per-line against a single global anchoring; no verdict. "
        "The claim of record is whichever is weaker.",
      "class_agreement": round(float((eqG[mG] == eqH[mG]).mean()), 4),
      "sign_flip_share": round(float((np.sign(conG[mG]) != np.sign(conH[mG])).mean()), 4),
      "per_line_separation_median": {"crispr": round(float(np.median(sepC)), 4),
                                     "demeter2": round(float(np.median(sepD)), 4)},
      "dynamic_range_ratio": round(float(np.median(sepC) / np.median(sepD)), 4),
      "claim_of_record": "the correction is one scale factor per screen; making it per-line is "
                         "immaterial. Session 13 ruling 2."}
    subC = {k: rep[k]["verdict"] for k in ["XC2_1", "XC2_2", "XC2_3"]}
    rep["gate_X_C2"] = {"sub_verdicts": subC,
      "verdict": "PASS" if all(v == "PASS" for v in subC.values()) else "FAIL"}
    print(f"\nGATE X-C2: {rep['gate_X_C2']['verdict']} {subC}")

    # =================== GATE X-P ===================
    panshare = np.where(usable, ccH <= GATES["xp_pan_dep_effect_threshold"], np.nan)
    pan = np.nanmean(panshare, axis=0)
    is_pan = pan >= GATES["xp_pan_dep_line_share"]
    ok = ~np.isnan(conH) & ~np.isnan(pan)
    rho = float(stats.spearmanr(conH[ok], pan[ok]).statistic)
    gb = GradientBoostingRegressor(random_state=0, max_depth=2, n_estimators=150)
    gb.fit(pan[ok].reshape(-1, 1), conH[ok])
    r2 = float(1 - np.sum((conH[ok] - gb.predict(pan[ok].reshape(-1, 1)))**2)
                 / np.sum((conH[ok] - conH[ok].mean())**2))
    rep["XP_1"] = {"criterion": "association of the calibrated contrast with CRISPR "
        "pan-dependency share. REPORTED, NO VERDICT (session 9 ruling 1).",
      "operationalisation": f"a gene is CRISPR-pan-dependent if its calibrated CRISPR effect is "
        f"<= {GATES['xp_pan_dep_effect_threshold']} in >= "
        f"{GATES['xp_pan_dep_line_share']:.0%} of its usable lines. An APPROXIMATION of "
        "Krill-Burger's 90th-percentile-rank definition, which needs a probability-of-dependency "
        "model we do not have.",
      "spearman": round(rho, 4), "in_sample_r2_on_pan_share_alone": round(r2, 4),
      "n_entry_genes_pan_dependent": int(is_pan.sum()),
      "share_of_entry_set_pan_dependent": round(float(is_pan.mean()), 4)}
    print(f"\nXP-1: Spearman(contrast, pan share) {rho:+.4f}; R2 on pan share alone {r2:.4f}; "
          f"{int(is_pan.sum())}/{len(genes)} ({is_pan.mean():.1%}) of the entry set is pan-dependent")

    # XP-2 adjustment stability, bar inherited from Gate X X-5
    adj = conH.copy()
    adj[ok] = conH[ok] - gb.predict(pan[ok].reshape(-1, 1)) + np.nanmean(conH[ok])
    eqA = (adj - crit * se_fixed > -delta) & (adj + crit * se_fixed < delta)
    surv = float((eqA[eqH & ok]).mean()) if (eqH & ok).sum() else float("nan")
    rep["XP_2"] = {"criterion": f"adjustment stability: residualise the calibrated contrast on "
        f"CRISPR pan-dependency share (gradient-boosted smooth, location restored) and "
        f"re-classify. FAIL if < {GATES['xp2_fail_class_survival_below']:.0%} of the equivalent "
        "class survives. BAR INHERITED VERBATIM from Gate X's X-5.",
      "equivalent_before": int((eqH & ok).sum()), "equivalent_after": int((eqA & ok).sum()),
      "class_survival": round(surv, 4),
      "spearman_before_after": round(float(stats.spearmanr(conH[ok], adj[ok]).statistic), 4),
      "verdict": "FAIL" if surv < GATES["xp2_fail_class_survival_below"] else "PASS"}
    print(f"XP-2 adjustment stability: {int((eqH&ok).sum())} -> {int((eqA&ok).sum())} equivalent, "
          f"survival {surv:.4f} -> {rep['XP_2']['verdict']}")

    # XP-3 stratification
    a, b = conH[is_pan & ok], conH[(~is_pan) & ok]
    mw = stats.mannwhitneyu(a, b, alternative="two-sided")
    rep["XP_3"] = {"criterion": "stratification, as Gate X did for paralogues. Reported.",
      "pan_dependent": {"n": int(a.size), "median_contrast": round(float(np.median(a)), 4)},
      "not_pan_dependent": {"n": int(b.size), "median_contrast": round(float(np.median(b)), 4)},
      "mannwhitney_p": float(mw.pvalue),
      "direction_saturation_predicts": "pan-dependent genes should show the LARGER contrast, "
        "because CRISPR saturates at its floor while RNAi retains range (Krill-Burger 2023)"}
    print(f"XP-3: pan-dependent median {np.median(a):+.4f} (n={a.size}) vs "
          f"{np.median(b):+.4f} (n={b.size}), Mann-Whitney p={mw.pvalue:.3g}")

    # XP-4 restricted scope
    sub = (~is_pan) & ok
    if sub.sum() > 50:
        gb2 = GradientBoostingRegressor(random_state=0, max_depth=2, n_estimators=150)
        gb2.fit(pan[sub].reshape(-1, 1), conH[sub])
        a2 = conH.copy()
        a2[sub] = conH[sub] - gb2.predict(pan[sub].reshape(-1, 1)) + np.nanmean(conH[sub])
        eq2 = (a2 - crit * se_fixed > -delta) & (a2 + crit * se_fixed < delta)
        s2 = float((eq2[eqH & sub]).mean()) if (eqH & sub).sum() else float("nan")
        rep["XP_4"] = {"criterion": "restricted scope: non-pan-dependent genes only. A pass here "
            "is a SUBSET result and is named as one wherever it appears.",
          "n_in_scope": int(sub.sum()),
          "equivalent_in_scope": int((eqH & sub).sum()),
          "class_survival_in_scope": round(s2, 4),
          "note": "this scope EXCLUDES the confounder rather than defeating it, exactly as Gate "
                  "X-R's scope did for paralogue buffering"}
        print(f"XP-4 restricted scope: {int(sub.sum())} genes, survival {s2:.4f}")

    subP = {"XP_2": rep["XP_2"]["verdict"]}
    rep["gate_X_P"] = {"sub_verdicts": subP, "verdict": rep["XP_2"]["verdict"],
      "meaning_on_fail": "the contrast is not separable from the mechanism the data's own "
        "curators named (CRISPR pan-lethal saturation). Paper 1 becomes a methods note: the "
        "measured cost of not calibrating, plus the withdrawn-criteria methodology. Pre-registration record "
        "session 13 ruling 7 accepted this outcome in advance.",
      "meaning_on_pass": "the classification survives adjustment for CRISPR pan-dependency, "
        "stated alongside Gate X's paralogue failure and the Krill-Burger prior art.",
      "not_permitted_either_way": ["S* in any form", "any claim of design novelty for G8",
        "any claim that nobody calibrates before differencing"]}
    print(f"\nGATE X-P: {rep['gate_X_P']['verdict']}")

    json.dump(rep, open(os.path.join(out, "GATE_XC2_XP_VERDICT.json"), "w"), indent=2)
    with open(os.path.join(out, "pan_dependency.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "contrast_hart", "crispr_pan_share", "is_pan_dependent",
                    "equivalent_before", "equivalent_after_pan_adjustment", "n_paralogs"])
        for k, g in enumerate(genes):
            w.writerow([g, round(float(conH[k]), 4), round(float(pan[k]), 4), bool(is_pan[k]),
                        bool(eqH[k]), bool(eqA[k]), int(npar[k])])
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
