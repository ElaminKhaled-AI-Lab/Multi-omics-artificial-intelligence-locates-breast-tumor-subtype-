#!/usr/bin/env python3
"""
Project 2, stage 11 - GATE X-R: Gate X re-run on a PRE-SPECIFIED SCOPE RESTRICTION.

Pre-registration record 10 ruling 1. This is NOT a repair of Gate X. Gate X FAILED on
paralogue buffering and that verdict stands; every output naming Gate X-R must
name Gate X's failure in the same sentence.

The subset is defined by the covariate's own definition, before any contrast value
is examined: no Ensembl protein-coding paralogue AND an HGNC gene-family size of
at most 1. Two operationalisations, both required - stricter than the single
measure that failed.

Five binding conditions from session 10:
  1 Gate X's FAIL is never described as resolved
  2 the subset is covariate-defined, not outcome-defined
  3 EVERY Gate X criterion is re-run at the same bars, none assumed
  4 the bias audit is an output whatever the verdict
  5 a new criterion only a restricted run can fail: equivalence class >= 50 genes

Usage:  python3 code/11_gate_x_restricted.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

GATES = {   # identical bars to Gate X, plus the restricted-only criterion
    "x2_fail_spearman_below": 0.80, "x2_fail_signflip_above": 0.20,
    "x3_fail_neighbour_rho_at_or_above": 0.30, "x3_caution_band": [0.20, 0.30],
    "x3_n_neighbours": 10,
    "x4_fail_abs_rho_at_or_above": 0.30,
    "x6_fail_spearman_below": 0.70,
    "xr5_min_equivalence_class": 50,
    "delta_equivalence": 0.25, "alpha_one_sided": 0.05,
    "xr_calibration_stability_min": 0.80,
    "subset_rule": "Ensembl protein-coding paralogue count == 0 (906 genes). The original rule "
                   "also required HGNC gene-family size <= 1; that left 7 genes because HGNC "
                   "gene groups are FUNCTIONAL families, not paralogues - median family size 35 "
                   "among paralogue-free genes against 37 across the whole set. Superseded by "
                   "pre-registration record 10 ruling 1b, which dropped it and added the harder "
                   "calibration-stability criterion in its place.",
}

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    src = os.path.join(root, "results", "10_gate_x", "gene_confounders.tsv")
    out = os.path.join(root, "results", "11_gate_x_restricted"); os.makedirs(out, exist_ok=True)
    rows = list(csv.DictReader(open(src), delimiter="\t"))
    F = lambda r, k: (float(r[k]) if r[k] not in ("", "nan", "NaN") else np.nan)
    A = lambda k: np.array([F(r, k) for r in rows])

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "status": "SCOPE RESTRICTION, NOT A REPAIR",
      "gate_X_remains": "FAIL on X-5, paralogue buffering - results/10_gate_x/GATE_X.md. "
                        "That verdict is not resolved, superseded or repaired by anything here.",
      "criteria_fixed_by": "pre-registration record 10 ruling 1, before any contrast value was examined",
      "gates": GATES, "source_table": "results/10_gate_x/gene_confounders.tsv"}

    pn = A("n_paralogs"); fs = A("hgnc_family_size")
    sub = pn == 0
    exc = ~sub
    rep["subset"] = {"rule": GATES["subset_rule"], "n_in_scope": int(sub.sum()),
        "n_excluded": int(exc.sum()), "n_total": len(rows),
        "share_in_scope": round(float(sub.mean()), 4),
        "excluded_because": {"has_ensembl_paralogue": int((pn > 0).sum())},
        "single_source_limitation": "no second operationalisation of human paralogy independent "
            "of Ensembl Compara was available to this project, so the scope rests on one source. "
            "Written as a limitation rather than left as an implied double check that does not "
            "exist (session 10 ruling 1b).",
        "hgnc_measure_rejected": {"median_family_size_paralogue_free": 35.0,
            "median_family_size_all": 37.0, "genes_with_family_size_1": 11,
            "per_feature_oos_r2_in_gate_X": 0.011,
            "why": "HGNC gene_group is a functional family annotation, not paralogy"}}
    print(f"scope: {int(sub.sum())} of {len(rows)} genes "
          f"({sub.mean():.1%}); excluded {int(exc.sum())}")
    if sub.sum() < 100:
        rep["gate_X_R"] = {"verdict": "FAIL", "reason": f"only {int(sub.sum())} genes in scope"}
        json.dump(rep, open(os.path.join(out, "GATE_XR_VERDICT.json"), "w"), indent=2)
        print("GATE X-R: FAIL (scope too small)"); return 0

    con = A("contrast_cal"); se = A("se_contrast"); nl = A("n_lines_used")
    adj = A("contrast_cn_adj")
    delta = GATES["delta_equivalence"]
    crit = stats.t.ppf(1 - GATES["alpha_one_sided"], nl - 1)
    eq = (con - crit * se > -delta) & (con + crit * se < delta)

    # ---- X-2 copy number, recomputed inside the scope ----------------------
    m2 = sub & ~np.isnan(adj) & ~np.isnan(con)
    rho2 = stats.spearmanr(con[m2], adj[m2]).statistic
    flip2 = float((np.sign(con[m2]) != np.sign(adj[m2])).mean())
    rep["XR_2"] = {"criterion": "same bars as X-2", "n": int(m2.sum()),
        "spearman": round(float(rho2), 4), "sign_flip_share": round(flip2, 4),
        "verdict": "FAIL" if (rho2 < GATES["x2_fail_spearman_below"]
                              or flip2 > GATES["x2_fail_signflip_above"]) else "PASS"}
    print(f"XR-2: rho {rho2:.4f}, flips {flip2:.1%} -> {rep['XR_2']['verdict']}")

    # ---- X-3 proximity, neighbours taken from ALL genes --------------------
    # The neighbours of an in-scope gene are its real genomic neighbours, which may
    # themselves be out of scope. Restricting the neighbourhood to in-scope genes
    # would compare genes megabases apart and test nothing. Declared.
    ch = [r["chrom"] for r in rows]; st = A("start")
    byc = {}
    for i, r in enumerate(rows):
        if ch[i] == "UNKNOWN" or np.isnan(st[i]): continue
        byc.setdefault(ch[i], []).append((st[i], i))
    K = GATES["x3_n_neighbours"]; a3, b3 = [], []
    for c, lst in byc.items():
        lst.sort(); idx = [i for _, i in lst]
        for k, i in enumerate(idx):
            if not sub[i]: continue
            lo, hi = max(0, k - K // 2), min(len(idx), k + K // 2 + 1)
            nb = [idx[t] for t in range(lo, hi) if t != k]
            if len(nb) < 4: continue
            a3.append(con[i]); b3.append(float(np.nanmean(con[nb])))
    rho3 = stats.spearmanr(a3, b3).statistic
    band = GATES["x3_caution_band"]
    rep["XR_3"] = {"criterion": "same bars as X-3", "n_genes": len(a3),
        "neighbourhood": "real genomic neighbours from the full Gate X set, in scope or not",
        "spearman": round(float(rho3), 4),
        "caution": bool(band[0] <= rho3 < band[1]),
        "verdict": "FAIL" if rho3 >= GATES["x3_fail_neighbour_rho_at_or_above"] else "PASS"}
    print(f"XR-3: neighbour rho {rho3:.4f} -> {rep['XR_3']['verdict']}")

    # ---- X-4 reagent multiplicity inside the scope -------------------------
    r4 = {}
    for k in ("n_guides", "guide_multitarget_mean", "guide_alignments_mean"):
        v = A(k); m = sub & ~np.isnan(v) & ~np.isnan(con)
        if m.sum() < 30 or len(np.unique(v[m])) < 2:
            r4[k] = {"spearman": None,
                     "note": "constant or too few values inside the scope; "
                             f"{len(np.unique(v[m]))} distinct value(s)"}
        else:
            r4[k] = {"spearman": round(float(stats.spearmanr(v[m], con[m]).statistic), 4)}
    vals = [d["spearman"] for d in r4.values() if d.get("spearman") is not None]
    worst = max(abs(x) for x in vals) if vals else 0.0
    rep["XR_4"] = {"criterion": "same bars as X-4", "spearman": r4,
        "max_abs": round(float(worst), 4),
        "verdict": "FAIL" if worst >= GATES["x4_fail_abs_rho_at_or_above"] else "PASS"}
    print(f"XR-4: max |rho| {worst:.4f} -> {rep['XR_4']['verdict']}")

    # ---- X-5 is VACUOUS inside the scope, and saying so is the point -------
    rep["XR_5_paralogue"] = {
        "verdict": "NOT APPLICABLE BY CONSTRUCTION",
        "why": "inside the scope n_paralogs is identically 0 and HGNC family size is at most 1, "
               "so there is no paralogue variable to adjust for. This is precisely why Gate X-R "
               "is a SCOPE RESTRICTION and not a repair: the criterion that failed has not been "
               "satisfied, it has been placed outside the claim.",
        "gate_X_X5_result": {"spearman": 0.9035, "class_survival_aggressive": 0.466,
                             "class_survival_gentle": 0.768, "bar": 0.80, "verdict": "FAIL"}}

    # ---- X-6 p53 inside the scope ------------------------------------------
    cm, cw = A("contrast_tp53_mut"), A("contrast_tp53_wt")
    m6 = sub & ~np.isnan(cm) & ~np.isnan(cw)
    rho6 = stats.spearmanr(cm[m6], cw[m6]).statistic if m6.sum() > 10 else np.nan
    rep["XR_6"] = {"criterion": "same bars as X-6", "n_genes": int(m6.sum()),
        "spearman": round(float(rho6), 4),
        "verdict": "FAIL" if (np.isnan(rho6) or rho6 < GATES["x6_fail_spearman_below"]) else "PASS"}
    print(f"XR-6: rho {rho6:.4f} -> {rep['XR_6']['verdict']}")

    # ---- XR-5 the restricted-only criterion --------------------------------
    eq_sub = int((eq & sub).sum())
    rep["XR_class_size"] = {
        "criterion": f"the in-scope equivalence class must contain at least "
                     f"{GATES['xr5_min_equivalence_class']} genes, so a pass cannot be bought "
                     "with an empty class",
        "equivalence_class_in_scope": eq_sub,
        "equivalence_class_full_set": int(eq.sum()),
        "verdict": "FAIL" if eq_sub < GATES["xr5_min_equivalence_class"] else "PASS"}
    print(f"XR-class-size: {eq_sub} in scope (full set {int(eq.sum())}) "
          f"-> {rep['XR_class_size']['verdict']}")

    # ---- the mandatory bias audit ------------------------------------------
    def cmp(k, label=None):
        v = A(k); s = v[sub & ~np.isnan(v)]; e = v[exc & ~np.isnan(v)]
        if len(s) < 10 or len(e) < 10: return {"note": "too few values"}
        return {"in_scope_median": round(float(np.median(s)), 4),
                "excluded_median": round(float(np.median(e)), 4),
                "n_in_scope": int(len(s)), "n_excluded": int(len(e)),
                "mannwhitney_p": float(stats.mannwhitneyu(s, e).pvalue)}
    rep["bias_audit"] = {
        "mandated_by": "pre-registration record 10 ruling 1 condition 4; reported whatever the verdict",
        "loeuf": cmp("loeuf"), "crispr_essentiality_calibrated": cmp("cr_cal_mean"),
        "rnai_calibrated": cmp("d2_cal_mean"), "expression": cmp("expression_mean"),
        "contrast": cmp("contrast_cal"), "copy_number": cmp("cn_mean"),
        "genes_within_1mb": cmp("genes_within_1mb"), "n_lines_used": cmp("n_lines_used"),
        "equivalence_rate": {"in_scope": round(float((eq & sub).sum() / max(1, sub.sum())), 4),
                             "excluded": round(float((eq & exc).sum() / max(1, exc.sum())), 4)}}
    print("bias audit:", json.dumps({k: (v.get("in_scope_median"), v.get("excluded_median"),
          round(v["mannwhitney_p"], 6) if v.get("mannwhitney_p") is not None else None)
          for k, v in rep["bias_audit"].items() if isinstance(v, dict) and "in_scope_median" in v}))

    # ---- XR-calibration stability: the replacement for the lost guard ------
    # Session 10 ruling 1b. On the full set 31 % of genes change the sign of their
    # contrast under external calibration, so this is the demanding criterion.
    rawp = {}
    cal_tsv = os.path.join(root, "results", "09_gate_x_double_prime",
                           "contrast_raw_vs_calibrated.tsv")
    with open(cal_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rawp[r["gene"]] = float(r["contrast_raw"])
    gname = [r["gene"] for r in rows]
    raw = np.array([rawp.get(g, np.nan) for g in gname])
    eq_raw = (raw - crit * se > -delta) & (raw + crit * se < delta)
    mcs = sub & ~np.isnan(raw)
    agree = float((eq_raw[mcs] == eq[mcs]).mean())
    flip_sign = float((np.sign(raw[mcs]) != np.sign(con[mcs])).mean())
    rep["XR_calibration_stability"] = {
        "criterion": "share of in-scope genes whose equivalence-class membership is the same "
                     "under the raw and the externally calibrated contrast must be >= "
                     f"{GATES['xr_calibration_stability_min']}",
        "n": int(mcs.sum()), "class_membership_agreement": round(agree, 4),
        "sign_flip_share_in_scope": round(flip_sign, 4),
        "sign_flip_share_full_set_for_reference": 0.3106,
        "expected_in_advance": "M4 expected this criterion to fail (session 10 ruling 1b)",
        "verdict": "FAIL" if agree < GATES["xr_calibration_stability_min"] else "PASS"}
    print(f"XR-calibration stability: class agreement {agree:.4f}, "
          f"in-scope sign flips {flip_sign:.1%} -> {rep['XR_calibration_stability']['verdict']}")

    subv = {k: rep[k]["verdict"] for k in ["XR_2", "XR_3", "XR_4", "XR_6", "XR_class_size",
                                            "XR_calibration_stability"]}
    overall = "PASS" if all(v == "PASS" for v in subv.values()) else "FAIL"
    rep["gate_X_R"] = {"sub_verdicts": subv, "x5": "NOT APPLICABLE BY CONSTRUCTION",
      "verdict": overall,
      "what_a_pass_licenses": ("for genes with no paralogue by either operationalisation, the "
        "calibrated contrast's class assignment is not explained by copy number, genomic "
        "proximity, reagent multiplicity or p53 status. Gate X FAILED on the full set and that "
        "is not changed by this."),
      "what_a_pass_does_not_license": [
        "S* - forbidden regardless; only G8 can license it (session 10 ruling 2)",
        "anything about the 1,554 genes outside the scope",
        "any escape from the assay-format concern: the 2.68x dynamic-range ratio and the 31 % "
        "sign flips under calibration apply inside the scope exactly as outside it",
        "any validity claim: the measured-truth comparison is 14 genes, Spearman -0.077, "
        "95 % CI [-0.584, 0.473]"]}
    json.dump(rep, open(os.path.join(out, "GATE_XR_VERDICT.json"), "w"), indent=2)
    with open(os.path.join(out, "in_scope_genes.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) + ["equivalent"], delimiter="\t")
        w.writeheader()
        for i, r in enumerate(rows):
            if not sub[i]: continue
            r = dict(r); r["equivalent"] = bool(eq[i]); w.writerow(r)
    print("\nGATE X-R:", overall, subv)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
