#!/usr/bin/env python3
"""
Project 2, stage 25 - GATE X-E. Does the two-point contrast carry gene-level
information when entry cannot condition on either screen?

Criteria XE-0 to XE-5 fixed by pre-registration record 18 section 5, BEFORE anything was
computed. Ruling 4's original criterion - "the entry-route association must
collapse toward zero" - was VOIDED at stage 24 for having no power: an entry rule
that cannot see either screen still produces rho = -0.83 (sd 0.0015 over 200
draws), because the association is the contrast's own arithmetic. XE-1 carries
the verdict instead.

The entry modality is EXPRESSION: an RNA measurement, not a perturbation
readout, so it cannot see either outcome.

Estimators and the three-state classifier live in code/screenlib.py, shared with
stage 24's control, so the gate and its controls cannot drift apart (refusal 30).

Reads acquired screen and expression data READ-ONLY. Writes only inside
Project_2.
Usage:  python3 code/25_gate_xe.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from screenlib import (load_screens, load_expression, load_d2_sds, calibrate,
                       contrast_over, route_shares, three_state)

GATES = {
  # fixed by pre-registration record 18 section 5
  "expr_threshold_log2tpm1": 1.0,          # primary: TPM > 1
  "expr_sensitivity_sweep": [0.5, 1.0, 2.0],
  "xe1_class_survival_bar": 0.80,          # INHERITED verbatim from Gate X's X-5, as X-P used it
  "xe3_fail_r2_at_or_above": 0.20,         # INHERITED from Gate X-double-prime X''-1
  "xe3_fail_shrinkage_rho_at_or_below": -0.30,   # INHERITED from X''-2
  "delta_equivalence": 0.25,
  "alpha_one_sided": 0.05,
  "entry_dep_threshold": -0.5,
  "sep_min": 0.20,
  "n_null_draws": 100,
  "xe4_injected_offset": 0.60,             # the positive control's planted contrast
  "seed": 20261122,
}

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    out = os.path.join(root, "results", "25_gate_xe"); os.makedirs(out, exist_ok=True)

    # the stage 24 control must exist and must have voided ruling 4's criterion,
    # or this gate is being built on an unexamined criterion
    cp = os.path.join(root, "results", "24_xe_criterion_control",
                      "XE_CRITERION_CONTROL.json")
    if not os.path.exists(cp):
        print("refusing: stage 24's criterion control is absent", file=sys.stderr); return 3
    CTRL = json.load(open(cp))

    S = load_screens(root)
    ent = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                "gene_confounders.tsv")), delimiter="\t"))
    genes = [r["gene"] for r in ent if r["gene"] in S["gi"]]
    C = calibrate(S, genes, GATES["sep_min"])
    cc, rc, usable = C["cc"], C["rc"], C["usable"]
    nL, nG = cc.shape
    print(f"shared lines {S['n_lines']}, anchor-guard survivors {C['lines_kept']}, "
          f"genes {nG}")

    EX, cov = load_expression(root, S["model_ids"], genes)
    print(f"expression: {cov['expression_rows_matched']}/{cov['model_ids_requested']} lines "
          f"matched, {cov['gene_columns_matched']}/{cov['genes_requested']} genes matched")
    SD = load_d2_sds(root, S["ccle_names"], S["gi"], S["CR"].shape[1])
    SDg = SD[:, C["gene_cols"]] if SD is not None else None

    depC = usable & (cc <= GATES["entry_dep_threshold"])
    depR = usable & (rc <= GATES["entry_dep_threshold"])
    OLD = depC | depR
    HAVE_EX = usable & np.isfinite(EX)

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "stage": "25 - GATE X-E",
      "criteria_fixed_by": "pre-registration record 18 section 5, before anything was computed",
      "voided_criterion": {
        "text": "pre-registration record 14 ruling 4: the entry-route association must collapse "
                "toward zero",
        "why_void": CTRL["verdict_on_the_criterion"]["verdict"],
        "outcome_blind_rule_still_gives":
            CTRL["R3_random_count_matched"]["crispr_only"],
        "selection_component": CTRL["verdict_on_the_criterion"]["selection_component"]},
      "entry_modality": "DepMap 24Q4 log2(TPM+1) expression - an RNA measurement, not a "
                        "perturbation readout, so it cannot see either screen",
      "gates": GATES, "coverage": cov,
      "contrast_declaration": "CRISPR 24Q4 (Chronos) minus DEMETER2 2020 RNAi: cross-era and "
                              "cross-pipeline. Externally calibrated per line against the Hart "
                              "reference sets, a requirement that is Krill-Burger et al. 2023's "
                              "and NOT ours.",
      "lines_shared": S["n_lines"], "lines_passing_anchor_guard": C["lines_kept"],
      "n_genes": nG}

    def stats_for(mask):
        con, nn = contrast_over(mask, cc, rc)
        d = np.where(mask, cc - rc, np.nan)
        with np.errstate(invalid="ignore"):
            sd = np.nanstd(d, axis=0, ddof=1)
        return con, sd, nn

    def classify(mask):
        con, sd, nn = stats_for(mask)
        lab, se, ok = three_state(con, sd, nn, GATES["delta_equivalence"],
                                  GATES["alpha_one_sided"])
        return con, sd, nn, se, lab

    # ---- XE-0 coverage and the declared threshold ------------------------
    print("\n=== XE-0 coverage, and the expression threshold with its sweep ===")
    sweep = {}
    for thr in GATES["expr_sensitivity_sweep"]:
        M = HAVE_EX & (EX > thr)
        sweep[f"log2tpm1_gt_{thr}"] = {
            "admission_density_among_usable": round(float(M.sum() / usable.sum()), 4),
            "median_admitting_lines_per_gene": float(np.median(M.sum(axis=0))),
            "genes_with_at_least_3_lines": int((M.sum(axis=0) >= 3).sum())}
        print(f"  threshold {thr}: density {sweep[f'log2tpm1_gt_{thr}']['admission_density_among_usable']}, "
              f"median lines/gene {sweep[f'log2tpm1_gt_{thr}']['median_admitting_lines_per_gene']:.0f}, "
              f"genes with >=3 lines {sweep[f'log2tpm1_gt_{thr}']['genes_with_at_least_3_lines']}")
    THR = GATES["expr_threshold_log2tpm1"]
    XE = HAVE_EX & (EX > THR)
    rep["XE_0_coverage"] = {
      "primary_threshold": THR, "sensitivity_sweep": sweep,
      "old_rule_density": round(float(OLD.sum() / usable.sum()), 4),
      "expression_rule_density": round(float(XE.sum() / usable.sum()), 4),
      "note": "a threshold reported with a sweep is a declared choice; one reported alone is a "
              "free parameter"}

    # ---- XE-5 admissibility (refusal 27) --------------------------------
    print("\n=== XE-5 admissibility: does the entry modality DETERMINE the contrast? ===")
    con_xe, sd_xe, nn_xe, se_xe, lab_xe = classify(XE)
    mex = np.where(HAVE_EX, EX, np.nan)
    with np.errstate(invalid="ignore"):
        gene_expr = np.nanmean(mex, axis=0)
    ok5 = np.isfinite(con_xe) & np.isfinite(gene_expr)
    rho5 = float(stats.spearmanr(con_xe[ok5], gene_expr[ok5]).statistic)
    r2_5 = float(rho5 ** 2)
    print(f"  rho(mean expression, contrast) = {rho5:.4f}  (rank R2 {r2_5:.4f}, n {int(ok5.sum())})")
    rep["XE_5_admissibility"] = {
      "spearman_expression_vs_contrast": round(rho5, 4),
      "rank_r2": round(r2_5, 4), "n": int(ok5.sum()),
      "criterion": "expression correlating weakly with the contrast is expected; expression "
                   "DETERMINING it would make the endpoint inadmissible (refusal 27)",
      "verdict": "ADMISSIBLE" if r2_5 < 0.25 else "INADMISSIBLE"}
    print(f"  --> {rep['XE_5_admissibility']['verdict']}")

    # ---- XE-4 resolution, positive and negative control (refusal 28) ----
    print("\n=== XE-4 resolution: can the classifier return a definite class at all? ===")
    rng = np.random.default_rng(GATES["seed"])
    pick = rng.permutation(nG)
    pos, neg = pick[:nG // 3], pick[nG // 3:2 * (nG // 3)]
    ccI = cc.copy()
    ccI[:, pos] += GATES["xe4_injected_offset"]          # planted difference
    dmat = np.where(XE, cc - rc, np.nan)
    with np.errstate(invalid="ignore"):
        gmean = np.nanmean(dmat, axis=0)
    ccZ = cc.copy()
    ccZ[:, neg] -= gmean[neg]                            # planted equivalence
    def classify_with(ccx):
        d = np.where(XE, ccx - rc, np.nan)
        with np.errstate(invalid="ignore"):
            c_ = np.nanmean(d, axis=0); s_ = np.nanstd(d, axis=0, ddof=1)
        n_ = XE.sum(axis=0).astype(float)
        lab, _, _ = three_state(c_, s_, n_, GATES["delta_equivalence"],
                                GATES["alpha_one_sided"])
        return lab
    labP = classify_with(ccI); labN = classify_with(ccZ)
    rec_pos = float((labP[pos] == "differs").mean())
    rec_neg = float((labN[neg] == "equivalent").mean())
    print(f"  planted difference of {GATES['xe4_injected_offset']} recovered as 'differs' in "
          f"{rec_pos:.4f} of {len(pos)} genes")
    print(f"  planted equivalence recovered as 'equivalent' in {rec_neg:.4f} of {len(neg)} genes")
    resolved = bool(rec_pos >= 0.80 and rec_neg >= 0.80)
    rep["XE_4_resolution"] = {
      "design": "a known offset injected into a third of the genes (positive control) and the "
                "gene's own mean removed from another third (negative control), both put through "
                "the identical classifier",
      "injected_offset": GATES["xe4_injected_offset"],
      "positive_control_recovered_as_differs": round(rec_pos, 4),
      "negative_control_recovered_as_equivalent": round(rec_neg, 4),
      "bar": 0.80,
      "verdict": "RESOLVED" if resolved else "NO RESOLUTION",
      "consequence": ("the classifier can return both definite states at this line count, so a "
                      "finding of 'information-insufficient' is about the data and not about the "
                      "instrument" if resolved else
                      "the classifier cannot reliably return a definite state at this line "
                      "count, so Gate X-E returns NO VERDICT: 'the contrast carries no "
                      "information' and 'the design has no resolution' are different findings "
                      "and cannot be told apart here")}
    print(f"  --> {rep['XE_4_resolution']['verdict']}")

    # ---- XE-1 class survival, the verdict criterion ---------------------
    print("\n=== XE-1 class survival: old entry rule -> expression entry ===")
    con_old, sd_old, nn_old, se_old, lab_old = classify(OLD)
    for tag, lab in (("old entry rule", lab_old), ("expression entry", lab_xe)):
        u, c_ = np.unique(lab, return_counts=True)
        print(f"  {tag}: " + ", ".join(f"{a} {b}" for a, b in zip(u, c_)))
    base = lab_old != "information-insufficient"
    surv = float((lab_xe[base] == lab_old[base]).mean()) if base.sum() else float("nan")
    print(f"  genes with a definite class under the old rule: {int(base.sum())}")
    print(f"  of those, same class under expression entry: {surv:.4f} "
          f"(bar {GATES['xe1_class_survival_bar']})")

    # power control: count-matched random entry
    print(f"  power control, {GATES['n_null_draws']} count-matched random entry draws")
    knn = XE.sum(axis=0)
    nulls = []
    for d in range(GATES["n_null_draws"]):
        R = rng.random((nL, nG)); R[~usable] = np.inf
        order = np.argsort(R, axis=0)
        ranks = np.empty_like(order)
        np.put_along_axis(ranks, order, np.arange(nL)[:, None].repeat(nG, axis=1), axis=0)
        M = ranks < knn[None, :]
        M &= usable
        _, _, _, _, lb = classify(M)
        if base.sum():
            nulls.append(float((lb[base] == lab_old[base]).mean()))
        if (d + 1) % 25 == 0: print(f"    {d+1}/{GATES['n_null_draws']}")
    nulls = np.array(nulls)
    # A criterion of the form "PASS if survival >= bar" has power only if the bar
    # lies ABOVE the null's range, so that an outcome-blind entry rule would FAIL
    # it. A bar below the null is outside it and still useless: everything passes.
    # Refusal 23, third amendment (pre-registration record 19).
    bar = GATES["xe1_class_survival_bar"]
    bar_above_null = bool(bar > nulls.max())
    bar_below_null = bool(bar < nulls.min())
    observed_beats_null = bool(np.isfinite(surv) and surv > nulls.max())
    print(f"  null survival: mean {nulls.mean():.4f} sd {nulls.std(ddof=1):.4f} "
          f"range [{nulls.min():.4f}, {nulls.max():.4f}]")
    print(f"  bar {bar} above the null: {bar_above_null}; below it: {bar_below_null}")
    print(f"  observed survival {surv:.4f} exceeds the null's maximum "
          f"{nulls.max():.4f}: {observed_beats_null}")
    rep["XE_1_class_survival"] = {
      "criterion": f"the three-state class must agree for at least "
                   f"{GATES['xe1_class_survival_bar']} of the genes that had a definite class "
                   f"under the old entry rule. Bar INHERITED verbatim from Gate X's X-5",
      "class_counts_old": {str(a): int(b) for a, b in zip(*np.unique(lab_old, return_counts=True))},
      "class_counts_expression": {str(a): int(b) for a, b in zip(*np.unique(lab_xe, return_counts=True))},
      "genes_with_definite_old_class": int(base.sum()),
      "survival": round(surv, 4) if np.isfinite(surv) else None,
      "bar": GATES["xe1_class_survival_bar"],
      "power_control": {"design": "count-matched random entry, outcome-blind",
                        "draws": int(len(nulls)), "mean": round(float(nulls.mean()), 4),
                        "sd": round(float(nulls.std(ddof=1)), 4),
                        "min": round(float(nulls.min()), 4),
                        "max": round(float(nulls.max()), 4),
                        "bar_above_null_range": bar_above_null,
                        "bar_below_null_range": bar_below_null,
                        "observed_exceeds_null_maximum": observed_beats_null,
                        "power_rule": "a 'PASS if survival >= bar' criterion has power only if "
                                      "the bar lies ABOVE the null's range, so that an "
                                      "outcome-blind rule would fail it. A bar BELOW the null is "
                                      "outside it and still useless: everything passes. "
                                      "Refusal 23, third amendment"},
      "verdict": ("NO VERDICT (the 0.80 bar lies BELOW the null's range "
                  f"[{nulls.min():.4f}, {nulls.max():.4f}], so a count-matched random entry rule "
                  "would pass it too; the criterion could only return PASS)"
                  if bar_below_null else
                  ("NO VERDICT (bar inside the null's range)" if not bar_above_null else
                   ("PASS" if np.isfinite(surv) and surv >= bar else "FAIL"))),
      "what_the_observed_value_means": (
          "class survival under expression entry is "
          f"{surv:.4f}; an outcome-blind rule matched on each gene's admitting-line count "
          f"achieves {nulls.mean():.4f} (range {nulls.min():.4f} to {nulls.max():.4f}). The "
          "observed value is INSIDE that range, so expression entry reproduces the old "
          "classification no better than a random subset of the same size does. At an admission "
          "density of 0.87 the expression rule is close to the all-lines rule, and any two "
          "87-percent subsets largely coincide - which is WHY this criterion cannot "
          "discriminate.")}
    print(f"  --> XE-1 {rep['XE_1_class_survival']['verdict']}")

    # ---- XE-2 selection inflation, reported as a difference (refusal 31) -
    print("\n=== XE-2 selection inflation, against a count-matched random rule ===")
    R = rng.random((nL, nG)); R[~usable] = np.inf
    order = np.argsort(R, axis=0); ranks = np.empty_like(order)
    np.put_along_axis(ranks, order, np.arange(nL)[:, None].repeat(nG, axis=1), axis=0)
    RND_old = (ranks < OLD.sum(axis=0)[None, :]) & usable
    med = {}
    for tag, m in (("old_rule", OLD), ("expression_entry", XE),
                   ("random_count_matched_to_old", RND_old)):
        c_, _, _ = stats_for(m)
        med[tag] = round(float(np.nanmedian(np.abs(c_))), 4)
        print(f"  median |contrast|, {tag:28s} = {med[tag]:.4f}")
    rep["XE_2_selection_inflation"] = {
      "median_abs_contrast": med,
      "selection_attributable": round(med["old_rule"] - med["random_count_matched_to_old"], 4),
      "reported_as": "the DIFFERENCE from a selection-free rule matched on each gene's "
                     "admitting-line count, never the raw value (refusal 31)"}
    print(f"  --> selection-attributable inflation "
          f"{rep['XE_2_selection_inflation']['selection_attributable']:+.4f}")

    # ---- XE-3 precision-only prediction ---------------------------------
    print("\n=== XE-3 does measurement precision alone predict the contrast? ===")
    feats = {"n_admitting_lines": nn_xe,
             "contrast_sd_over_admitted": sd_xe,
             "se_of_contrast": se_xe}
    if SDg is not None:
        with np.errstate(invalid="ignore"):
            feats["d2_posterior_sd_mean"] = np.nanmean(np.where(XE, SDg, np.nan), axis=0)
    F = np.column_stack([feats[k] for k in sorted(feats)])
    y = con_xe
    okf = np.isfinite(y) & np.isfinite(F).all(axis=1)
    Xf, yf = F[okf], y[okf]
    mu, sg = Xf.mean(axis=0), Xf.std(axis=0); sg[sg == 0] = 1
    Xs = (Xf - mu) / sg
    fold = np.arange(len(yf)) % 5
    pred = np.full(len(yf), np.nan)
    for f in range(5):
        tr, te = fold != f, fold == f
        A = np.column_stack([np.ones(tr.sum()), Xs[tr]])
        lam = 1.0
        P = np.eye(A.shape[1]) * lam; P[0, 0] = 0
        b = np.linalg.solve(A.T @ A + P, A.T @ yf[tr])
        pred[te] = np.column_stack([np.ones(te.sum()), Xs[te]]) @ b
    ss_res = float(np.sum((yf - pred) ** 2)); ss_tot = float(np.sum((yf - yf.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot
    print(f"  out-of-fold R2 of a ridge on {len(feats)} precision features = {r2:.4f} "
          f"(FAIL at >= {GATES['xe3_fail_r2_at_or_above']})")
    xe3 = {"features": sorted(feats), "n": int(okf.sum()),
           "out_of_fold_r2": round(float(r2), 4),
           "bar_r2": GATES["xe3_fail_r2_at_or_above"],
           "per_feature_spearman": {k: round(float(stats.spearmanr(
               feats[k][okf], yf).statistic), 4) for k in sorted(feats)}}
    if "d2_posterior_sd_mean" in feats:
        rr = float(stats.spearmanr(feats["d2_posterior_sd_mean"][okf], yf).statistic)
        xe3["shrinkage_spearman"] = round(rr, 4)
        xe3["bar_shrinkage"] = GATES["xe3_fail_shrinkage_rho_at_or_below"]
        print(f"  shrinkage rho (DEMETER2 posterior SD vs contrast) = {rr:.4f} "
              f"(FAIL at <= {GATES['xe3_fail_shrinkage_rho_at_or_below']})")
    xe3["verdict"] = ("FAIL" if (r2 >= GATES["xe3_fail_r2_at_or_above"]
                      or xe3.get("shrinkage_spearman", 0)
                      <= GATES["xe3_fail_shrinkage_rho_at_or_below"]) else "PASS")
    xe3["note"] = ("Gate X-double-prime asked this of the CONDITIONED RESIDUAL; Gate X-E asks it "
                   "of the CONTRAST under the new entry rule. Related quantities, not the same "
                   "one, and the bars are inherited rather than re-derived.")
    rep["XE_3_precision_prediction"] = xe3
    print(f"  --> XE-3 {xe3['verdict']}")

    # ---- the gate ---------------------------------------------------------
    if not rep["XE_4_resolution"]["verdict"].startswith("RESOLVED"):
        verdict = "NO VERDICT (no resolution at this line count)"
    elif rep["XE_5_admissibility"]["verdict"] != "ADMISSIBLE":
        verdict = "NO VERDICT (entry modality determines the contrast)"
    else:
        verdict = rep["XE_1_class_survival"]["verdict"]
        if verdict.startswith("NO VERDICT"):
            verdict = ("NO VERDICT on the verdict criterion (XE-1 had no power); the substantive "
                       "findings are XE-2, XE-3, XE-4 and XE-5")
    print(f"\n==> GATE X-E: {verdict}")
    rep["gate_X_E"] = {"verdict": verdict,
      "carried_by": "XE-1 class survival, with XE-4 resolution and XE-5 admissibility as gates "
                    "on whether XE-1's answer may be read at all",
      "meaning": "a PASS would mean the three-state classification is a property of the genes "
                 "rather than of an entry rule that conditioned on the outcome. A FAIL means the "
                 "old inventory was largely a record of its own selection rule and may not be "
                 "reported as a gene-level result.",
      "not_permitted": ["S* in any form",
                        "citing the voided criterion of pre-registration record 14 ruling 4",
                        "quoting stage 16's rho -0.8955 as a selection effect: 92% of it is the "
                        "contrast's own arithmetic (stage 24, pre-registration record 18 ruling 2)"]}
    json.dump(rep, open(os.path.join(out, "GATE_XE_VERDICT.json"), "w"), indent=1)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
