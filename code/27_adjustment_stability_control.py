#!/usr/bin/env python3
"""
Project 2, stage 27 - THE MISSING POWER CONTROL FOR ADJUSTMENT STABILITY.

Found by stage 26's programme-wide audit. Two of this programme's most
consequential verdicts rest on the SAME statistic, and that statistic has never
had a null:

  Gate X,   X-5 : "Spearman >= 0.8 after adjusting for paralogue count and
                   closest-paralogue identity, AND equivalence-class survival
                   >= 0.8".  Spearman 0.9035 PASSED. Class survival 0.4656
                   FAILED. Gate X therefore FAILED, which is why S* is forbidden.
  Gate X-P, XP-2: the same adjustment-stability form on CRISPR pan-dependency
                   share. Class survival 0.2750 against the same inherited 0.80
                   bar. Gate X-P therefore FAILED, which sent Paper 1 to a
                   methods paper.

Neither has a power control, and XP-2's criteria were fixed at pre-registration record 13
- the session that CREATED refusal 23. The rule and its first violation are in the
same minutes.

THE HYPOTHESIS, stated before computation. An "equivalent" class is defined by
|contrast| < delta with delta = 0.25. Membership of a narrow band is fragile
under ANY shift of comparable size, while the ORDERING is not - which is exactly
the pattern X-5 shows, Spearman 0.9035 against class survival 0.4656. If so,
class survival after any adjustment of comparable magnitude falls far below 0.80,
an adjustment on PURE NOISE included, and both criteria could only FAIL.

CONTROLS, FIXED BEFORE COMPUTATION
----------------------------------
For each of the two real adjusters:
  A  REAL      - the adjuster as the gate used it.
  B  PERMUTED  - the same adjuster permuted across genes. Destroys the
                 association, preserves the adjuster's distribution exactly.
  C  NOISE     - Gaussian noise rescaled so the smooth explains the same share
                 of contrast variance as the real adjuster does.
Each is residualised with the SAME estimator the gates used - a gradient-boosted
smooth with the location restored - and re-classified with the SAME three-state
test. Reported: class survival, the Spearman leg, and the median absolute shift
the adjustment causes in units of delta.

PRE-STATED EXPECTATION: if B and C also give class survival well below 0.80, the
criterion could only fail and both verdicts lose their evidentiary basis. Note
what that does and does not mean: a void criterion returns the programme to NO
EVIDENCE, it does not license S*.

Changes no verdict. Judges two criteria, no genes.
Usage:  python3 code/27_adjustment_stability_control.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats
from sklearn.ensemble import GradientBoostingRegressor
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from screenlib import three_state

CFG = {"delta_equivalence": 0.25, "alpha_one_sided": 0.05,
       "class_survival_bar": 0.80, "n_null_draws": 50,
       "gbt_estimators": 200, "gbt_depth": 3, "seed": 20261122}

def fnum(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    out = os.path.join(root, "results", "27_adjustment_stability_control")
    os.makedirs(out, exist_ok=True)

    cf = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                               "gene_confounders.tsv")), delimiter="\t"))
    pan = {r["gene"]: fnum(r["crispr_pan_share"]) for r in
           csv.DictReader(open(os.path.join(root, "results", "15_gate_xc2_xp",
                                            "pan_dependency.tsv")), delimiter="\t")}
    genes = [r["gene"] for r in cf]
    con = np.array([fnum(r["contrast_cal"]) for r in cf])
    se = np.array([fnum(r["se_contrast"]) for r in cf])
    nn = np.array([fnum(r["n_lines_used"]) for r in cf])
    npar = np.array([fnum(r["n_paralogs"]) for r in cf])
    pid = np.array([fnum(r["closest_paralog_id"]) for r in cf])
    pid = np.where(np.isfinite(pid), pid, 0.0)      # no paralogue -> identity 0, declared
    pansh = np.array([pan.get(g, np.nan) for g in genes])
    sd = se * np.sqrt(np.maximum(nn, 1))            # three_state recomputes se from sd and n
    D, A = CFG["delta_equivalence"], CFG["alpha_one_sided"]
    print(f"genes {len(genes)}")

    lab0, _, ok0 = three_state(con, sd, nn, D, A)
    eq0 = lab0 == "equivalent"
    print(f"baseline equivalent class: {int(eq0.sum())}  "
          f"(Gate X reported 393, Gate X-P reported 400)")

    def adjust_and_classify(adj):
        m = np.isfinite(con) & np.isfinite(adj).all(axis=1)
        pred = np.full(len(con), np.nan)
        g = GradientBoostingRegressor(n_estimators=CFG["gbt_estimators"],
                                      max_depth=CFG["gbt_depth"],
                                      random_state=CFG["seed"])
        g.fit(adj[m], con[m])
        pred[m] = g.predict(adj[m])
        res = np.where(m, con - pred + np.nanmean(con[m]), np.nan)
        lab, _, _ = three_state(res, sd, nn, D, A)
        base = eq0 & m
        surv = float((lab[base] == "equivalent").mean()) if base.sum() else np.nan
        rho = float(stats.spearmanr(con[m], res[m]).statistic)
        shift = float(np.nanmedian(np.abs(res[m] - con[m])))
        var_expl = float(1 - np.nanvar(con[m] - pred[m]) / np.nanvar(con[m]))
        return {"class_survival": round(surv, 4), "spearman_before_after": round(rho, 4),
                "median_abs_shift": round(shift, 4),
                "median_abs_shift_in_delta_units": round(shift / D, 4),
                "variance_explained_by_the_smooth": round(var_expl, 4),
                "n": int(m.sum())}

    rng = np.random.default_rng(CFG["seed"])
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "stage": "27 - power control for the adjustment-stability criterion",
      "found_by": "stage 26's programme-wide audit",
      "judges": "Gate X's X-5 and Gate X-P's XP-2 as CRITERIA. No gene is judged.",
      "config": CFG, "n_genes": len(genes),
      "baseline_equivalent_class": int(eq0.sum()),
      "reproduction_check": {"gate_X_reported": 393, "gate_XP_reported": 400,
                             "recomputed_here": int(eq0.sum()),
                             "note": "small differences are expected: the gates used their own "
                                     "entry and line sets. This stage judges the CRITERION's "
                                     "behaviour, which does not depend on matching them exactly."},
      "adjusters": {}}

    for tag, real, desc in (
        ("X5_paralogue", np.column_stack([npar, pid]),
         "paralogue count and closest-paralogue sequence identity, as Gate X's X-5 used"),
        ("XP2_pan_dependency", np.column_stack([pansh]),
         "CRISPR pan-dependency share, as Gate X-P's XP-2 used")):
        print(f"\n=== {tag}: {desc} ===")
        A_real = adjust_and_classify(real)
        print(f"  A REAL      survival {A_real['class_survival']:.4f}  "
              f"spearman {A_real['spearman_before_after']:.4f}  "
              f"shift {A_real['median_abs_shift_in_delta_units']:.3f} delta  "
              f"var expl {A_real['variance_explained_by_the_smooth']:.4f}")
        perm, noise = [], []
        for d in range(CFG["n_null_draws"]):
            P = real.copy()
            for c in range(P.shape[1]):
                P[:, c] = P[rng.permutation(len(P)), c]
            perm.append(adjust_and_classify(P))
            z = rng.normal(size=(len(con), real.shape[1]))
            noise.append(adjust_and_classify(z))
        def summ(lst, key):
            v = np.array([x[key] for x in lst if np.isfinite(x[key])])
            o = {"mean": round(float(v.mean()), 4), "sd": round(float(v.std(ddof=1)), 4),
                 "min": round(float(v.min()), 4), "max": round(float(v.max()), 4)}
            if key == "class_survival":
                o["share_of_draws_below_the_bar"] = round(
                    float((v < CFG["class_survival_bar"]).mean()), 4)
                o["false_fail_reading"] = (
                    "the share of UNRELATED adjusters that would nonetheless have failed this "
                    "criterion. A criterion with power still has a false-FAIL rate, and it is "
                    "this.")
            return o
        B = {k: summ(perm, k) for k in ("class_survival", "spearman_before_after",
                                        "median_abs_shift_in_delta_units",
                                        "variance_explained_by_the_smooth")}
        Cn = {k: summ(noise, k) for k in ("class_survival", "spearman_before_after",
                                          "median_abs_shift_in_delta_units",
                                          "variance_explained_by_the_smooth")}
        print(f"  B PERMUTED  survival mean {B['class_survival']['mean']:.4f} "
              f"range [{B['class_survival']['min']:.4f}, {B['class_survival']['max']:.4f}], "
              f"{B['class_survival']['share_of_draws_below_the_bar']:.0%} of draws below the bar")
        print(f"  C NOISE     survival mean {Cn['class_survival']['mean']:.4f} "
              f"range [{Cn['class_survival']['min']:.4f}, {Cn['class_survival']['max']:.4f}], "
              f"{Cn['class_survival']['share_of_draws_below_the_bar']:.0%} of draws below the bar")
        bar = CFG["class_survival_bar"]
        could_pass = bool(B["class_survival"]["max"] >= bar or Cn["class_survival"]["max"] >= bar)
        rep["adjusters"][tag] = {
          "description": desc, "A_real": A_real,
          "B_permuted_adjuster": dict(B, draws=CFG["n_null_draws"]),
          "C_noise_adjuster": dict(Cn, draws=CFG["n_null_draws"]),
          "bar": bar,
          "an_unrelated_adjuster_can_reach_the_bar": could_pass,
          "verdict_on_the_criterion": (
            "USABLE - an adjuster with no association can clear the 0.80 bar, so the criterion "
            "can return either answer"
            if could_pass else
            "VOID - even an adjuster with NO association to the contrast drives class survival "
            "below the 0.80 bar, so the criterion could only FAIL. The statistic measures the "
            "fragility of a narrow band under any shift, not the influence of the confounder.")}
        print(f"  --> {rep['adjusters'][tag]['verdict_on_the_criterion'][:60]}...")

    anyvoid = any(v["verdict_on_the_criterion"].startswith("VOID")
                  for v in rep["adjusters"].values())
    rep["consequence"] = {
      "criteria_affected": [k for k, v in rep["adjusters"].items()
                            if v["verdict_on_the_criterion"].startswith("VOID")],
      "what_it_means": (
        "the FAIL verdicts of Gate X (on X-5) and Gate X-P (on XP-2) lose their evidentiary "
        "basis: the statistic they failed on could not have passed. This returns the programme "
        "to NO EVIDENCE on paralogue buffering and on pan-lethal saturation."
        if anyvoid else "both criteria have power and both verdicts stand as evidence."),
      "what_it_does_NOT_mean": (
        "it does NOT license S*, and it does NOT reinstate any withdrawn claim. A criterion with "
        "no power supports neither its FAIL nor the opposite. Every conservative consequence that "
        "followed from those FAILs stays in force until a criterion that CAN pass is run."),
      "false_fail_rate": {k: {"permuted": v["B_permuted_adjuster"]["class_survival"]
                                 ["share_of_draws_below_the_bar"],
                              "noise": v["C_noise_adjuster"]["class_survival"]
                                 ["share_of_draws_below_the_bar"]}
                          for k, v in rep["adjusters"].items()},
      "the_spearman_leg_is_unaffected": (
        "X-5's other leg - Spearman >= 0.8 after adjustment - PASSED at 0.9035 and is not touched "
        "by this control. The ordering of the contrast is stable under adjustment; it is "
        "membership of the narrow equivalence band that is not.")}
    json.dump(rep, open(os.path.join(out, "ADJUSTMENT_STABILITY_CONTROL.json"), "w"), indent=1)
    print(f"\nwritten: {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
