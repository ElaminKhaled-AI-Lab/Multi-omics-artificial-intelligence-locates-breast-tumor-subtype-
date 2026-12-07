#!/usr/bin/env python3
"""
Project 2, stage 24 - POWER CONTROL FOR GATE X-E'S OWN STATED CRITERION,
run before Gate X-E is built.

Pre-registration record 14, ruling 4, specified Gate X-E and wrote one criterion into
it: re-run the entry-route association, "which must collapse toward zero."

Refusal 23 forbids fixing a criterion without a named transformation that would
make it fail, run as a control in the same script. This stage asks that question
of ruling 4's criterion BEFORE anything is built on it, because the criterion
looks arithmetically forced:

    the contrast is calibrated CRISPR minus calibrated RNAi; a line where CRISPR
    calls a dependency and RNAi does not has, BY DEFINITION, a negative
    contribution. So the share of a gene's admitted lines that are CRISPR-only
    must correlate negatively with its contrast FOR ANY ENTRY RULE WHATEVER -
    including an entry rule that cannot see either screen.

If that is so, "the association must collapse toward zero" can only FAIL, it is
the seventh ill-specified criterion in this programme, and Gate X-E must be built
on something else.

CONTROLS, FIXED BEFORE COMPUTATION
----------------------------------
R1  ORIGINAL entry: a gene-line pair enters if EITHER screen calls a dependency
    at the calibrated -0.5 threshold. Reproduces stage 16, which also checks the
    loader extracted into code/screenlib.py did not change behaviour.
R2  RANDOM entry, density-matched: each usable pair enters independently with
    probability equal to R1's overall admission density. Cannot see either
    screen.
R3  RANDOM entry, per-gene count-matched: each gene admits exactly as MANY lines
    as under R1, drawn uniformly from its usable lines. Cannot see either screen,
    and removes the admitting-line count as an explanation.
R4  ALL-USABLE entry: every usable pair enters. The widest outcome-blind rule
    there is, and the limiting case of an expression rule that admitted
    everything.

PRE-STATED EXPECTATION: if the association is strongly negative under R2, R3 and
R4, ruling 4's criterion is void. The quantity that WOULD distinguish selection
from arithmetic is the DIFFERENCE between R1 and the count-matched R3, and this
stage reports it.

Changes no verdict. Measures only, and judges a criterion rather than a gene.
Reads acquired screen data READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/24_xe_criterion_control.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from screenlib import load_screens, calibrate, contrast_over, route_shares

CFG = {"entry_dep_threshold": -0.5, "sep_min": 0.20, "n_random_draws": 200,
       "seed": 20261122}

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    out = os.path.join(root, "results", "24_xe_criterion_control")
    os.makedirs(out, exist_ok=True)

    S = load_screens(root)
    print(f"shared lines {S['n_lines']}, CRISPR gene columns {len(S['gi'])}")
    ent = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                "gene_confounders.tsv")), delimiter="\t"))
    genes = [r["gene"] for r in ent if r["gene"] in S["gi"]]
    C = calibrate(S, genes, CFG["sep_min"])
    cc, rc, usable = C["cc"], C["rc"], C["usable"]
    print(f"genes {len(genes)}, lines passing the anchor guard {C['lines_kept']}")

    depC = usable & (cc <= CFG["entry_dep_threshold"])
    depR = usable & (rc <= CFG["entry_dep_threshold"])
    R1 = depC | depR
    density = float(R1.sum() / usable.sum())
    print(f"R1 admission density among usable pairs: {density:.4f}")

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "stage": "24 - power control for Gate X-E's stated criterion",
           "judges": "ruling 4's criterion, not any gene",
           "criterion_under_test": "pre-registration record 14 ruling 4: 're-run the entry-route "
                                   "association, which must collapse toward zero'",
           "config": CFG, "n_genes": len(genes), "lines_shared": S["n_lines"],
           "lines_passing_anchor_guard": C["lines_kept"],
           "r1_admission_density": round(density, 4),
           "changes_no_verdict": True}

    def assoc(mask, label):
        con, nd = contrast_over(mask, cc, rc)
        oc, orr, bo = route_shares(mask, depC, depR)
        ok = np.isfinite(con) & np.isfinite(oc) & np.isfinite(orr)
        if ok.sum() < 50:
            return {"entry_rule": label, "n": int(ok.sum()), "note": "too few genes"}
        r = {"entry_rule": label, "n": int(ok.sum()),
             "median_admitting_lines": float(np.median(nd[ok])),
             "spearman_contrast_vs_CRISPR_only_share":
                 round(float(stats.spearmanr(con[ok], oc[ok]).statistic), 4),
             "spearman_contrast_vs_RNAi_only_share":
                 round(float(stats.spearmanr(con[ok], orr[ok]).statistic), 4),
             "spearman_contrast_vs_both_share":
                 round(float(stats.spearmanr(con[ok], bo[ok]).statistic), 4),
             "median_contrast": round(float(np.median(con[ok])), 4),
             "iqr_contrast": [round(float(np.quantile(con[ok], 0.25)), 4),
                              round(float(np.quantile(con[ok], 0.75)), 4)]}
        return r

    # ---- R1 original -----------------------------------------------------
    print("\n=== R1  ORIGINAL entry: either screen calls a dependency ===")
    r1 = assoc(R1, "R1 original: either screen calls a dependency")
    print(f"  rho(contrast, CRISPR-only share) = "
          f"{r1['spearman_contrast_vs_CRISPR_only_share']}   "
          f"(stage 16 published -0.8955)")
    print(f"  rho(contrast, RNAi-only share)   = "
          f"{r1['spearman_contrast_vs_RNAi_only_share']}   (stage 16 published 0.6551)")
    rep["R1_original"] = r1
    rep["loader_extraction_check"] = {
        "stage16_published_crispr_only": -0.8955, "stage16_published_rnai_only": 0.6551,
        "this_run_crispr_only": r1["spearman_contrast_vs_CRISPR_only_share"],
        "this_run_rnai_only": r1["spearman_contrast_vs_RNAi_only_share"],
        "reproduces": bool(abs(r1["spearman_contrast_vs_CRISPR_only_share"] - (-0.8955)) < 0.01
                           and abs(r1["spearman_contrast_vs_RNAi_only_share"] - 0.6551) < 0.01),
        "note": "code/screenlib.py was extracted from stage 16's loader; this is the check that "
                "the extraction did not change behaviour (refusal 30)"}

    # ---- R4 all usable ---------------------------------------------------
    print("\n=== R4  ALL-USABLE entry: every usable pair enters ===")
    r4 = assoc(usable, "R4 all usable pairs, outcome-blind")
    print(f"  rho(contrast, CRISPR-only share) = "
          f"{r4['spearman_contrast_vs_CRISPR_only_share']}")
    rep["R4_all_usable"] = r4

    # ---- R2 / R3 random --------------------------------------------------
    rng = np.random.default_rng(CFG["seed"])
    for tag, label in (("R2_random_density_matched",
                        "R2 random, density-matched, cannot see either screen"),
                       ("R3_random_count_matched",
                        "R3 random, per-gene count-matched, cannot see either screen")):
        print(f"\n=== {tag} , {CFG['n_random_draws']} draws ===")
        oc_r, or_r = [], []
        nd1 = R1.sum(axis=0)
        for d in range(CFG["n_random_draws"]):
            if tag.startswith("R2"):
                M = usable & (rng.random(usable.shape) < density)
            else:
                M = np.zeros_like(usable)
                for j in range(usable.shape[1]):
                    rows = np.flatnonzero(usable[:, j])
                    kk = min(int(nd1[j]), len(rows))
                    if kk > 0:
                        M[rng.choice(rows, size=kk, replace=False), j] = True
            a = assoc(M, label)
            if "note" in a:
                continue
            oc_r.append(a["spearman_contrast_vs_CRISPR_only_share"])
            or_r.append(a["spearman_contrast_vs_RNAi_only_share"])
            if (d + 1) % 50 == 0:
                print(f"  {d+1}/{CFG['n_random_draws']}")
        oc_r = np.array(oc_r); or_r = np.array(or_r)
        rep[tag] = {"entry_rule": label, "draws": int(len(oc_r)),
                    "crispr_only": {"mean": round(float(oc_r.mean()), 4),
                                    "sd": round(float(oc_r.std(ddof=1)), 4),
                                    "min": round(float(oc_r.min()), 4),
                                    "max": round(float(oc_r.max()), 4)},
                    "rnai_only": {"mean": round(float(or_r.mean()), 4),
                                  "sd": round(float(or_r.std(ddof=1)), 4),
                                  "min": round(float(or_r.min()), 4),
                                  "max": round(float(or_r.max()), 4)}}
        print(f"  rho(contrast, CRISPR-only share): mean {rep[tag]['crispr_only']['mean']} "
              f"sd {rep[tag]['crispr_only']['sd']} "
              f"range [{rep[tag]['crispr_only']['min']}, {rep[tag]['crispr_only']['max']}]")

    # ---- the verdict on the CRITERION ------------------------------------
    forced = all(rep[t]["crispr_only"]["max"] < -0.30
                 for t in ("R2_random_density_matched", "R3_random_count_matched"))
    rep["verdict_on_the_criterion"] = {
        "criterion_can_collapse_toward_zero_under_an_outcome_blind_rule": not forced,
        "verdict": ("VOID - the association is arithmetically forced by the contrast's own "
                    "definition and cannot collapse, so the criterion could only FAIL"
                    if forced else
                    "USABLE - an outcome-blind entry rule does drive the association toward zero, "
                    "so the criterion can return either answer"),
        "selection_component": {
            "definition": "R1 minus the count-matched random R3: the part of the association that "
                          "is attributable to selecting on the outcome rather than to the "
                          "contrast's definition",
            "r1": rep["R1_original"]["spearman_contrast_vs_CRISPR_only_share"],
            "r3_mean": rep["R3_random_count_matched"]["crispr_only"]["mean"],
            "difference": round(rep["R1_original"]["spearman_contrast_vs_CRISPR_only_share"]
                                - rep["R3_random_count_matched"]["crispr_only"]["mean"], 4)}}
    print(f"\n==> criterion verdict: {rep['verdict_on_the_criterion']['verdict']}")
    print(f"    selection component (R1 - R3) = "
          f"{rep['verdict_on_the_criterion']['selection_component']['difference']}")
    json.dump(rep, open(os.path.join(out, "XE_CRITERION_CONTROL.json"), "w"), indent=1)
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
