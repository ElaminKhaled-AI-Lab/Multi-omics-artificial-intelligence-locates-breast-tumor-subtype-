#!/usr/bin/env python3
"""
Stage 30b - falsifier 3 under multiplicity. ADDITIVE to stage 30.

WHY. Stage 30 adjudicated each predictor against the random null's p95, one at a
time. Five predictors were tested, so the family-wise false-positive rate of that
rule is 1 - 0.95^5 = 22.6 %, and a bar that fires once in four families by chance
is not a bar. Refusal 23 requires the threshold to be able to fail; it also has to
be able to NOT fire.

Three things are computed here, all with the endpoint unchanged:
  1. an exact permutation p-value per predictor - the fraction of null draws whose
     |rho| is at least the observed |rho|;
  2. Benjamini-Hochberg adjusted p-values across the five real predictors (the
     random control is adjudicated separately, since it is the control, not a
     hypothesis);
  3. the Bonferroni-corrected null quantile, 1 - 0.05/5 = 0.99.

The verdict is re-stated under the corrected rule. If the baselines survive it,
falsifier 3 fires on a bar that could have failed. If they do not, the honest
answer is that nothing here is resolvable and the paper says so.
"""
import json, os, sys
import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "30_baseline_falsifier3")
V = json.load(open(os.path.join(OUT, "FALSIFIER3.json")))
SEED, DRAWS = 20261122, 200000      # 200k draws so a p-value near 0.01 is resolved
REAL = ["contrast_calibrated", "contrast_raw", "LOEUF", "pHaplo", "pTriplo"]

def bh(ps):
    p = np.asarray(ps, float); n = len(p); o = np.argsort(p)
    adj = np.empty(n); run = 1.0
    for i in range(n - 1, -1, -1):
        run = min(run, p[o[i]] * n / (i + 1)); adj[o[i]] = run
    return [round(float(x), 5) for x in adj]

ADD = {}
for setname, R in V["results"].items():
    hmr = np.array([p["hmr"] for p in
          json.load(open(os.path.join(ROOT, "results", "12_truth_check",
                    "TRUTH_CHECK.json")))["comparisons"][setname]["pairs"]], float)
    rng = np.random.default_rng(SEED + 7)
    null = np.abs([stats.spearmanr(rng.random(len(hmr)), hmr)[0] for _ in range(DRAWS)])
    null = null[np.isfinite(null)]
    q = {"p95": float(np.percentile(null, 95)), "p99": float(np.percentile(null, 99)),
         "bonferroni_q": float(np.percentile(null, 100 * (1 - 0.05 / len(REAL)))),
         "max": float(null.max()), "draws": int(len(null))}

    pv, names = [], []
    for k in REAL:
        a = R["scored"][k]["abs_spearman"]
        pv.append(float((null >= a).mean())); names.append(k)
    adj = bh(pv)
    rows = {}
    for k, p, a_ in zip(names, pv, adj):
        obs = R["scored"][k]["abs_spearman"]
        rows[k] = {"abs_spearman": obs, "perm_p": round(p, 5), "bh_p": a_,
                   "bh_significant_0.05": bool(a_ < 0.05),
                   "above_bonferroni_null_quantile": bool(obs > q["bonferroni_q"]),
                   "above_null_p99": bool(obs > q["p99"]),
                   "ci95_excludes_zero": bool(R["scored"][k]["ci95"] is not None and
                        (R["scored"][k]["ci95"][0] > 0 or R["scored"][k]["ci95"][1] < 0))}
    ctrl = R["scored"]["random_control"]["abs_spearman"]
    rows["random_control"] = {"abs_spearman": ctrl,
        "perm_p": round(float((null >= ctrl).mean()), 5),
        "note": "the control, adjudicated outside the BH family",
        "above_bonferroni_null_quantile": bool(ctrl > q["bonferroni_q"])}

    survivors = [k for k in REAL if rows[k]["bh_significant_0.05"]
                 and rows[k]["above_bonferroni_null_quantile"]]
    ADD[setname] = {"n_genes": R["n_genes"], "null_quantiles": {k: round(v, 4) for k, v in q.items()},
                    "per_predictor": rows, "survivors_under_correction": survivors,
                    "ours_survives": "contrast_calibrated" in survivors,
                    "baselines_surviving": [k for k in survivors if k in ("LOEUF", "pHaplo", "pTriplo")],
                    "detectable_abs_rho_at_80pc_power": R["detectable_abs_rho_at_80pc_power"]}
    print(f"\n=== {setname}  n={R['n_genes']} ===")
    print(f"  null |rho|: p95 {q['p95']:.4f}  p99 {q['p99']:.4f}  "
          f"Bonferroni q(5) {q['bonferroni_q']:.4f}  max {q['max']:.4f}  ({q['draws']} draws)")
    print(f"  {'predictor':22s} {'|rho|':>7s} {'perm p':>9s} {'BH p':>9s} {'>Bonf q':>8s} {'CI excl 0':>10s}")
    for k in REAL + ["random_control"]:
        r = rows[k]
        print(f"  {k:22s} {r['abs_spearman']:>7.4f} {r['perm_p']:>9.5f} "
              f"{str(r.get('bh_p','-')):>9s} {str(r['above_bonferroni_null_quantile']):>8s} "
              f"{str(r.get('ci95_excludes_zero','-')):>10s}")
    print(f"  survivors under correction: {survivors or 'NONE'}")

b_any = any(a["baselines_surviving"] for a in ADD.values())
o_any = any(a["ours_survives"] for a in ADD.values())
if b_any and not o_any:
    verdict = ("FALSIFIER 3 FIRES, AND IT SURVIVES CORRECTION FOR MULTIPLICITY. Published "
               "gene-level constraint and dosage-sensitivity scores predict the measured "
               "threshold where the two-point screen contrast does not. Paper 1 reports that "
               "there is no contribution on this endpoint and recommends the existing scores.")
elif b_any and o_any:
    verdict = "MIXED under correction - both ours and at least one baseline survive"
elif not b_any and not o_any:
    verdict = ("NOT RESOLVABLE under correction - nothing survives, so this is falsifier 2's "
               "outcome: a feasibility report on an underpowered endpoint.")
else:
    verdict = "ONLY OURS survives under correction"

V["AMENDMENT_stage30b_multiplicity"] = {
 "what_stage_30_reported": "per-predictor adjudication against the random null's p95, "
                           "one predictor at a time, with 5 predictors tested.",
 "status": "SUPERSEDED IN PART. Stage 30's per-predictor 'beats_random_null_p95' flags stand "
           "as descriptions of a one-at-a-time rule, but the VERDICT line of stage 30 is "
           "replaced by the corrected verdict below.",
 "why": "five predictors against a p95 bar gives a family-wise false-positive rate of "
        "1 - 0.95^5 = 22.6 %. A bar that fires once in four families by chance is not a bar.",
 "corrected_verdict": verdict, "ruling": "stage 30b, this file",
}
V["multiplicity_correction_stage30b"] = {"seed": SEED, "draws": DRAWS,
   "family": REAL, "method": "exact permutation p-value, Benjamini-Hochberg across the five "
   "real predictors, plus the Bonferroni-corrected null quantile 1 - 0.05/5",
   "results": ADD, "verdict": verdict}
json.dump(V, open(os.path.join(OUT, "FALSIFIER3.json"), "w"), indent=2)
print("\n" + "=" * 78); print("CORRECTED VERDICT:", verdict); print("=" * 78)
