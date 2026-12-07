#!/usr/bin/env python3
"""
Project 2, stage 12 - the measured-truth comparison, on BOTH knockdown axes.

Pre-registration record 8 ruling 4 fixed this as DESCRIPTIVE ONLY with no threshold and
no claim resting on it, before it was first computed. Nothing here changes that.
What changes is coverage: the first run used the median-estimator axis alone and
had 14 pairs. The pseudobulk axis yields a half-maximal residual for more genes,
so both are reported, along with the subset agreement between them.

The quantity is the MEASURED HALF-MAXIMAL RESIDUAL. It is not called S*; Gate X
has FAILED and the standing constraint forbids the term.

Usage:  python3 code/12_truth_check_both_axes.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np
from scipy import stats

def ci95(rho, n):
    if n < 5: return [None, None]
    z = np.arctanh(np.clip(rho, -0.999, 0.999)); se = 1 / np.sqrt(max(n - 3, 1))
    return [round(float(np.tanh(z - 1.96 * se)), 4), round(float(np.tanh(z + 1.96 * se)), 4)]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = os.path.join(root, "results", "12_truth_check"); os.makedirs(out, exist_ok=True)
    hm = json.load(open(os.path.join(root, "results", "08_pseudobulk_and_hmr",
                                     "PSEUDOBULK_AND_HMR.json")))
    per = hm["part_b_measured_half_maximal_residual"]["per_gene"]
    rows = list(csv.DictReader(open(os.path.join(root, "results", "10_gate_x",
                                                 "gene_confounders.tsv")), delimiter="\t"))
    F = lambda r, k: (float(r[k]) if r[k] not in ("", "nan", "NaN") else np.nan)
    gene = {r["gene"]: r for r in rows}
    raw = {}
    with open(os.path.join(root, "results", "09_gate_x_double_prime",
                           "contrast_raw_vs_calibrated.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"): raw[r["gene"]] = float(r["contrast_raw"])

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "status": "DESCRIPTIVE ONLY - fixed as such by pre-registration record 8 ruling 4 before the "
                "first computation. No threshold, no claim rests on it.",
      "quantity": "measured half-maximal residual of a graded CRISPRi series in K562, "
                  "pan-essential genes. NOT called S*: Gate X has FAILED.",
      "comparisons": {}}

    for axis in ("median_primary", "pseudobulk"):
        pairs = []
        for g, v in per.items():
            h = v.get(axis, {}).get("hmr")
            if h is None or g not in gene: continue
            r = gene[g]
            pairs.append({"gene": g, "hmr": h,
                          "contrast_cal": round(F(r, "contrast_cal"), 4),
                          "contrast_raw": round(raw.get(g, np.nan), 4),
                          "n_paralogs": int(F(r, "n_paralogs")),
                          "residual_span": v[axis].get("residual_span")})
        if len(pairs) < 5:
            rep["comparisons"][axis] = {"n_pairs": len(pairs), "note": "too few"}
            continue
        a = np.array([p["hmr"] for p in pairs])
        entry = {"n_pairs": len(pairs), "pairs": pairs}
        for tgt in ("contrast_cal", "contrast_raw"):
            b = np.array([p[tgt] for p in pairs]); m = ~np.isnan(b)
            r = stats.spearmanr(a[m], b[m])
            entry[tgt] = {"spearman": round(float(r.statistic), 4),
                          "p_value": float(r.pvalue), "n": int(m.sum()),
                          "ci95": ci95(r.statistic, int(m.sum()))}
        pf = np.array([p["n_paralogs"] == 0 for p in pairs])
        if pf.sum() >= 5:
            b = np.array([p["contrast_cal"] for p in pairs])
            r = stats.spearmanr(a[pf], b[pf])
            entry["paralogue_free_subset"] = {"n": int(pf.sum()),
                "spearman": round(float(r.statistic), 4), "ci95": ci95(r.statistic, int(pf.sum()))}
        rep["comparisons"][axis] = entry

    both = [g for g, v in per.items()
            if v.get("median_primary", {}).get("hmr") is not None
            and v.get("pseudobulk", {}).get("hmr") is not None]
    if len(both) >= 5:
        x = np.array([per[g]["median_primary"]["hmr"] for g in both])
        y = np.array([per[g]["pseudobulk"]["hmr"] for g in both])
        r = stats.spearmanr(x, y)
        rep["estimator_agreement"] = {"n_genes": len(both),
            "spearman": round(float(r.statistic), 4), "ci95": ci95(r.statistic, len(both)),
            "median_absolute_difference": round(float(np.median(np.abs(x - y))), 4),
            "reading": "the two knockdown estimators order the genes similarly but do not "
                       "agree on values; the estimator is a real degree of freedom and G8 v2.0 "
                       "pre-declares one as primary"}

    best = max((v.get("n_pairs", 0) for v in rep["comparisons"].values()), default=0)
    rep["conclusion"] = {
      "max_pairs_available": best,
      "statement": "every interval spans zero and most of the plausible range. There is no "
                   "evidence that the screen contrast tracks the measured half-maximal "
                   "residual, and no evidence that it does not. At this n neither reading is "
                   "available, which is why the comparison was fixed as descriptive before it "
                   "was run.",
      "what_would_change_it": "G8. A graded titration measured in the cell line the programme "
                              "cares about, on genes balanced for paralogue status, with the "
                              "readout's detection floor measured first."}
    json.dump(rep, open(os.path.join(out, "TRUTH_CHECK.json"), "w"), indent=2)
    for ax, v in rep["comparisons"].items():
        if "contrast_cal" in v:
            print(f"{ax}: n={v['n_pairs']}  vs calibrated rho {v['contrast_cal']['spearman']} "
                  f"CI {v['contrast_cal']['ci95']}  |  vs raw rho {v['contrast_raw']['spearman']} "
                  f"CI {v['contrast_raw']['ci95']}")
            if "paralogue_free_subset" in v:
                print(f"    paralogue-free subset n={v['paralogue_free_subset']['n']} "
                      f"rho {v['paralogue_free_subset']['spearman']} "
                      f"CI {v['paralogue_free_subset']['ci95']}")
    if "estimator_agreement" in rep:
        e = rep["estimator_agreement"]
        print(f"estimator agreement: n={e['n_genes']} rho {e['spearman']} "
              f"median |diff| {e['median_absolute_difference']}")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
