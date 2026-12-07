#!/usr/bin/env python3
"""
Stage 30 - Paper 1's falsifier 3, which had never been run.

WHY THIS EXISTS. `PROGRAMME/PAPER_1.md` fixes three falsification criteria. The
third reads: "LOEUF or pHaplo/pTriplo predicts the threshold as well as anything
we build - then there is no contribution and the paper reports that." Both
baselines were acquired on 2026-11-21 (results/02_acquire/baselines_dosage,
md5-verified) and both were used in Gate X-prime and Gate X-double-prime as
covariates ON THE CONTRAST. Neither was ever scored AGAINST THE MEASURED
THRESHOLD. The objectives trace run on 2026-11-22 found stage 12's truth check
contains no LOEUF and no pHaplo/pTriplo entry at all.

A stated falsifier that was never executed is not a falsifier. Drafting the paper
without it would present a falsifiable design as having survived a test it never
took - and would be, exactly, a ninth criterion that could only return one answer.

THE DESIGN, fixed before the run.

  Endpoint: the measured half-maximal residual (HMR) of the graded CRISPRi series,
  from stage 12 / stage 08. DESCRIPTIVE ONLY, per pre-registration record 8 ruling 4; it is not
  called S* because Gate X has FAILED.

  Predictors, scored identically: the calibrated screen contrast (ours), the raw
  contrast, LOEUF, pHaplo, pTriplo, and - as the falsifying control refusal 23
  requires - a uniform random predictor.

  B30-1  Does any predictor beat the random null?  A predictor whose |rho| sits
         inside the random null's central 95 % predicts NOTHING at this n, and
         that applies to OUR contrast exactly as it does to the baselines.
  B30-2  Does a baseline do as well as the contrast?  Reported as the paired
         difference in |rho| with a bootstrap interval, NOT as two separate
         significance tests, because at n = 14-20 two non-significant results are
         not a comparison (refusal 32's arithmetic).
  B30-3  What is resolvable here at all?  The |rho| detectable at 80 % power at
         each n, computed before reading any result, so a null is not mistaken
         for an absence of effect.

Both gene sets from stage 12 are scored: median_primary (n = 14) and pseudobulk
(n = 20). Paper 1's design text says 25 genes; the public deposit yields 20 at
most, and that discrepancy is reported rather than rounded over.
"""
import gzip, json, os, sys
import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)
OUT = os.path.join(ROOT, "results", "30_baseline_falsifier3")
os.makedirs(OUT, exist_ok=True)
B = os.path.join(ROOT, "results", "02_acquire", "baselines_dosage")
SEED = 20261122
DRAWS = 10000

# ------------------------------------------------------------------ baselines
loeuf = {}
with gzip.open(os.path.join(B, "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"), "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    gi, li = hdr.index("gene"), hdr.index("oe_lof_upper")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) <= li:
            continue
        g, v = p[gi], p[li]
        if g and v not in ("", "NA"):
            try:
                loeuf.setdefault(g, float(v))   # first record per symbol, no overwrite
            except ValueError:
                pass
ph, pt = {}, {}
with gzip.open(os.path.join(B, "Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz"), "rt") as f:
    f.readline()
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3:
            try:
                ph[p[0]] = float(p[1]); pt[p[0]] = float(p[2])
            except ValueError:
                pass
print(f"baselines loaded: LOEUF {len(loeuf)} genes, pHaplo/pTriplo {len(ph)} genes")

TC = json.load(open(os.path.join(ROOT, "results", "12_truth_check", "TRUTH_CHECK.json")))

def spear(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 4:
        return None, None, int(m.sum())
    r, p = stats.spearmanr(x[m], y[m])
    return float(r), float(p), int(m.sum())

def boot_ci(x, y, draws=DRAWS, seed=SEED):
    """Bootstrap over GENES. Returns the percentile interval of Spearman rho."""
    rng = np.random.default_rng(seed)
    m = np.isfinite(x) & np.isfinite(y)
    xx, yy = x[m], y[m]
    n = len(xx)
    if n < 4:
        return None
    out = []
    for _ in range(draws):
        i = rng.integers(0, n, n)
        if len(set(xx[i])) < 3 or len(set(yy[i])) < 3:
            continue
        out.append(stats.spearmanr(xx[i], yy[i])[0])
    out = np.array([v for v in out if np.isfinite(v)])
    return [round(float(np.percentile(out, 2.5)), 4),
            round(float(np.percentile(out, 97.5)), 4)] if len(out) else None

def detectable_rho(n, power=0.80, alpha=0.05):
    """Smallest |rho| detectable at the stated power, via the Fisher z
    approximation for Spearman (variance 1.06/(n-3)). Computed BEFORE any result
    is read, so that a null is not reported as an absence of effect."""
    if n < 6:
        return None
    za, zb = stats.norm.ppf(1 - alpha / 2), stats.norm.ppf(power)
    z = (za + zb) * np.sqrt(1.06 / (n - 3))
    return round(float(np.tanh(z)), 4)

RESULTS = {}
for setname in ("median_primary", "pseudobulk"):
    pairs = TC["comparisons"][setname]["pairs"]
    genes = [p["gene"] for p in pairs]
    hmr = np.array([p["hmr"] for p in pairs], float)
    preds = {
        "contrast_calibrated": np.array([p["contrast_cal"] for p in pairs], float),
        "contrast_raw":        np.array([p["contrast_raw"] for p in pairs], float),
        "LOEUF":               np.array([loeuf.get(g, np.nan) for g in genes], float),
        "pHaplo":              np.array([ph.get(g, np.nan) for g in genes], float),
        "pTriplo":             np.array([pt.get(g, np.nan) for g in genes], float),
    }
    rng = np.random.default_rng(SEED)
    preds["random_control"] = rng.random(len(genes))

    cov = {k: int(np.isfinite(v).sum()) for k, v in preds.items()}
    scored = {}
    for k, v in preds.items():
        r, p, n = spear(v, hmr)
        scored[k] = {"spearman": None if r is None else round(r, 4),
                     "abs_spearman": None if r is None else round(abs(r), 4),
                     "p_value": None if p is None else round(p, 4),
                     "n_scored": n, "ci95": boot_ci(v, hmr),
                     "coverage": f"{cov[k]} of {len(genes)} genes carry this predictor"}

    # ---- B30-1 the random null, |rho| at this n with the endpoint UNCHANGED
    rng2 = np.random.default_rng(SEED + 1)
    null = []
    for _ in range(DRAWS):
        null.append(abs(stats.spearmanr(rng2.random(len(hmr)), hmr)[0]))
    null = np.array([v for v in null if np.isfinite(v)])
    nullq = {"mean": round(float(null.mean()), 4), "p95": round(float(np.percentile(null, 95)), 4),
             "p97_5": round(float(np.percentile(null, 97.5)), 4),
             "max": round(float(null.max()), 4), "draws": int(len(null))}
    for k in scored:
        a = scored[k]["abs_spearman"]
        scored[k]["beats_random_null_p95"] = bool(a is not None and a > nullq["p95"])

    # ---- B30-2 paired difference against OUR contrast, on the shared genes
    ours = preds["contrast_calibrated"]
    paired = {}
    rngb = np.random.default_rng(SEED + 2)
    for k, v in preds.items():
        if k == "contrast_calibrated":
            continue
        m = np.isfinite(v) & np.isfinite(ours) & np.isfinite(hmr)
        if m.sum() < 5:
            paired[k] = {"n_shared": int(m.sum()), "note": "too few shared genes to compare"}
            continue
        a, b, h = ours[m], v[m], hmr[m]
        d = abs(stats.spearmanr(a, h)[0]) - abs(stats.spearmanr(b, h)[0])
        ds = []
        for _ in range(DRAWS):
            i = rngb.integers(0, m.sum(), m.sum())
            if len(set(h[i])) < 3:
                continue
            try:
                ds.append(abs(stats.spearmanr(a[i], h[i])[0]) - abs(stats.spearmanr(b[i], h[i])[0]))
            except Exception:
                pass
        ds = np.array([x for x in ds if np.isfinite(x)])
        paired[k] = {"n_shared": int(m.sum()),
                     "delta_abs_rho_ours_minus_theirs": round(float(d), 4),
                     "ci95": [round(float(np.percentile(ds, 2.5)), 4),
                              round(float(np.percentile(ds, 97.5)), 4)] if len(ds) else None,
                     "interval_excludes_zero": bool(len(ds) and
                        (np.percentile(ds, 2.5) > 0 or np.percentile(ds, 97.5) < 0))}

    RESULTS[setname] = {"n_genes": len(genes), "genes": genes, "scored": scored,
                        "random_null_abs_rho": nullq, "paired_vs_our_contrast": paired,
                        "detectable_abs_rho_at_80pc_power": detectable_rho(len(genes))}

# ------------------------------------------------------------------ verdict
any_beats = {s: [k for k, v in R["scored"].items()
                 if v.get("beats_random_null_p95") and k != "random_control"]
             for s, R in RESULTS.items()}
baseline_names = ["LOEUF", "pHaplo", "pTriplo"]
baseline_beats = {s: [k for k in any_beats[s] if k in baseline_names] for s in RESULTS}
ours_beats = {s: ("contrast_calibrated" in any_beats[s]) for s in RESULTS}
any_paired = {s: [k for k, v in R["paired_vs_our_contrast"].items()
                  if v.get("interval_excludes_zero")] for s, R in RESULTS.items()}

if any(baseline_beats.values()) and not any(ours_beats.values()):
    verdict = "FALSIFIER 3 FIRES - a published baseline predicts the measured threshold where our contrast does not"
elif any(ours_beats.values()) and not any(baseline_beats.values()):
    verdict = "FALSIFIER 3 DOES NOT FIRE - our contrast beats the random null where no baseline does"
elif not any(ours_beats.values()) and not any(baseline_beats.values()):
    verdict = ("FALSIFIER 3 IS NOT RESOLVABLE AT THIS n - NEITHER our contrast NOR any "
               "published baseline is distinguishable from a random predictor. This is "
               "falsifier 2's outcome, not falsifier 3's: the paper is a feasibility "
               "report on this endpoint.")
else:
    verdict = "MIXED - see the per-set table; both our contrast and at least one baseline clear the null"

V = {"stage": 30, "what": "Paper 1 falsifier 3, the baseline comparison that had never been run",
     "endpoint": TC["quantity"], "endpoint_status": TC["status"],
     "seed": SEED, "bootstrap_draws": DRAWS,
     "baselines": {"LOEUF": "gnomAD v2.1.1 oe_lof_upper, Karczewski 2020, DOI 10.1038/s41586-020-2308-7",
                   "pHaplo/pTriplo": "Collins 2022, DOI 10.1016/j.cell.2022.06.036, AUTOSOMAL ONLY - "
                                     "a gene without a score is uncovered, not unconstrained"},
     "results": RESULTS, "verdict": verdict,
     "beats_random_null": any_beats, "paired_intervals_excluding_zero": any_paired,
     "discrepancy_with_paper_design": ("PAPER_1.md's design text says 25 pan-essential genes. "
        "The public deposit yields 20 at most (pseudobulk) and 14 for the primary estimator. "
        "Reported, not rounded over."),
     "refusal_23_control": ("the uniform random predictor, scored identically on the same "
        "endpoint. Any predictor inside the random null's p95 predicts nothing at this n, OURS "
        "INCLUDED - the control can and does fire against us.")}
json.dump(V, open(os.path.join(OUT, "FALSIFIER3.json"), "w"), indent=2)

for s, R in RESULTS.items():
    print(f"\n=== {s}  n={R['n_genes']} genes ===")
    print(f"  random null |rho|: mean {R['random_null_abs_rho']['mean']}  "
          f"p95 {R['random_null_abs_rho']['p95']}  max {R['random_null_abs_rho']['max']}")
    print(f"  |rho| detectable at 80% power, n={R['n_genes']}: "
          f"{R['detectable_abs_rho_at_80pc_power']}")
    print(f"  {'predictor':22s} {'rho':>8s} {'|rho|':>7s} {'n':>4s} {'ci95':>20s}  beats null p95")
    for k, v in R["scored"].items():
        print(f"  {k:22s} {str(v['spearman']):>8s} {str(v['abs_spearman']):>7s} "
              f"{v['n_scored']:>4d} {str(v['ci95']):>20s}  {v['beats_random_null_p95']}")
    print("  paired, |rho| ours minus theirs:")
    for k, v in R["paired_vs_our_contrast"].items():
        if "delta_abs_rho_ours_minus_theirs" in v:
            print(f"    vs {k:20s} delta {v['delta_abs_rho_ours_minus_theirs']:>8.4f}  "
                  f"ci {v['ci95']}  excludes 0: {v['interval_excludes_zero']}")
        else:
            print(f"    vs {k:20s} {v['note']}")
print("\n" + "=" * 76)
print("VERDICT:", verdict)
print("=" * 76)
print(f"written: {OUT}/FALSIFIER3.json")
