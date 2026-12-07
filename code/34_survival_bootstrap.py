#!/usr/bin/env python3
"""
Project 2, stage 34 - CONFIDENCE INTERVALS ON THE SURVIVAL ARMS, AND WHAT THE
RESAMPLING UNIT COSTS THEM.

WHY THIS STAGE EXISTS. Gate C-S reported thirteen point estimates of Harrell's
concordance against thirteen null bars and said, arm by arm, ABOVE or within
null. At 66 events in 523 patients that is the single most attackable statement
in the manuscript, and the legends file accompanying the manuscript has carried it as a
specified-but-unbuilt panel with the words "a reviewer will ask for one, and it is
the sharpest attack on the survival result". This stage builds it, and does not
choose which answer it gets.

WHAT IS COMPUTED. For each arm, the out-of-fold risk score of every patient is
recomputed exactly as Gate C-S computed it - same config, same folds, same
in-fold screening, scaling and ridge Cox - and then the concordance is
bootstrapped TWO ways over the same fixed score vector:

  patient-level   patients drawn with replacement. This is the resampling unit
                  every framework in the census uses.
  SITE-LEVEL      whole tissue source sites drawn with replacement, 35 of them,
                  the unit the cross-validation itself is grouped by. A patient
                  from a drawn site enters as many times as the site is drawn.

Reporting both is the point. Figure 3 measures what the resampling unit costs a
POINT ESTIMATE; this measures what it costs an INTERVAL, on an endpoint where the
interval is what a reviewer will reach for. If the two intervals differ, the
choice of unit is not a technicality in either place.

WHAT THIS IS NOT. The score vector is held fixed across bootstrap draws, so these
are intervals on the EVALUATION of a fitted model, not on the whole
fit-and-evaluate procedure. They therefore UNDERSTATE total uncertainty: a
bootstrap that refit inside every draw would be wider. That is declared here, in
the artifact and in the legend, and it matters for how the interval may be read -
an arm whose evaluation interval already contains its null bar cannot be rescued
by the wider interval, which is the direction that actually bears on the gate.

THE UNCOMFORTABLE OUTPUT, required by ARCHITECTURE step 3.2. For every arm the
artifact records whether its interval CONTAINS its own null bar. An arm that Gate
C-S called ABOVE and whose interval contains its bar is reported as such, in this
file, under that name.

Refusal 38: writes one tagged artifact, refuses to overwrite, records its own run
identity. Refusal 39: the draw count is 4000, and every draw's value is retained
so the interval can be recomputed rather than trusted.

Reads Project 1 matrices and the Xena clinical tables READ-ONLY. Writes only
inside Project_2.

Usage:  python3 code/34_survival_bootstrap.py --tag <name> [--draws 4000]
"""
from __future__ import annotations
import argparse, csv, gzip, json, os, sys, datetime, hashlib

# Threads pinned BEFORE numpy, for the reason recorded in code/32_protocol_cost.py:
# thread count changes reduction order in matrix products and moved a reported
# number in this programme once already. One thread is bit-reproducible on any
# machine with the same package versions, not only on one with the same core count.
THREADS = os.environ.get("SURVIVAL_BOOTSTRAP_THREADS", "1")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS
import numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
import warnings
warnings.filterwarnings("ignore")

import sys as _sys
_sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coxlib import cox_ridge_fit, cox_score_univariate, harrell_c, validate

CFG = {"variance_prefilter_per_modality": 5000, "features_per_modality_k": 10,
       "ridge_penalty": 1.0, "seed": 20261122}
XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")
STAGE_MAP = {"stage i": 1, "stage ia": 1, "stage ib": 1,
             "stage ii": 2, "stage iia": 2, "stage iib": 2,
             "stage iii": 3, "stage iiia": 3, "stage iiib": 3, "stage iiic": 3,
             "stage iv": 4, "stage x": None}

_ap = argparse.ArgumentParser(description=__doc__)
_ap.add_argument("--tag", required=True, help="run identity; names the artifact")
_ap.add_argument("--draws", type=int, default=4000)
_ap.add_argument("--alpha", type=float, default=0.05,
                 help="two-sided; 0.05 gives a 2.5/97.5 percentile interval")
ARGS = _ap.parse_args()


def chunked_top_variance(path, col_idx, k, chunk=40000):
    a = np.load(path, mmap_mode="r"); nR = a.shape[0]
    var = np.empty(nR)
    for s in range(0, nR, chunk):
        blk = np.asarray(a[s:s+chunk, :][:, col_idx], dtype=np.float32)
        var[s:s+blk.shape[0]] = np.nanvar(blk, axis=1)
    var[~np.isfinite(var)] = -1
    keep = np.argsort(-var)[:min(k, nR)]; keep.sort()
    return np.asarray(a[keep, :][:, col_idx], dtype=np.float32).T


def bootstrap_c(score, T, E, groups, draws, rng, alpha):
    """Percentile interval on Harrell's C over a FIXED score vector.

    groups is None for a patient-level bootstrap, or an integer group label per
    patient for a cluster bootstrap. A draw whose resampled set has fewer than one
    comparable pair gives an undefined C; such draws are COUNTED and excluded, and
    the count is reported rather than hidden, because at 66 events it is not
    guaranteed to be zero.
    """
    ok = np.isfinite(score)
    score, T, E = score[ok], T[ok], E[ok]
    g = None if groups is None else np.asarray(groups)[ok]
    vals = np.empty(draws); vals[:] = np.nan
    ev = np.empty(draws); ev[:] = np.nan
    if g is None:
        n = len(score)
        for b in range(draws):
            idx = rng.integers(0, n, n)
            ev[b] = E[idx].sum()
            try:
                v = harrell_c(score[idx], T[idx], E[idx])
            except Exception:
                v = float("nan")
            vals[b] = v
    else:
        uniq = np.unique(g)
        members = [np.flatnonzero(g == u) for u in uniq]
        m = len(uniq)
        for b in range(draws):
            pick = rng.integers(0, m, m)
            idx = np.concatenate([members[j] for j in pick])
            ev[b] = E[idx].sum()
            try:
                v = harrell_c(score[idx], T[idx], E[idx])
            except Exception:
                v = float("nan")
            vals[b] = v
    good = np.isfinite(vals)
    if good.sum() < draws * 0.5:
        return {"undefined_draws": int(draws - good.sum()), "draws": draws,
                "refused": "more than half the draws gave an undefined concordance; "
                           "no interval is reported from this"}
    q = np.percentile(vals[good], [100 * alpha / 2, 50, 100 * (1 - alpha / 2)])
    return {"draws": draws, "usable_draws": int(good.sum()),
            "undefined_draws": int(draws - good.sum()),
            "lo": round(float(q[0]), 4), "median": round(float(q[1]), 4),
            "hi": round(float(q[2]), 4),
            "sd": round(float(np.std(vals[good], ddof=1)), 4),
            "events_per_draw_mean": round(float(np.nanmean(ev)), 1),
            "events_per_draw_min": int(np.nanmin(ev)),
            "all_draws": [round(float(x), 6) for x in vals]}


def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    out = os.path.join(root, "results", "34_survival_bootstrap")
    os.makedirs(out, exist_ok=True)
    OUTFILE = os.path.join(out, f"SURVIVAL_BOOTSTRAP_{ARGS.tag}.json")
    if os.path.exists(OUTFILE):
        print(f"refusing: {OUTFILE} already exists. Outputs in this programme are "
              f"immutable; choose another --tag (refusal 38).", file=sys.stderr)
        return 3
    print(f"run tag {ARGS.tag}  draws {ARGS.draws}  alpha {ARGS.alpha}  "
          f"blas_threads {THREADS}")
    print(f"output {OUTFILE}\n")

    V = validate()
    if V.get("verdict") != "AGREES":
        print("refusing: estimators not validated", file=sys.stderr); return 4
    print(f"estimators validated: {V['verdict']}")

    # bars, read from the same nulls Gate C-S read them from; never typed here
    PWD = os.path.join(root, "results", "22c_gate_cs_power_corrected")
    PW = json.load(open(os.path.join(PWD, "GATE_CS_POWER.json")))
    FW = json.load(open(os.path.join(PWD, "GATE_CS_POWER_FIXED_WIDTH.json")))
    CC = json.load(open(os.path.join(PWD, "GATE_CS_POWER_CONCAT_FIXED.json")))["widths"]
    if PW.get("N3_instrument_validation", {}).get("verdict") != "AGREES":
        print("refusing: the null was not computed with a validated estimator",
              file=sys.stderr); return 4
    n1 = PW["N1_no_signal_null"]["widths"]; fw = FW["widths"]
    BARS = {"single_modality_screened": n1["single_modality"]["p99"],
            "concatenation_k10_p60": CC["concat_k10_p60"]["p99"],
            "concatenation_k2_p12": CC["concat_k2_p12"]["p99"],
            "two_fixed_covariates": fw["p2_fixed_no_screening"]["p99"],
            "one_fixed_covariate": fw["p1_fixed_no_screening"]["p99"]}

    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]
    fold = {r["patient"]: int(r["fold"]) for r in csv.DictReader(
        open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    ann = {r["patient"]: r for r in csv.DictReader(
        open(os.path.join(H, "sample_annotation.tsv")), delimiter="\t")}

    sp = os.path.join(XENA, "TCGA-BRCA.survival.tsv.gz")
    md5 = hashlib.md5(open(sp, "rb").read()).hexdigest()
    surv = {}
    for r in csv.DictReader(gzip.open(sp, "rt"), delimiter="\t"):
        p = r["_PATIENT"]
        try: tt, ee = float(r["OS.time"]), int(r["OS"])
        except (ValueError, TypeError): continue
        if p not in surv or tt > surv[p][0]: surv[p] = (tt, ee)
    keep = [i for i, p in enumerate(cohort) if p in surv and surv[p][0] > 0]
    pats = [cohort[i] for i in keep]
    T = np.array([surv[p][0] for p in pats], float)
    E = np.array([surv[p][1] for p in pats], float)
    F = np.array([fold[p] for p in pats]); n = len(pats)
    TSS = np.array([ann[p]["tss"] for p in pats])
    tss_u, tss_i = np.unique(TSS, return_inverse=True)
    print(f"cohort {n} evaluable; events {int(E.sum())}; "
          f"tissue source sites {len(tss_u)}")
    sizes = np.bincount(tss_i)
    print(f"  site sizes: min {sizes.min()} median {int(np.median(sizes))} "
          f"max {sizes.max()}")

    cp = os.path.join(XENA, "TCGA-BRCA.clinical.tsv.gz")
    cmd5 = hashlib.md5(open(cp, "rb").read()).hexdigest()
    clin = {}
    with gzip.open(cp, "rt", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pid = r.get("sample", "")[:12]
            st = STAGE_MAP.get(str(r.get("ajcc_pathologic_stage.diagnoses", "")).strip().lower())
            try: ag = float(r.get("age_at_earliest_diagnosis_in_years.diagnoses.xena_derived", ""))
            except (ValueError, TypeError): ag = None
            if pid and (st is not None or ag is not None):
                prev = clin.get(pid, (None, None))
                clin[pid] = (st if st is not None else prev[0],
                             ag if ag is not None else prev[1])
    CL = np.column_stack([
        np.array([clin.get(p, (np.nan, np.nan))[0] if clin.get(p, (None, None))[0] is not None
                  else np.nan for p in pats], float),
        np.array([clin.get(p, (np.nan, np.nan))[1] if clin.get(p, (None, None))[1] is not None
                  else np.nan for p in pats], float)])

    K = CFG["variance_prefilter_per_modality"]
    ck = {nm: np.array(imap["maps"][key]["cohort_column_indices"])[keep]
          for nm, key in (("expression", "expression_tumor"),
                          ("methylation", "methylation_tumor"),
                          ("cnv", "cnv_tumor_ploidy_log2"),
                          ("mutation", "mutation_tumor"))}
    MOD = {}
    for nm, fn in (("expression", "expression_tumor.npy"),
                   ("methylation", "methylation_tumor.npy"),
                   ("cnv", "cnv_tumor_ploidy_log2.npy"),
                   ("mutation", "mutation_tumor.npy")):
        MOD[nm] = chunked_top_variance(os.path.join(P1, fn), ck[nm], K)
    for nm, fn in (("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")):
        a = np.load(os.path.join(H, fn))[:, keep]
        v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
        sel = np.argsort(-v)[:min(K, a.shape[0])]; sel.sort()
        MOD[nm] = np.asarray(a[sel, :], dtype=np.float32).T
    META = np.column_stack([
        np.array([float(ann[p]["purity_absolute"]) if ann[p]["purity_absolute"] != "NA"
                  else np.nan for p in pats]),
        np.array([float(ann[p]["ploidy_absolute"]) if ann[p]["ploidy_absolute"] != "NA"
                  else np.nan for p in pats])])
    SINGLE = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]
    k = CFG["features_per_modality_k"]; LAM = CFG["ridge_penalty"]

    def impute_fold(Xtr, Xte):
        med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        return (np.where(np.isfinite(Xtr), Xtr, med),
                np.where(np.isfinite(Xte), Xte, med))

    def impute_global(X):
        med = np.nanmedian(X, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        return np.where(np.isfinite(X), X, med)

    def oof_scores(Xs, kk):
        """Identical to Gate C-S's pipeline, but returns the score vector."""
        oof = np.full(n, np.nan); nonconv = 0; nf = 0
        for f in sorted(set(F)):
            tr, te = F != f, F == f
            if E[tr].sum() < 2 or te.sum() == 0: continue
            parts_tr, parts_te = [], []
            for X in Xs:
                Atr, Ate = impute_fold(X[tr], X[te])
                if Atr.shape[1] > kk:
                    sc_ = cox_score_univariate(Atr, T[tr], E[tr])
                    idx = np.argsort(-sc_)[:kk]
                else:
                    idx = np.arange(Atr.shape[1])
                sc = StandardScaler().fit(Atr[:, idx])
                parts_tr.append(sc.transform(Atr[:, idx]))
                parts_te.append(sc.transform(Ate[:, idx]))
            A = np.hstack(parts_tr); B = np.hstack(parts_te)
            b, info = cox_ridge_fit(A, T[tr], E[tr], LAM, return_info=True)
            nf += 1; nonconv += 0 if info["converged"] else 1
            oof[te] = B @ b
        return oof, {"folds_fitted": nf, "non_converged": nonconv,
                     "patients_scored": int((~np.isnan(oof)).sum())}

    # ---- the arms, named as the figure names them -------------------------
    print("\nrecomputing out-of-fold risk scores, arm by arm")
    ARMS = []
    v, i = oof_scores([CL], 2)
    ARMS.append(("Clinical Stage And Age", "clinical", v, i,
                 BARS["two_fixed_covariates"]))
    v, i = oof_scores([CL[:, [1]]], 1)
    ARMS.append(("Age Alone", "clinical", v, i, BARS["one_fixed_covariate"]))
    v, i = oof_scores([CL[:, [0]]], 1)
    ARMS.append(("Stage Alone", "clinical", v, i, BARS["one_fixed_covariate"]))
    # The metadata model is purity and ploidy: TWO covariates with NO screening,
    # so by Gate C-S's own stated rule - each arm against the null of its own
    # covariate width and selection rule - its bar is the two-fixed-covariate
    # null, 0.6293, not the single-modality screened null. Gate C-S assigned it no
    # bar at all (B1 is outside the CS-2 omics set), and stage 33 then wrote the
    # screened bar and a covariate count of 10 into
    # results/source_data_programme/F3a_survival_arms.csv. Both are wrong. The verdict does
    # not move - 0.5446 is below either bar - but a panel that prints a null bar
    # prints the right one. See DECISION_LOG.md, the entry for stage 34.
    v, i = oof_scores([META], 2)
    ARMS.append(("Clinical Metadata Model", "clinical", v, i,
                 BARS["two_fixed_covariates"]))
    PRETTY = {"expression": "Transcriptome Alone", "methylation": "Methylation Alone",
              "cnv": "Copy Number Alone", "mutation": "Mutation Alone",
              "mirna": "miRNA Alone", "rppa": "Protein Array Alone"}
    for nm in SINGLE:
        v, i = oof_scores([MOD[nm]], k)
        ARMS.append((PRETTY[nm], "single", v, i, BARS["single_modality_screened"]))
    v, i = oof_scores([MOD[nm] for nm in SINGLE], k)
    ARMS.append(("All Six, 60 Variables", "integrated", v, i,
                 BARS["concatenation_k10_p60"]))
    v, i = oof_scores([MOD[nm] for nm in SINGLE], 2)
    ARMS.append(("All Six, 12 Variables", "integrated", v, i,
                 BARS["concatenation_k2_p12"]))
    cat = np.hstack([impute_global(MOD[nm]) for nm in SINGLE])
    cl2 = KMeans(n_clusters=2, n_init=10, random_state=CFG["seed"]).fit_predict(
        StandardScaler().fit_transform(cat)).astype(float)
    c0 = harrell_c(cl2, T, E)
    if c0 < 0.5: cl2 = -cl2          # orientation taken as max(c, 1-c), declared
    # Gate C-S's bar_for() sends B0 to the ONE-fixed-covariate null (0.5942): a
    # single whole-cohort cluster label scored directly, with no screening and no
    # fit. F3a carries 0.6243 instead. Same defect as the metadata row, same
    # direction, same unchanged verdict.
    ARMS.append(("Label-Free 2-Means", "label_free", cl2,
                 {"folds_fitted": 0, "non_converged": 0, "patients_scored": n},
                 BARS["one_fixed_covariate"]))

    # ---- bootstrap --------------------------------------------------------
    rows = {}
    for name, fam, score, info, bar in ARMS:
        point = harrell_c(score[np.isfinite(score)], T[np.isfinite(score)],
                          E[np.isfinite(score)])
        estimable = (info["non_converged"] == 0 and info["patients_scored"] == n)
        rng_p = np.random.default_rng(CFG["seed"])
        rng_s = np.random.default_rng(CFG["seed"] + 1)
        pat = bootstrap_c(score, T, E, None, ARGS.draws, rng_p, ARGS.alpha)
        sit = bootstrap_c(score, T, E, tss_i, ARGS.draws, rng_s, ARGS.alpha)
        rec = {"family": fam, "point_c": round(float(point), 4),
               "null_bar": bar, "bar_width_rule":
               "the p99 of the no-signal null computed at THIS arm's covariate "
               "width and selection rule",
               "estimable": bool(estimable),
               "folds_fitted": info["folds_fitted"],
               "non_converged": info["non_converged"],
               "patients_scored": info["patients_scored"],
               "patient_bootstrap": pat, "site_bootstrap": sit}
        for unit, bs in (("patient", pat), ("site", sit)):
            if "lo" in bs:
                rec[f"{unit}_interval_contains_its_null_bar"] = bool(
                    bs["lo"] <= bar <= bs["hi"])
                rec[f"{unit}_interval_width"] = round(bs["hi"] - bs["lo"], 4)
        if "lo" in pat and "lo" in sit:
            rec["width_cost_of_site_resampling"] = round(
                (sit["hi"] - sit["lo"]) - (pat["hi"] - pat["lo"]), 4)
        rows[name] = rec
        pl = f"[{pat['lo']:.4f}, {pat['hi']:.4f}]" if "lo" in pat else "refused"
        sl = f"[{sit['lo']:.4f}, {sit['hi']:.4f}]" if "lo" in sit else "refused"
        flag = ""
        if rec.get("site_interval_contains_its_null_bar"): flag = "  <- site interval CONTAINS its bar"
        print(f"  {name:26s} C {point:.4f}  bar {bar:.4f}  patient {pl}  "
              f"site {sl}{flag}")

    # ---- the summary that bears on the gate -------------------------------
    called_above = [nmm for nmm, r in rows.items()
                    if r["estimable"] and r["point_c"] > r["null_bar"]]
    fragile = [nmm for nmm in called_above
               if rows[nmm].get("site_interval_contains_its_null_bar")]
    fragile_pat = [nmm for nmm in called_above
                   if rows[nmm].get("patient_interval_contains_its_null_bar")]
    widths_p = [r["patient_interval_width"] for r in rows.values()
                if "patient_interval_width" in r]
    widths_s = [r["site_interval_width"] for r in rows.values()
                if "site_interval_width" in r]

    art = {
      "generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "stage": 34,
      "what": "percentile confidence intervals on every Gate C-S survival arm, "
              "bootstrapped over patients and over whole tissue source sites",
      "why": "Gate C-S reported thirteen point estimates against thirteen null "
             "bars at 66 events and no interval. the legends file recorded the "
             "missing interval as the sharpest attack on the survival result.",
      "run_tag": ARGS.tag, "draws": ARGS.draws, "alpha": ARGS.alpha,
      "blas_threads": int(THREADS), "config": CFG,
      "cohort_n": n, "events": int(E.sum()), "tissue_source_sites": len(tss_u),
      "site_size_min": int(sizes.min()), "site_size_max": int(sizes.max()),
      "sources": {"survival": {"path": sp, "md5": md5},
                  "clinical": {"path": cp, "md5": cmd5},
                  "note": "read-only; not acquired by this programme"},
      "resampling_units": {
        "patient": "patients drawn with replacement; the unit every framework in "
                   "the census uses",
        "site": "whole tissue source sites drawn with replacement, the unit the "
                "cross-validation is grouped by; a patient enters as many times "
                "as their site is drawn"},
      "what_this_is_not":
        "NOT an interval on the whole fit-and-evaluate procedure. The out-of-fold "
        "score vector is held fixed across draws, so these intervals cover "
        "variability in the EVALUATION only and are therefore NARROWER than a "
        "bootstrap that refit the model inside every draw. The direction matters: "
        "an arm whose interval already contains its null bar here would not be "
        "rescued by the wider interval.",
      "arms": rows,
      "summary": {
        "arms_called_above_their_bar_by_point_estimate": sorted(called_above),
        "of_those_whose_SITE_interval_contains_the_bar": sorted(fragile),
        "of_those_whose_PATIENT_interval_contains_the_bar": sorted(fragile_pat),
        "median_interval_width_patient_unit": round(float(np.median(widths_p)), 4)
            if widths_p else None,
        "median_interval_width_site_unit": round(float(np.median(widths_s)), 4)
            if widths_s else None,
        "reading":
          "An arm whose interval contains its own null bar is not shown to beat "
          "that null, whatever its point estimate did. This is reported arm by "
          "arm and is not summarised into a verdict here: Gate C-S is closed and "
          "stage 34 does not reopen it. What stage 34 supplies is the interval "
          "the gate did not have, and the measured difference between computing "
          "it over patients and over whole sites."},
      "reproducibility_note":
        "blas_threads is pinned because thread count changes reduction order in "
        "matrix products and moved a reported number in this programme once "
        "already. Every bootstrap draw's value is retained in all_draws so the "
        "interval can be recomputed rather than trusted (refusal 39).",
    }
    json.dump(art, open(OUTFILE, "w"), indent=2)
    print(f"\nwritten: {OUTFILE}")
    print(f"arms called above their bar: {len(called_above)}")
    print(f"  of those, site interval contains the bar:    {sorted(fragile)}")
    print(f"  of those, patient interval contains the bar: {sorted(fragile_pat)}")
    if widths_p and widths_s:
        print(f"median interval width: patient {np.median(widths_p):.4f}  "
              f"site {np.median(widths_s):.4f}")
    print("this run is NOT the reported one until its tag is written into "
          f"{os.path.join(out, 'REPORTED.txt')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
