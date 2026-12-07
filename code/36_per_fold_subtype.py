#!/usr/bin/env python3
"""
Project 2, stage 36 - PER-FOLD subtype discrimination, for the saturation panel.

WHY THIS STAGE EXISTS. The figure specification asks for rainclouds behind the
subtype saturation band, so that a reader sees the spread behind each arm's
single number rather than a dot. Gate C does not produce a spread: it POOLS the
out-of-fold predictions across all five held-out sites and scores one AUROC on
the pooled vector. That is the right primary statistic - it uses every patient
once - but it is a single number, and no amount of replotting turns it into a
distribution.

WHAT THIS STAGE ADDS, AND WHAT IT REFUSES TO IMPLY.
It scores each held-out site SEPARATELY, giving five values per arm, and it
keeps the pooled value beside them. **The pooled AUROC is not the mean of the
per-fold AUROCs and this stage never presents it as one.** They are different
statistics: the pooled value scores one ranking over 528 patients, each per-fold
value scores a ranking over roughly a hundred, and a rank statistic does not
decompose over a partition of the data. The artifact prints both and states the
difference; a figure built from this must draw the pooled value as its own mark,
labelled as the reported statistic, and the per-fold values as the spread of a
different measurement.

THE GATE THAT MAKES IT TRUSTWORTHY. Reproducing a pipeline is how a figure comes
to disagree with the paper. So this stage recomputes each arm's POOLED value by
the same route and **refuses to write anything unless every arm reproduces stage
20's published number to four decimals**. If the replication has drifted - a
different prefilter, a different fold vector, a different label - the stage stops
instead of emitting a plausible per-fold spread for a pipeline that is no longer
Gate C's.

WHY THE DEGENERATE BASELINE IS ABSENT. B0 is concatenate, impute, 2-means on all
528 patients at once. It has no training fold and no held-out fold, so it has no
per-fold value. Nine arms are scored here, not ten, and the artifact says so
rather than leaving a reader to wonder which one is missing.

WHY A RAINCLOUD IS THE WRONG DEVICE FOR THE RESULT. Five values per arm. The
house standard is that fewer than about twenty values per group are all plotted
as points; a density curve estimated from five points is decoration, and a box
plot on five is barely better. The panel built from this artifact should be a
per-fold scatter with the pooled mark, not a raincloud, and the specification
entry is annotated accordingly.

Outputs, under results/36_per_fold/:
    PER_FOLD_SUBTYPE.json   per-fold and pooled AUROC per arm, with fold sizes
    PER_FOLD.md             the readable report

Usage:  python3 code/36_per_fold_subtype.py
        Run it as a TRACKED background command, never with nohup (see stage 32's
        docstring for what that cost once).
"""
from __future__ import annotations
import csv, datetime, gzip, importlib.util, json, os, sys

# BLAS threads before numpy, for the reason stage 32 records: thread count changes
# reduction order in matrix products and has moved a predicted label.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
import warnings
from sklearn.exceptions import ConvergenceWarning

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    sys.exit("refusing: PROJECT2_ROOT marker absent")

# Reuse stage 20's own constants and loader rather than retyping them: a
# reimplementation that drifts is exactly what the reproduction gate below exists
# to catch, and the cheapest way not to drift is not to reimplement.
_spec = importlib.util.spec_from_file_location(
    "gc20", os.path.join(ROOT, "code", "20_gate_c_amended.py"))
gc20 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gc20)
GATES = gc20.GATES
chunked_top_variance = gc20.chunked_top_variance

H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))
OUT = os.path.join(ROOT, "results", "36_per_fold")
GCJ = os.path.join(ROOT, "results", "20_gate_c_amended", "GATE_C_VERDICT.json")

if not os.path.exists(GCJ):
    sys.exit(f"refusing: {GCJ} absent; there is nothing to reproduce against")
GC = json.load(open(GCJ))
PUBLISHED = GC["gate_C_E1"]["baselines"]
_e1 = GC.get("endpoints", {}).get("E1", {})
if (_e1.get("positives"), _e1.get("evaluable")) != (88, 528):
    sys.exit(f"refusing: stage 20 reports {_e1.get('positives')} positives of "
             f"{_e1.get('evaluable')}; the verified PanCanAtlas era is 88 of 528")
os.makedirs(OUT, exist_ok=True)

print("=== stage 36  per-fold subtype discrimination ===\n", flush=True)

imap = json.load(open(os.path.join(H, "project1_index_map.json")))
cohort = imap["cohort_order"]; n = len(cohort)
ann = {r["patient"]: r for r in csv.DictReader(
    open(os.path.join(H, "sample_annotation.tsv")), delimiter="\t")}
fold = {r["patient"]: int(r["fold"]) for r in csv.DictReader(
    open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
folds = np.array([fold[p] for p in cohort])
print(f"cohort {n} patients, {len(set(folds))} site-grouped folds", flush=True)

K = GATES["variance_prefilter_per_modality"]
MOD = {}
for name, fn, key in [("expression", "expression_tumor.npy", "expression_tumor"),
                      ("methylation", "methylation_tumor.npy", "methylation_tumor"),
                      ("cnv", "cnv_tumor_ploidy_log2.npy", "cnv_tumor_ploidy_log2"),
                      ("mutation", "mutation_tumor.npy", "mutation_tumor")]:
    ci = np.array(imap["maps"][key]["cohort_column_indices"])
    X, _ = chunked_top_variance(os.path.join(P1, fn), ci, K)
    MOD[name] = X; print(f"  {name:12s} {X.shape}", flush=True)
for name, fn in [("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")]:
    a = np.load(os.path.join(H, fn))
    v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
    keep = np.argsort(-v)[:min(K, a.shape[0])]; keep.sort()
    MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
    print(f"  {name:12s} {MOD[name].shape}", flush=True)
MOD["metadata"] = np.column_stack([
    np.array([float(ann[p]["purity_absolute"]) if ann[p]["purity_absolute"] != "NA"
              else np.nan for p in cohort]),
    np.array([float(ann[p]["ploidy_absolute"]) if ann[p]["ploidy_absolute"] != "NA"
              else np.nan for p in cohort])]).astype(np.float32)

# the label, read exactly as stage 20 reads it
PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype",
                   "TCGASubtype.20170308.tsv.gz")
_ref = {}
for _r in csv.DictReader(gzip.open(PCA, "rt", errors="replace"), delimiter="\t"):
    _s = _r.get("Subtype_Selected", "")
    if _s.startswith("BRCA.") and _r["sampleID"][13:15] == "01":
        _ref[_r["sampleID"][:12]] = "BRCA_" + _s.split(".", 1)[1]
pam = np.array([_ref.get(p, "NO_CALL") for p in cohort])
y = np.where(pam == "BRCA_Basal", 1, 0).astype(float)
y[pam == "NO_CALL"] = np.nan
print(f"E1 basal-like {int(np.nansum(y))} positives of {int((~np.isnan(y)).sum())}",
      flush=True)
if (int(np.nansum(y)), int((~np.isnan(y)).sum())) != (88, 528):
    sys.exit("refusing: the label assembled here is not 88 of 528")


def prep(Xtr, Xte):
    med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
    A = np.where(np.isfinite(Xtr), Xtr, med); B = np.where(np.isfinite(Xte), Xte, med)
    sc = StandardScaler().fit(A)
    return sc.transform(A), sc.transform(B)


def uni_top(X, yy, k):
    a, b = X[yy == 1], X[yy == 0]
    ma, mb = np.nanmean(a, axis=0), np.nanmean(b, axis=0)
    sa, sb = np.nanstd(a, axis=0), np.nanstd(b, axis=0)
    d = np.abs(ma - mb) / np.sqrt(sa**2 / max(len(a), 1) + sb**2 / max(len(b), 1) + 1e-12)
    d[~np.isfinite(d)] = -1
    return np.argsort(-d)[:min(k, X.shape[1])]


def run_cv_both(mods, yv, model, kfeat):
    """Return (pooled_auroc, per_fold list). Identical fitting to stage 20's
    run_cv; the only addition is scoring each held-out fold on its own."""
    m = ~np.isnan(yv); yy = yv[m]; ff = folds[m]
    oof = np.full(len(yy), np.nan)
    per = []
    for f in sorted(set(ff)):
        tr, te = ff != f, ff == f
        if len(set(yy[tr])) < 2 or te.sum() == 0:
            per.append({"fold": int(f), "n_held_out": int(te.sum()), "auroc": None,
                        "why_none": "fold not evaluable: one class in training, or empty"})
            continue
        parts_tr, parts_te = [], []
        for nm in mods:
            Xm = mods[nm][m]
            sel = (uni_top(Xm[tr], yy[tr], kfeat) if Xm.shape[1] > kfeat
                   else np.arange(Xm.shape[1]))
            A, B = prep(Xm[tr][:, sel], Xm[te][:, sel])
            parts_tr.append(A); parts_te.append(B)
        A = np.hstack(parts_tr); B = np.hstack(parts_te)
        mdl = model(0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always", ConvergenceWarning)
            mdl.fit(A, yy[tr])
            nwarn = sum(1 for x in w if issubclass(x.category, ConvergenceWarning))
        p = mdl.predict_proba(B)[:, 1]
        oof[te] = p
        fa = (float(roc_auc_score(yy[te], p)) if len(set(yy[te])) == 2 else None)
        per.append({"fold": int(f), "n_held_out": int(te.sum()),
                    "n_positive_held_out": int(yy[te].sum()),
                    "auroc": None if fa is None else round(fa, 4),
                    "convergence_warnings": int(nwarn),
                    "why_none": None if fa is not None else
                    "only one class among the held-out patients, so AUROC is undefined"})
    ok = ~np.isnan(oof)
    pooled = (float(roc_auc_score(yy[ok], oof[ok]))
              if len(set(yy[ok])) == 2 else float("nan"))
    return round(pooled, 4), per


def ENET(seed):
    return LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=0.1, solver="saga",
                              max_iter=3000, tol=1e-3, random_state=seed)


def GBT(seed):
    return GradientBoostingClassifier(random_state=seed, n_estimators=150, max_depth=3)


SINGLE = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]
KF = GATES["univariate_top_per_modality"]
ALL = {nm: MOD[nm] for nm in SINGLE}

ARMS = [("B1_metadata_only", {"metadata": MOD["metadata"]}, ENET,
         "Clinical Metadata Only (Purity, Ploidy)")]
for nm in SINGLE:
    ARMS.append((f"B2_single_{nm}", {nm: MOD[nm]}, ENET, nm))
ARMS += [("B3_concat_elasticnet", ALL, ENET, "All Six, Penalized Linear"),
         ("B4_concat_gbt", ALL, GBT, "All Six, Gradient Boosting")]

print(f"\nscoring {len(ARMS)} arms per fold; B0 (concatenate, impute, 2-means) is "
      "absent because it has no folds\n", flush=True)

rows, mismatch = [], []
for key, mods, model, pretty in ARMS:
    pooled, per = run_cv_both(mods, y, model, KF)
    pub = PUBLISHED.get(key)
    vals = [p["auroc"] for p in per if p["auroc"] is not None]
    agree = (pub is not None and abs(pooled - float(pub)) < 1e-4)
    if not agree:
        mismatch.append((key, pooled, pub))
    mean_of_folds = round(float(np.mean(vals)), 4) if vals else None
    rows.append({
        "arm": key, "label": pretty,
        "pooled_auroc_recomputed": pooled,
        "pooled_auroc_published_stage20": pub,
        "reproduces_stage20": agree,
        "per_fold": per,
        "n_folds_scored": len(vals),
        "fold_min": round(min(vals), 4) if vals else None,
        "fold_max": round(max(vals), 4) if vals else None,
        "fold_spread": round(max(vals) - min(vals), 4) if vals else None,
        "mean_of_per_fold_auroc": mean_of_folds,
        "pooled_minus_mean_of_folds": (None if mean_of_folds is None
                                       else round(pooled - mean_of_folds, 4)),
    })
    print(f"  {key:26s} pooled {pooled:.4f} (stage 20 {pub})  "
          f"folds {['%.4f' % v for v in vals]}  "
          f"{'OK' if agree else 'MISMATCH'}", flush=True)

if mismatch:
    print("\nREFUSING TO WRITE. The replication does not reproduce stage 20:", file=sys.stderr)
    for k, got, pub in mismatch:
        print(f"  {k}: recomputed {got}, published {pub}", file=sys.stderr)
    sys.exit("a per-fold spread for a pipeline that is no longer Gate C's would be "
             "a figure that disagrees with the paper; nothing is written")

rep = {
    "stage": 36,
    "generated": datetime.datetime.now().isoformat(timespec="seconds"),
    "what": "per-fold AUROC for each Gate C E1 arm, beside the pooled value",
    "why": ("the saturation panel asks for the spread behind each arm's single "
            "number; Gate C pools out-of-fold predictions and reports one AUROC, "
            "which is one number and cannot be replotted into a distribution"),
    "label_source": "results/02_acquire/pancan_subtype/TCGASubtype.20170308.tsv.gz",
    "n_labelled": int((pam != "NO_CALL").sum()),
    "n_basal_like": int((pam == "BRCA_Basal").sum()),
    "blas_threads": 1,
    "reproduction_gate": {
        "criterion": "every arm's recomputed pooled AUROC must equal stage 20's to 4 dp",
        "verdict": "PASS",
        "arms_checked": len(ARMS),
        "note": ("this stage refuses to write if any arm disagrees, because a "
                 "reproduction that has drifted produces a plausible spread for the "
                 "wrong pipeline"),
    },
    "THE_POOLED_VALUE_IS_NOT_THE_MEAN_OF_THE_FOLDS": (
        "A rank statistic does not decompose over a partition. The pooled AUROC "
        "scores one ranking over all evaluable patients; each per-fold AUROC scores "
        "a ranking within one held-out site. The field pooled_minus_mean_of_folds "
        "is reported so the gap is visible rather than assumed away, and a figure "
        "built from this must draw the pooled value as its own mark, labelled as the "
        "reported statistic, never as the centre of the per-fold points."),
    "why_B0_is_absent": (
        "B0, concatenate-impute-2-means, clusters all 528 patients at once. It has "
        "no training fold and no held-out fold, so it has no per-fold value. Nine "
        "arms are scored here, not ten."),
    "why_not_a_raincloud": (
        "Five values per arm. A density curve estimated from five points is "
        "decoration and a box plot on five is barely better; the house standard "
        "plots every point below about twenty per group. The panel should be a "
        "per-fold scatter with the pooled mark, not a raincloud."),
    "arms": rows,
}
jp = os.path.join(OUT, "PER_FOLD_SUBTYPE.json")
json.dump(rep, open(jp, "w"), indent=1)

with open(os.path.join(OUT, "PER_FOLD.md"), "w") as fh:
    w = fh.write
    w("# Stage 36 - per-fold subtype discrimination\n\n")
    w(f"Generated {rep['generated']}. Label: verified PanCanAtlas, "
      f"{rep['n_basal_like']} basal-like of {rep['n_labelled']}.\n\n")
    w("Reproduction gate: **every one of the "
      f"{len(ARMS)} arms** reproduces stage 20's pooled AUROC to four decimals.\n\n")
    w("| Arm | Pooled (stage 20) | Folds scored | Min | Max | Spread | Mean of folds | Pooled - mean |\n")
    w("|---|---:|---:|---:|---:|---:|---:|---:|\n")
    for r in rows:
        w(f"| {r['label']} | {r['pooled_auroc_recomputed']:.4f} | {r['n_folds_scored']} | "
          f"{r['fold_min']} | {r['fold_max']} | {r['fold_spread']} | "
          f"{r['mean_of_per_fold_auroc']} | {r['pooled_minus_mean_of_folds']} |\n")
    w(f"\n> {rep['THE_POOLED_VALUE_IS_NOT_THE_MEAN_OF_THE_FOLDS']}\n")
    w(f"\n> {rep['why_B0_is_absent']}\n")
    w(f"\n> {rep['why_not_a_raincloud']}\n")

print(f"\nwritten: {jp}")
