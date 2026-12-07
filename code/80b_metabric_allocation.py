#!/usr/bin/env python3
"""
Project 2, stage 80b - THE ALLOCATION COMPARISON ON THE EXTERNAL COHORT.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md with
docs/STAGES_80_86_PREREG_AMENDMENT_1_2026-12-01.md, both written before any
model here was fitted.

THE QUESTION. Manuscript v7.0 claims that at a fixed total feature budget the
rule allocating that budget across layers changes a reported accuracy by more
than the accuracy's own noise floor. That claim was measured on one cohort of
528 patients with six layers. This stage tests it on 1,756 independent patients
with three layers, on a different platform, against a differently derived
label.

THE DECLARED BAR, quoted from the pre-registration:

  "The allocation-rule claim replicates if, at a fixed total budget, the
   maximum minus the minimum accuracy across the three allocation rules
   exceeds the noise floor of 0.0162 in at least three of the four budgets."

  "The concatenation deficit replicates if arm E or arm P is below arm T at
   the same total budget by more than 0.0162, at the budget where the TCGA
   deficit was measured (b = 3000)."

WHY THIS RUNS IN CHUNKS. One chunk must finish inside this workspace's
600-second foreground limit, and the whole job is about 2,500 seconds. Each
chunk writes its own part file and the reduce step refuses to judge until every
part is present, so a missing chunk cannot be mistaken for a completed run.

WHAT THIS STAGE CANNOT ESTABLISH. That three layers validate a six-layer
result; pre-registration refusal 63 forbids that wording. That any arm is preferable to
any other. That the TCGA numbers are reproduced - the platform, the gene space,
the label derivation and the population all differ.

Usage:
  python3 code/80b_metabric_allocation.py --chunk K --of N
  python3 code/80b_metabric_allocation.py --grouped          # the secondary partition
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import sys
import warnings

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

import numpy as np                                            # noqa: E402
from sklearn.feature_selection import f_classif               # noqa: E402
from sklearn.linear_model import LogisticRegression           # noqa: E402
from sklearn.metrics import accuracy_score, f1_score          # noqa: E402
from sklearn.preprocessing import StandardScaler              # noqa: E402

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "80_metabric_external")
CACHE = os.path.join(OUT, "cache")
PARTS = os.path.join(OUT, "parts")

LAYERS = ["expression", "cnv", "mutation"]
PRE = {
    "layers": LAYERS,
    "variance_prefilter_per_modality": 5000,
    "total_budgets": [500, 1000, 2000, 3000],
    "arms": {
        "T": "transcriptome alone at total budget b",
        "P": "pooled selection over the three-layer concatenation, total b",
        "E": "equal allocation, floor(b/3) per layer",
    },
    "n_draws_protocol_A": 20,
    "protocol_A_seed_base": 20261201,
    "n_folds": 5,
    "estimator": "L2 multinomial logistic, C=0.1, lbfgs, max_iter=20000, "
                 "tol=1e-6 (the configuration stage 32 used on the TCGA "
                 "five-class endpoint, unchanged)",
    "max_iter": 20000,
    "noise_floor": 0.0162,
    "blas_threads": THREADS,
}


def load():
    X = {nm: np.load(os.path.join(CACHE, nm + ".npy")) for nm in LAYERS}
    y = np.load(os.path.join(CACHE, "y5.npy")).astype(int)
    return X, y


def var_prefilter(X, rows, k):
    """Top-k columns by variance, measured ON THE TRAINING ROWS ONLY.

    The TCGA stages computed this filter once over the whole cohort, which
    manuscript v7.0 names as a limitation. Here it is inside the fold from the
    start, so this stage never incurs that limitation and stage 81 measures
    what it cost on the TCGA side.
    """
    if X.shape[1] <= k:
        return np.arange(X.shape[1])
    v = np.nanvar(X[rows], axis=0)
    v[~np.isfinite(v)] = -1.0
    sel = np.argsort(-v)[:k]
    sel.sort()
    return sel


def anova_top(X, y, k):
    if X.shape[1] <= k:
        return np.arange(X.shape[1])
    Xf = np.where(np.isfinite(X), X, 0.0)
    with np.errstate(all="ignore"):
        F, _ = f_classif(Xf, y)
    F[~np.isfinite(F)] = -1.0
    return np.argsort(-F)[:k]


def prep(a, b):
    """Median-impute from the TRAINING rows, then standardise on them."""
    med = np.nanmedian(a, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    A = np.where(np.isfinite(a), a, med)
    B = np.where(np.isfinite(b), b, med)
    sc = StandardScaler().fit(A)
    return sc.transform(A), sc.transform(B)


def one_arm(X, y, folds, arm, b):
    """Cross-validated accuracy of one allocation rule at one total budget."""
    pred = np.full(len(y), -1)
    n_sel = []
    for f in sorted(set(folds)):
        tr, te = folds != f, folds == f
        if te.sum() == 0 or len(set(y[tr])) < 2:
            continue
        if arm == "T":
            blocks = {"expression": X["expression"]}
            per = {"expression": b}
        elif arm == "E":
            blocks = {nm: X[nm] for nm in LAYERS}
            per = {nm: b // len(LAYERS) for nm in LAYERS}
        elif arm == "P":
            blocks = {nm: X[nm] for nm in LAYERS}
            per = None
        else:
            raise ValueError("unknown arm %r" % arm)

        pre = {nm: var_prefilter(blocks[nm], tr, PRE[
            "variance_prefilter_per_modality"]) for nm in blocks}

        if per is not None:
            Atr, Ate, tot = [], [], 0
            for nm in blocks:
                Xm = blocks[nm][:, pre[nm]]
                sel = anova_top(Xm[tr], y[tr], per[nm])
                a, c = prep(Xm[tr][:, sel], Xm[te][:, sel])
                Atr.append(a)
                Ate.append(c)
                tot += len(sel)
            A, B = np.hstack(Atr), np.hstack(Ate)
            n_sel.append(tot)
        else:
            # Pooled selection: one ranking over the concatenated prefiltered
            # space, so the allocation across layers is whatever the label
            # happens to favour. The per-layer share it chooses is recorded.
            cols, owner = [], []
            for nm in blocks:
                Xm = blocks[nm][:, pre[nm]]
                cols.append(Xm)
                owner += [nm] * Xm.shape[1]
            Xcat = np.hstack(cols)
            owner = np.array(owner)
            sel = anova_top(Xcat[tr], y[tr], b)
            A, B = prep(Xcat[tr][:, sel], Xcat[te][:, sel])
            n_sel.append(len(sel))
            share = {nm: int((owner[sel] == nm).sum()) for nm in blocks}
            one_arm.last_share = share
        m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                               max_iter=PRE["max_iter"], tol=1e-6,
                               random_state=0)
        m.fit(A, y[tr])
        pred[te] = m.predict(B)
    ok = pred >= 0
    out = {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
           "macro_f1": round(float(f1_score(y[ok], pred[ok],
                                            average="macro")), 4),
           "n_scored": int(ok.sum()),
           "n_features_selected_per_fold": n_sel}
    if arm == "P":
        out["pooled_share_last_fold"] = getattr(one_arm, "last_share", None)
    return out


def stratified_folds(y, rng, k):
    """Stratified k folds: each class dealt round-robin after a shuffle."""
    folds = np.empty(len(y), dtype=int)
    for c in sorted(set(y)):
        idx = np.where(y == c)[0]
        rng.shuffle(idx)
        folds[idx] = np.arange(len(idx)) % k
    return folds


def grouped_folds():
    """Five folds grouped by the METABRIC COHORT field, read at source."""
    store = ("/path/to/archive/raw/"
             "cbio_brca_metabric/data_clinical_patient.txt")
    cohort = [l.strip() for l in
              open(os.path.join(CACHE, "cohort.txt")).read().split("\n")
              if l.strip()]
    lines = open(store, "r", errors="replace").read().split("\n")
    hdr_i = next(i for i, ln in enumerate(lines[:10])
                 if ln.split("\t")[0].strip() == "PATIENT_ID")
    hdr = [c.strip() for c in lines[hdr_i].split("\t")]
    pi, ci = hdr.index("PATIENT_ID"), hdr.index("COHORT")
    grp = {}
    for ln in lines[hdr_i + 1:]:
        f = ln.split("\t")
        if len(f) > max(pi, ci) and f[pi].strip():
            grp[f[pi].strip()] = f[ci].strip()
    vals = sorted({grp.get(p, "") for p in cohort})
    code = {v: i for i, v in enumerate(vals)}
    folds = np.array([code[grp.get(p, "")] for p in cohort])
    return folds, {v: int((folds == code[v]).sum()) for v in vals}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chunk", type=int, default=None)
    ap.add_argument("--of", type=int, default=None)
    ap.add_argument("--grouped", action="store_true")
    a = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    X, y = load()

    if a.grouped:
        dest = os.path.join(PARTS, "PART_grouped.json")
        if os.path.exists(dest):
            print("refusing: %s exists; a correction is a new run" % dest,
                  file=sys.stderr)
            return 3
        folds, sizes = grouped_folds()
        res = {}
        for b in PRE["total_budgets"]:
            for arm in ("T", "P", "E"):
                res["b_%d|%s" % (b, arm)] = one_arm(X, y, folds, arm, b)
                print("  grouped b=%4d arm %s acc %.4f"
                      % (b, arm, res["b_%d|%s" % (b, arm)]["accuracy"]),
                      flush=True)
        json.dump({"partition": "grouped_by_COHORT", "fold_sizes": sizes,
                   "results": res, "code_sha256_16": CODE_SHA[:16]},
                  open(dest, "w"), indent=2)
        print("wrote %s" % dest)
        return 0

    if a.chunk is None or a.of is None:
        print("refusing: pass --chunk K --of N, or --grouped", file=sys.stderr)
        return 2
    jobs = [(d, b) for d in range(PRE["n_draws_protocol_A"])
            for b in PRE["total_budgets"]]
    mine = [j for i, j in enumerate(jobs) if i % a.of == (a.chunk - 1) % a.of]
    dest = os.path.join(PARTS, "PART_%d_of_%d.json" % (a.chunk, a.of))
    if os.path.exists(dest):
        print("refusing: %s exists; a correction is a new run" % dest,
              file=sys.stderr)
        return 3
    res = {}
    for d, b in mine:
        rng = np.random.default_rng(PRE["protocol_A_seed_base"] + d)
        folds = stratified_folds(y, rng, PRE["n_folds"])
        for arm in ("T", "P", "E"):
            k = "draw_%02d|b_%d|%s" % (d, b, arm)
            res[k] = one_arm(X, y, folds, arm, b)
            print("  %s acc %.4f" % (k, res[k]["accuracy"]), flush=True)
    json.dump({"chunk": a.chunk, "of": a.of, "n_jobs_in_chunk": len(mine),
               "jobs": [{"draw": d, "budget": b} for d, b in mine],
               "prereg_constants": PRE, "results": res,
               "code_sha256_16": CODE_SHA[:16],
               "generated_utc": datetime.datetime.now(
                   datetime.timezone.utc).isoformat(timespec="seconds")},
              open(dest, "w"), indent=2)
    print("wrote %s (%d jobs)" % (dest, len(mine)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
