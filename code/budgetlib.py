#!/usr/bin/env python3
"""
Shared machinery for the budget-allocation stages on the frozen TCGA cohort.

WHY THIS MODULE EXISTS. Stages 81 and 82 both need the stage 32 / 55 / 56
pipeline with ONE part changed. If each stage reimplemented the pipeline, a
difference between its result and the number on record could come from the
change under test or from the reimplementation, and nothing would say which.
Here the pipeline is written once and the thing under test is a FLAG, so the
only difference between the two conditions is the flag.

The pipeline, in the order stage 32 applies it:
  1. per-layer variance prefilter to K columns   <- the position of this step
                                                    is what stage 81 tests
  2. per-layer or pooled ANOVA-F selection to the budget
  3. median imputation and standardisation, fitted on the training rows
  4. L2 multinomial logistic, C=0.1, lbfgs, max_iter=20000, tol=1e-6

Nothing in this module writes an artifact or decides a verdict.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import warnings

import numpy as np
from sklearn.feature_selection import f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

LAYERS = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]
K_PREFILTER = 5000
MAX_ITER = 20000
NOISE_FLOOR = 0.0162

# The PanCanAtlas subtype table, pinned by md5. A different file is a refusal,
# not a warning: the five-class endpoint is defined by this table.
LABEL_MD5 = "b1d07433e6009878ef2d3a14526535cb"


def load_cohort(root):
    """The frozen cohort, its site-grouped folds and its five-class label."""
    H = os.path.join(root, "results", "01_harmonise")
    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]
    fprim = {r["patient"]: int(r["fold"]) for r in csv.DictReader(
        open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    site = np.array([fprim[p] for p in cohort])

    pca = os.path.join(root, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    md5 = hashlib.md5(open(pca, "rb").read()).hexdigest()
    if md5 != LABEL_MD5:
        raise RuntimeError("label table md5 %s is not the verified one" % md5)
    call = {}
    with gzip.open(pca, "rt", errors="replace") as fh:
        hd = [c.strip().lower() for c in fh.readline().rstrip("\n").split("\t")]
        si = hd.index("sampleid") if "sampleid" in hd else 0
        ti = hd.index("subtype_selected")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) <= max(si, ti):
                continue
            sid, sub = f[si], f[ti].strip()
            if not sub.startswith("BRCA.") or len(sid) < 15 or sid[13:15] != "01":
                continue
            call[sid[:12]] = sub.replace("BRCA.", "BRCA_")
    pam = np.array([call.get(p, "NO_CALL") for p in cohort])
    if (pam == "NO_CALL").any():
        raise RuntimeError("unlabelled cohort patients")
    classes = sorted(set(pam))
    y = np.array([classes.index(v) for v in pam])
    return cohort, site, y, classes, imap


def load_full_layers(root, imap, cohort):
    """Every layer as (patients x ALL columns), with no variance filter yet.

    The filter is applied later, either once over the whole cohort or inside
    each fold. Loading unfiltered is what makes both positions reachable from
    the same arrays. The largest layer is about 43 MB at this cohort size.
    """
    H = os.path.join(root, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(root, "..", "results", "03_matrices"))
    M = {}
    for name, fn, key in [
            ("expression", "expression_tumor.npy", "expression_tumor"),
            ("methylation", "methylation_tumor.npy", "methylation_tumor"),
            ("cnv", "cnv_tumor_ploidy_log2.npy", "cnv_tumor_ploidy_log2"),
            ("mutation", "mutation_tumor.npy", "mutation_tumor")]:
        ci = np.array(imap["maps"][key]["cohort_column_indices"])
        a = np.load(os.path.join(P1, fn), mmap_mode="r")
        M[name] = np.asarray(a[:, ci], dtype=np.float32).T
    for name, fn in [("mirna", "mirna_tumor.npy"),
                     ("rppa", "protein_rppa_tumor.npy")]:
        a = np.load(os.path.join(H, fn))
        M[name] = np.asarray(a, dtype=np.float32).T
    for nm in M:
        if M[nm].shape[0] != len(cohort):
            raise RuntimeError("%s has %d rows, cohort has %d"
                               % (nm, M[nm].shape[0], len(cohort)))
    return M


def var_top(X, rows, k):
    """Top-k columns by variance over `rows` only."""
    if X.shape[1] <= k:
        return np.arange(X.shape[1])
    # float32 accumulation then a float64 store, which is exactly what
    # chunked_top_variance in code/18_gate_c.py does. Computing in float64
    # instead changes tie-breaking in argsort and so changes which columns are
    # kept, which would make this module's whole-cohort condition disagree
    # with the numbers on record for a reason that has nothing to do with the
    # thing under test.
    v = np.nanvar(X[rows], axis=0).astype(np.float64)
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
    med = np.nanmedian(a, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    A = np.where(np.isfinite(a), a, med)
    B = np.where(np.isfinite(b), b, med)
    sc = StandardScaler().fit(A)
    return sc.transform(A), sc.transform(B)


def run_arm(M, y, folds, layers, budget, rule, filter_inside_fold,
            prefilter_k=K_PREFILTER):
    """One cross-validated arm.

    layers               which layers the arm receives
    budget               total feature budget across those layers
    rule                 "equal" (floor(budget/len(layers)) each) or
                         "pooled" (one ranking over the concatenation)
    filter_inside_fold   True  -> the variance prefilter uses training rows only
                         False -> the variance prefilter uses the whole cohort,
                                  which is what the numbers on record did
    """
    whole = {nm: var_top(M[nm], np.ones(len(y), bool), prefilter_k)
             for nm in layers} if not filter_inside_fold else None
    pred = np.full(len(y), -1)
    pooled_share = None
    for f in sorted(set(folds)):
        tr, te = folds != f, folds == f
        if te.sum() == 0 or len(set(y[tr])) < 2:
            continue
        pre = ({nm: var_top(M[nm], tr, prefilter_k) for nm in layers}
               if filter_inside_fold else whole)
        if rule == "equal":
            per = budget // len(layers)
            Atr, Ate = [], []
            for nm in layers:
                Xm = M[nm][:, pre[nm]]
                sel = anova_top(Xm[tr], y[tr], per)
                a, b = prep(Xm[tr][:, sel], Xm[te][:, sel])
                Atr.append(a)
                Ate.append(b)
            A, B = np.hstack(Atr), np.hstack(Ate)
        elif rule == "pooled":
            cols, owner = [], []
            for nm in layers:
                Xm = M[nm][:, pre[nm]]
                cols.append(Xm)
                owner += [nm] * Xm.shape[1]
            Xcat = np.hstack(cols)
            owner = np.array(owner)
            sel = anova_top(Xcat[tr], y[tr], budget)
            A, B = prep(Xcat[tr][:, sel], Xcat[te][:, sel])
            pooled_share = {nm: int((owner[sel] == nm).sum()) for nm in layers}
        else:
            raise ValueError("unknown rule %r" % rule)
        m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                               max_iter=MAX_ITER, tol=1e-6, random_state=0)
        m.fit(A, y[tr])
        pred[te] = m.predict(B)
    ok = pred >= 0
    out = {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
           "macro_f1": round(float(f1_score(y[ok], pred[ok],
                                            average="macro")), 4),
           "n_scored": int(ok.sum()),
           "layers": list(layers), "budget": budget, "rule": rule,
           "variance_prefilter_inside_fold": bool(filter_inside_fold)}
    if pooled_share is not None:
        out["pooled_share_last_fold"] = pooled_share
    return out
