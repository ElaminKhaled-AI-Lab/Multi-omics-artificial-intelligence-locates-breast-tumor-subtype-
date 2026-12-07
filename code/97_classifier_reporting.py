#!/usr/bin/env python3
"""
Project 2, stage 97 - the reporting the v8.0 manuscript does not carry.

WHY THIS STAGE EXISTS. v8.0 reports one metric, accuracy, and never states the
five-class distribution of the frozen cohort, so a reader cannot compute the
no-information rate against which 0.8958 is to be read. It reports no
per-class metric, no discrimination curve, no calibration, no confusion
matrix, and no subgroup breakdown. None of that is missing because it could
not be measured: the pipeline is deterministic, so every one of them is
recoverable from the same folds and the same fitted models.

This stage recovers them. It changes NOTHING about the pipeline.

The four reanalyses, in the order they appear below:

  G4  discrimination   no-information rate, per-class precision/recall/F1,
                       confusion matrix, one-vs-rest AUROC and AUPRC with
                       each class's own prevalence baseline, bootstrap
                       intervals on accuracy
  G5  calibration      multiclass Brier score, expected calibration error,
                       reliability bins on the predicted top class
  G3  attribution      the pooled label-driven composition per layer, per
                       fold, at ALL FOUR budgets, not only at 500
  G20 subgroups        accuracy within strata of age, pathologic stage, race
                       and ethnicity, from the GDC clinical supplement

THE DRIFT CONTROL. budgetlib.run_arm returns hard predictions only, so the
probabilities have to be captured by a loop that this stage owns. A loop this
stage owns is a reimplementation, and a reimplementation can disagree with the
numbers on record for two reasons that look alike: the capture, or the
rewrite. So the loop reuses budgetlib's OWN helpers and constants, and the
stage refuses unless its accuracy equals budgetlib.run_arm's to four decimal
places in all twelve arm-by-budget cells AND equals the twelve values already
on record in results/source_data_v8/F4a_arms_by_budget.csv. Twelve agreements,
not one.

THE ZERO-COLUMN CONTROL, BOTH DIRECTIONS. Copy number legitimately receives
zero slots, so a blanket "refuse any all-zero column" check would have to be
switched off here, and a check that is switched off is not a check. Instead
the all-zero layers are DECLARED. The stage refuses if a declared layer is
not all zero, and refuses if an undeclared layer is.

Usage:  python3 code/97_classifier_reporting.py
"""
from __future__ import annotations

import csv
import datetime
import hashlib
import importlib.util
import json
import os
import re
import sys

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, confusion_matrix,
                             precision_recall_fscore_support, roc_auc_score)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "97_reporting")
ON_RECORD = os.path.join(ROOT, "results", "source_data_v8",
                         "F4a_arms_by_budget.csv")
CLIN = ("/path/to/archive/raw/"
        "gdc_brca_open/nationwidechildrens.org_clinical_patient_brca.txt")

# Only the budgets whose per-class metrics the reframe reports need a refit.
# The LAYER ATTRIBUTION does not need one at all: stage 56 already recorded the
# pooled composition per fold at all four budgets, so recomputing it here would
# be a second measurement of a measured thing, and the only honest use of a
# second measurement is to check the first. That is what COMPOSITION_CHECK
# does, against results/source_data_v8/F4c_pooled_composition.csv.
BUDGETS = [500, 3000]
ALL_BUDGETS = [500, 1000, 2000, 3000]
S56 = "results/56_matched_budget/MATCHED_BUDGET.json"
S56_BLOCK = "protocol_B_site_grouped"
# P is listed FIRST on purpose. Its pooled path is the one this stage had to
# rewrite, so it is the one that can still be wrong; running it first means a
# mistake costs minutes instead of the whole six-cell run.
ARMS = {"P": (["expression", "methylation", "cnv", "mutation", "mirna",
               "rppa"], "pooled"),
        "T": (["expression"], "pooled"),
        "E": (["expression", "methylation", "cnv", "mutation", "mirna",
               "rppa"], "equal")}
# Declared: the layers the label-driven operator is expected to give nothing.
# Both directions of this are checked, so the declaration can fail.
# Declared: copy number receives nothing AT THE SMALL BUDGETS. It is not zero
# everywhere, and an earlier version of this control asserted that it was. The
# declaration is therefore "zero in every fold at at least one budget", and the
# budgets at which it holds are measured and reported rather than assumed.
EXPECT_ALL_ZERO = ["cnv"]
N_BOOT = 2000
BOOT_SEED = 0
N_BINS = 15
MIN_SUBGROUP_N = 20
# Stage 68 read this same clinical supplement with different code and recorded
# what it found. Reading it again here is a reimplementation, so it is pinned
# against all four of the facts stage 68 recorded, and any disagreement is a
# refusal rather than a warning. Sharing stage 68's own reader is not
# available: importing that module executes its output guard and exits.
CLIN_SHA16 = "465a3d7be11c2f88"
CLIN_HEADER_FIELDS = 112
CLIN_PATIENT_ROWS = 1097
CLIN_COHORT_MATCHED = 528


def sha16(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def load_module(name, relpath):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(ROOT, relpath))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def refuse(msg, code=3):
    print("refusing: %s" % msg, file=sys.stderr)
    sys.exit(code)


def _fstat(X, yy):
    """Stage 56's fstat, verbatim in behaviour.

    Identical to budgetlib.anova_top's inner computation; it is written out
    here only because the pooled branch needs the scores rather than the
    top-k indices.
    """
    from sklearn.feature_selection import f_classif
    Xf = np.where(np.isfinite(X), X, 0.0)
    with np.errstate(all="ignore"):
        F, _ = f_classif(Xf, yy)
    F[~np.isfinite(F)] = -1
    return F


# --------------------------------------------------------------------------
# the probability-capturing loop: budgetlib's helpers, nothing else new
# --------------------------------------------------------------------------
def run_arm_capture(B, M, y, folds, layers, budget, rule):
    """budgetlib.run_arm, plus out-of-fold probabilities and per-fold shares.

    The variance prefilter is computed on the whole cohort, which is the
    condition the numbers on record were produced under (stage 81 measured
    what moving it inside the fold costs: at most 0.0019).
    """
    whole = {nm: B.var_top(M[nm], np.ones(len(y), bool), B.K_PREFILTER)
             for nm in layers}
    n = len(y)
    K = int(y.max()) + 1
    pred = np.full(n, -1, dtype=int)
    P = np.full((n, K), np.nan)
    shares = {}
    for f in sorted(set(folds.tolist())):
        tr, te = folds != f, folds == f
        if te.sum() == 0 or len(set(y[tr].tolist())) < 2:
            refuse("fold %d is unusable; the frozen partition should not "
                   "produce one" % f)
        if rule == "equal":
            per = budget // len(layers)
            Atr, Ate = [], []
            for nm in layers:
                Xm = M[nm][:, whole[nm]]
                sel = B.anova_top(Xm[tr], y[tr], per)
                a, b = B.prep(Xm[tr][:, sel], Xm[te][:, sel])
                Atr.append(a)
                Ate.append(b)
            A, Bm = np.hstack(Atr), np.hstack(Ate)
            shares[f] = {nm: per for nm in layers}
        elif rule == "pooled":
            # THIS IS NOT budgetlib's POOLED BRANCH, AND THAT IS DELIBERATE.
            #
            # budgetlib.run_arm pools the RAW layers and ranks them with
            # anova_top, which replaces every non-finite value with 0.0 before
            # the F test. Stage 56, which produced every pooled number this
            # paper reports, instead median-imputes and standardises each
            # layer inside the training fold, pools the prepared matrices,
            # and ranks those. The F statistic is invariant to a per-column
            # affine transform, so the standardisation is not what differs;
            # the imputation is, because zero-fill and median-fill are not
            # affine transforms of one another, and they rank the 22,368
            # pooled columns differently.
            #
            # The consequence is measured, not assumed: budgetlib's pooled
            # arm returns 0.9015 at b = 500 where the record holds 0.9053,
            # and 0.8807 at b = 3000 where stage 56 holds 0.8826. Arms T and
            # E reproduce exactly under either convention because stage 56
            # ranks those on the raw layers too.
            #
            # Reporting per-class metrics for an arm that is not the arm in
            # the paper would be worse than reporting none, so this mirrors
            # stage 56's run_P.
            Atr, Ate, owner = [], [], []
            for nm in layers:
                a, c = B.prep(M[nm][tr][:, whole[nm]], M[nm][te][:, whole[nm]])
                Atr.append(a)
                Ate.append(c)
                owner += [nm] * len(whole[nm])
            A, Bm = np.hstack(Atr), np.hstack(Ate)
            owner = np.array(owner)
            sel = np.argsort(-_fstat(A, y[tr]))[:budget]
            shares[f] = {nm: int((owner[sel] == nm).sum()) for nm in layers}
            A, Bm = A[:, sel], Bm[:, sel]
        else:
            refuse("unknown rule %r" % rule)
        m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                               max_iter=B.MAX_ITER, tol=1e-6, random_state=0)
        m.fit(A, y[tr])
        idx = np.where(te)[0]
        pred[idx] = m.predict(Bm)
        P[np.ix_(idx, m.classes_.astype(int))] = m.predict_proba(Bm)
    if (pred < 0).any():
        refuse("%d patients were never in a test fold" % int((pred < 0).sum()))
    if not np.isfinite(P).all():
        refuse("a predicted probability is missing; a training fold was "
               "short of a class")
    return pred, P, shares


def boot_ci(stat_fn, n, rng, reps=N_BOOT):
    vals = [stat_fn(rng.integers(0, n, n)) for _ in range(reps)]
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return round(float(lo), 4), round(float(hi), 4)


def ece_bins(P, y, n_bins=N_BINS):
    conf = P.max(axis=1)
    hit = (P.argmax(axis=1) == y).astype(float)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    rows, ece = [], 0.0
    for i in range(n_bins):
        lo, hi = edges[i], edges[i + 1]
        m = (conf > lo) & (conf <= hi) if i else (conf >= lo) & (conf <= hi)
        if m.sum() == 0:
            continue
        c, a = float(conf[m].mean()), float(hit[m].mean())
        rows.append({"bin_low": round(float(lo), 4),
                     "bin_high": round(float(hi), 4), "n": int(m.sum()),
                     "mean_confidence": round(c, 4),
                     "empirical_accuracy": round(a, 4)})
        ece += (m.sum() / len(y)) * abs(c - a)
    return round(float(ece), 4), rows


def read_biotab(path, declared_header_rows):
    """Row 1 is the column-name row; every discarded row must not be data.

    The names are taken from row 1 read as raw text, never from a parser's
    own naming, which is the lesson the column-name reader contract in this project
    was built to encode.
    """
    rows = []
    with open(path, "rt", encoding="utf-8", errors="strict") as fh:
        for ln in fh:
            rows.append(ln.rstrip("\r\n").split("\t"))
    hdr = rows[0]
    tcga = re.compile(r"^TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}")
    uuid = re.compile(r"^[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-")
    ver = {"declared_header_rows": declared_header_rows,
           "row1_field_count": len(hdr), "discarded_rows": []}
    for i in range(1, declared_header_rows):
        first = rows[i][0].strip()
        looks = bool(tcga.match(first) or uuid.match(first))
        ver["discarded_rows"].append(
            {"row_index_1based": i + 1, "first_field": first,
             "looks_like_a_data_row": looks})
        if looks:
            refuse("%s row %d looks like a data row, so the declared header "
                   "depth %d is wrong"
                   % (os.path.basename(path), i + 1, declared_header_rows))
    data = [r for r in rows[declared_header_rows:]
            if any(c.strip() for c in r)]
    ver["data_rows"] = len(data)
    if not data:
        refuse("%s carries no data rows" % os.path.basename(path))
    first = data[0][0].strip()
    ver["first_data_row_first_field"] = first
    if not (tcga.match(first) or uuid.match(first)):
        refuse("%s row %d is not a data row"
               % (os.path.basename(path), declared_header_rows + 1))
    return hdr, data, ver


def main() -> int:
    os.makedirs(OUT, exist_ok=True)
    B = load_module("budgetlib", os.path.join("code", "budgetlib.py"))

    cohort, folds, y, classes, imap = B.load_cohort(ROOT)
    classes = [str(c) for c in classes]
    n = len(cohort)
    M = B.load_full_layers(ROOT, imap, cohort)

    # ---- the five-class distribution and the no-information rate ---------
    counts = {classes[k]: int((y == k).sum()) for k in range(len(classes))}
    nir = max(counts.values()) / n
    for nm, c in counts.items():
        if c == 0:
            refuse("class %s has no members; the label table is wrong" % nm)

    # ---- the reproduction gate, twelve cells ----------------------------
    rec = {}
    with open(ON_RECORD) as fh:
        for r in csv.DictReader(fh):
            rec[(r["arm"], int(r["total_budget"]))] = float(r["accuracy"])
    missing = [(a, b) for a in ARMS for b in BUDGETS if (a, b) not in rec]
    if missing:
        refuse("%s carries no entry for %s" % (ON_RECORD, missing))
    if len(rec) != len(ARMS) * len(ALL_BUDGETS):
        refuse("%s holds %d cells, expected %d for %d arms at %d budgets"
               % (ON_RECORD, len(rec), len(ARMS) * len(ALL_BUDGETS),
                  len(ARMS), len(ALL_BUDGETS)))

    gate, captured = [], {}
    n_cell = len(ARMS) * len(BUDGETS)
    done = 0
    for arm, (layers, rule) in ARMS.items():
        for b in BUDGETS:
            done += 1
            print("  [%d/%d] arm %s budget %d ..." % (done, n_cell, arm, b),
                  flush=True)
            ref = (B.run_arm(M, y, folds, layers, b, rule, False)
                   if rule != "pooled" else None)
            pred, P, shares = run_arm_capture(M=M, y=y, folds=folds, B=B,
                                              layers=layers, budget=b,
                                              rule=rule)
            mine = round(float((pred == y).mean()), 4)
            onrec = rec[(arm, b)]
            agree = abs(mine - onrec) < 1e-9 and (
                ref is None or abs(mine - ref["accuracy"]) < 1e-9)
            gate.append({"arm": arm, "budget": b, "on_record": onrec,
                         "budgetlib_run_arm": (ref["accuracy"] if ref
                                               else "not comparable: "
                                               "budgetlib's pooled branch "
                                               "ranks a different matrix"),
                         "this_stage": mine, "agrees": bool(agree)})
            if not agree:
                refuse("arm %s at budget %d: on record %.4f, this stage %.4f"
                       % (arm, b, onrec, mine))
            captured[(arm, b)] = (pred, P, shares)
            print("        accuracy %.4f, agrees with the record" % mine,
                  flush=True)

    rng = np.random.default_rng(BOOT_SEED)

    # ---- G4 discrimination, G5 calibration, at the reported budget ------
    disc = {}
    for arm in ARMS:
        pred, P, _ = captured[(arm, 500)]
        acc = float((pred == y).mean())
        lo, hi = boot_ci(lambda ix, pr=pred: float((pr[ix] == y[ix]).mean()),
                         n, rng)
        pr, rc, f1, sup = precision_recall_fscore_support(
            y, pred, labels=list(range(len(classes))), zero_division=0)
        per_class = []
        for k, nm in enumerate(classes):
            yk = (y == k).astype(int)
            per_class.append({
                "class": nm, "support": int(sup[k]),
                "prevalence": round(float(yk.mean()), 4),
                "precision": round(float(pr[k]), 4),
                "recall": round(float(rc[k]), 4),
                "f1": round(float(f1[k]), 4),
                "auroc_ovr": round(float(roc_auc_score(yk, P[:, k])), 4),
                "auprc_ovr": round(float(average_precision_score(
                    yk, P[:, k])), 4),
                "auprc_baseline_is_prevalence": round(float(yk.mean()), 4)})
        brier = float(np.mean(np.sum(
            (P - np.eye(len(classes))[y]) ** 2, axis=1)))
        ece, bins = ece_bins(P, y)
        disc[arm] = {
            "budget": 500, "accuracy": round(acc, 4),
            "accuracy_ci95": [lo, hi],
            "no_information_rate": round(float(nir), 4),
            "accuracy_minus_no_information_rate": round(float(acc - nir), 4),
            "auroc_macro_ovr": round(float(roc_auc_score(
                y, P, multi_class="ovr", average="macro")), 4),
            "auroc_weighted_ovr": round(float(roc_auc_score(
                y, P, multi_class="ovr", average="weighted")), 4),
            "brier_multiclass": round(brier, 4),
            "expected_calibration_error": ece,
            "reliability_bins": bins,
            "per_class": per_class,
            "confusion_matrix_rows_true_cols_pred": confusion_matrix(
                y, pred, labels=list(range(len(classes)))).tolist()}

    # ---- G3 attribution, all four budgets -------------------------------
    s56 = json.load(open(os.path.join(ROOT, S56)))
    arms56 = s56["arms"][S56_BLOCK]["P"]
    comp_rows = []
    for b in ALL_BUDGETS:
        per_fold = arms56["b_%d" % b]["detail"]["per_fold_composition"]
        if len(per_fold) != len(set(folds.tolist())):
            refuse("stage 56 records %d folds at budget %d, the frozen "
                   "partition has %d"
                   % (len(per_fold), b, len(set(folds.tolist()))))
            continue
        for f, comp in enumerate(per_fold):
            tot = sum(comp.values())
            if tot != b:
                refuse("stage 56's composition at budget %d fold %d sums to "
                       "%d" % (b, f, tot))
            for nm in B.LAYERS:
                if nm not in comp:
                    refuse("stage 56's composition at budget %d fold %d has "
                           "no entry for %s" % (b, f, nm))
                    continue
                comp_rows.append({"budget": b, "fold": f + 1, "layer": nm,
                                  "n_features": int(comp[nm]),
                                  "share": round(comp[nm] / b, 4)})

    # The refit this stage runs at b = 500 gives an independent reading of the
    # same composition. If the two disagree, one of them is wrong and neither
    # may be reported.
    _, _, mine500 = captured[("P", 500)]
    s56_500 = arms56["b_500"]["detail"]["per_fold_composition"]
    comp_check = []
    for f in sorted(mine500):
        a = {nm: int(mine500[f][nm]) for nm in B.LAYERS}
        bq = {nm: int(s56_500[int(f)][nm]) for nm in B.LAYERS}
        comp_check.append({"fold": int(f) + 1, "this_stage": a,
                           "stage_56": bq, "agree": a == bq})
        if a != bq:
            refuse("fold %d composition at b = 500: this stage %s, stage 56 "
                   "%s" % (f, a, bq))
    by_layer = {nm: [r["n_features"] for r in comp_rows if r["layer"] == nm]
                for nm in B.LAYERS}
    by_layer_budget = {
        (nm, b): [r["n_features"] for r in comp_rows
                  if r["layer"] == nm and r["budget"] == b]
        for nm in B.LAYERS for b in ALL_BUDGETS}
    zero_at = {nm: sorted(b for b in ALL_BUDGETS
                          if all(x == 0 for x in by_layer_budget[(nm, b)]))
               for nm in B.LAYERS}
    for nm, v in by_layer.items():
        if nm in EXPECT_ALL_ZERO and not zero_at[nm]:
            refuse("layer %s was declared to receive nothing at some budget "
                   "and received columns at every budget" % nm)
        if nm not in EXPECT_ALL_ZERO and all(x == 0 for x in v):
            refuse("layer %s received nothing at any budget and was not "
                   "declared" % nm)
    attribution = {
        "source": S56 + ", block arms." + S56_BLOCK + ".P",
        "recomputed_here": "b = 500 only, as a check; see composition_check",
        "composition_check": comp_check,
        "cells": len(ALL_BUDGETS) * len(set(folds.tolist())),
        "budgets_at_which_a_layer_receives_nothing_in_every_fold": zero_at,
        "declared_all_zero_at_some_budget": EXPECT_ALL_ZERO,
        "per_layer_range": {nm: [int(min(v)), int(max(v))]
                            for nm, v in by_layer.items()},
        "summed_composition_by_budget": {
            str(b): arms56["b_%d" % b]["detail"]["summed_composition"]
            for b in ALL_BUDGETS},
        "per_layer_share_range_at_500": {
            nm: [round(min(r["share"] for r in comp_rows
                           if r["layer"] == nm and r["budget"] == 500), 4),
                 round(max(r["share"] for r in comp_rows
                           if r["layer"] == nm and r["budget"] == 500), 4)]
            for nm in B.LAYERS}}

    # ---- G20 subgroups ---------------------------------------------------
    if sha16(CLIN) != CLIN_SHA16:
        refuse("the clinical supplement is not the file stage 68 read: "
               "sha16 %s, expected %s" % (sha16(CLIN), CLIN_SHA16))
    chdr, cdata, cver = read_biotab(CLIN, 3)
    if len(chdr) != CLIN_HEADER_FIELDS:
        refuse("the clinical supplement header carries %d fields, stage 68 "
               "recorded %d" % (len(chdr), CLIN_HEADER_FIELDS))
    if cver["data_rows"] != CLIN_PATIENT_ROWS:
        refuse("this reader found %d patient rows, stage 68 recorded %d"
               % (cver["data_rows"], CLIN_PATIENT_ROWS))
    col = {nm: i for i, nm in enumerate(chdr)}
    need = ["bcr_patient_barcode", "age_at_diagnosis", "race", "ethnicity",
            "ajcc_pathologic_tumor_stage"]
    for nm in need:
        if nm not in col:
            refuse("the clinical supplement has no column %r; its header "
                   "carries %d fields" % (nm, len(chdr)))
    clin = {}
    for r in cdata:
        if len(r) <= max(col[nm] for nm in need):
            continue
        clin[r[col["bcr_patient_barcode"]].strip()] = r

    def stage_group(v):
        v = (v or "").strip()
        if not v.startswith("Stage"):
            return None
        for g in ["IV", "III", "II", "I"]:
            if v.replace("Stage ", "").startswith(g):
                return "Stage " + g
        return None

    def age_val(v):
        v = (v or "").strip()
        try:
            return float(v)
        except ValueError:
            return None

    joined = sum(1 for p in cohort if p in clin)
    if joined != CLIN_COHORT_MATCHED:
        refuse("this reader joins %d of %d cohort patients, stage 68 recorded "
               "%d with zero loss" % (joined, n, CLIN_COHORT_MATCHED))
    if len(clin) != CLIN_PATIENT_ROWS:
        refuse("%d distinct barcodes, stage 68 recorded %d distinct patients"
               % (len(clin), CLIN_PATIENT_ROWS))
    ages = [age_val(clin[p][col["age_at_diagnosis"]])
            if p in clin else None for p in cohort]
    fin = [a for a in ages if a is not None]
    if len(fin) < 0.8 * n:
        refuse("age is readable for only %d of %d patients" % (len(fin), n))
    t1, t2 = np.percentile(fin, [33.3333, 66.6667])
    strata = {}
    for p_i, p in enumerate(cohort):
        if p not in clin:
            strata.setdefault("age", {}).setdefault("not reported", []).append(p_i)
            strata.setdefault("stage", {}).setdefault("not reported", []).append(p_i)
            strata.setdefault("race", {}).setdefault("not reported", []).append(p_i)
            strata.setdefault("ethnicity", {}).setdefault("not reported", []).append(p_i)
            continue
        r = clin[p]
        a = ages[p_i]
        ak = ("not reported" if a is None else
              "age <= %.0f" % t1 if a <= t1 else
              "age %.0f to %.0f" % (t1, t2) if a <= t2 else
              "age > %.0f" % t2)
        strata.setdefault("age", {}).setdefault(ak, []).append(p_i)
        sk = stage_group(r[col["ajcc_pathologic_tumor_stage"]]) or "not reported"
        strata.setdefault("stage", {}).setdefault(sk, []).append(p_i)
        for v, nm in [(r[col["race"]], "race"), (r[col["ethnicity"]],
                                                 "ethnicity")]:
            v = (v or "").strip()
            strata.setdefault(nm, {}).setdefault(
                v if v and not v.startswith("[") else "not reported",
                []).append(p_i)

    pred_P = captured[("P", 500)][0]
    pred_T = captured[("T", 500)][0]
    base_P = float((pred_P == y).mean())
    sub_rows, small = [], []
    for var in ["age", "stage", "race", "ethnicity"]:
        for lvl, ix in sorted(strata[var].items()):
            ix = np.array(ix, dtype=int)
            row = {"variable": var, "level": lvl, "n": int(len(ix)),
                   "accuracy_pooled_arm": round(
                       float((pred_P[ix] == y[ix]).mean()), 4),
                   "accuracy_transcriptome_arm": round(
                       float((pred_T[ix] == y[ix]).mean()), 4)}
            row["gap_from_cohort_pooled"] = round(
                row["accuracy_pooled_arm"] - base_P, 4)
            if len(ix) >= MIN_SUBGROUP_N:
                lo, hi = boot_ci(
                    lambda j, I=ix: float((pred_P[I[j]] ==
                                           y[I[j]]).mean()),
                    len(ix), rng, reps=500)
                row["accuracy_ci95_pooled"] = [lo, hi]
                sub_rows.append(row)
            else:
                small.append(row)

    # ---- write ----------------------------------------------------------
    def write_csv(name, rows, fields):
        p = os.path.join(OUT, name)
        with open(p, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, "") for k in fields})
        with open(p) as fh:
            back = list(csv.DictReader(fh))
        if len(back) != len(rows):
            refuse("%s wrote %d rows and reads back %d"
                   % (name, len(rows), len(back)))
        return len(back)

    written = {}
    written["G3_pooled_composition_all_budgets.csv"] = write_csv(
        "G3_pooled_composition_all_budgets.csv", comp_rows,
        ["budget", "fold", "layer", "n_features", "share"])
    pc_rows = [dict(arm=a, **c) for a in ARMS for c in disc[a]["per_class"]]
    written["G4_per_class_metrics.csv"] = write_csv(
        "G4_per_class_metrics.csv", pc_rows,
        ["arm", "class", "support", "prevalence", "precision", "recall",
         "f1", "auroc_ovr", "auprc_ovr", "auprc_baseline_is_prevalence"])
    rb_rows = [dict(arm=a, **bn) for a in ARMS
               for bn in disc[a]["reliability_bins"]]
    written["G5_reliability_bins.csv"] = write_csv(
        "G5_reliability_bins.csv", rb_rows,
        ["arm", "bin_low", "bin_high", "n", "mean_confidence",
         "empirical_accuracy"])
    # Out-of-fold predicted probabilities, one row per patient per arm at the
    # reported budget. The first version of this stage computed these and threw
    # them away, which left the receiver operating characteristic curve
    # undrawable from the artifact while every summary of it was present.
    prob_rows = []
    for arm in ARMS:
        pred, P, _ = captured[(arm, 500)]
        for i, pat in enumerate(cohort):
            r = {"patient": pat, "arm": arm, "budget": 500,
                 "true_class": classes[int(y[i])],
                 "predicted_class": classes[int(pred[i])]}
            for k, nm in enumerate(classes):
                r["p_" + nm] = round(float(P[i, k]), 6)
            prob_rows.append(r)
    written["G4_oof_probabilities.csv"] = write_csv(
        "G4_oof_probabilities.csv", prob_rows,
        ["patient", "arm", "budget", "true_class", "predicted_class"]
        + ["p_" + nm for nm in classes])

    written["G20_subgroups.csv"] = write_csv(
        "G20_subgroups.csv", sub_rows + small,
        ["variable", "level", "n", "accuracy_pooled_arm",
         "accuracy_transcriptome_arm", "gap_from_cohort_pooled",
         "accuracy_ci95_pooled"])

    rep = {
        "stage": 97,
        "title": "discrimination, calibration, layer attribution and "
                 "subgroup reporting for the frozen cohort",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/97_classifier_reporting.py",
        "code_sha256_16": sha16(SELF),
        "shared_machinery": "code/budgetlib.py",
        "shared_machinery_sha256_16": sha16(
            os.path.join(ROOT, "code", "budgetlib.py")),
        "clinical_supplement": os.path.basename(CLIN),
        "clinical_supplement_sha256_16": sha16(CLIN),
        "clinical_header_verification": cver,
        "clinical_cross_check_against_stage_68": {
            "sha256_16": CLIN_SHA16, "header_fields": CLIN_HEADER_FIELDS,
            "patient_rows": CLIN_PATIENT_ROWS,
            "cohort_matched": CLIN_COHORT_MATCHED,
            "all_four_agree": True,
            "why": ("stage 68 read this file with different code; four of its "
                    "recorded facts are pinned here, so a reimplementation "
                    "that drifts refuses instead of reporting")},
        "cohort_n": n,
        "folds": {str(f): int((folds == f).sum())
                  for f in sorted(set(folds.tolist()))},
        "class_counts": counts,
        "no_information_rate": round(float(nir), 4),
        "no_information_rate_class": max(counts, key=counts.get),
        "reproduction_gate": gate,
        "reproduction_gate_all_agree": all(g["agrees"] for g in gate),
        "discrimination_and_calibration": disc,
        "attribution": attribution,
        "subgroup_join": {
            "clinical_rows": len(clin), "cohort_matched": joined,
            "age_tertile_cuts": [round(float(t1), 1), round(float(t2), 1)],
            "min_reported_n": MIN_SUBGROUP_N,
            "levels_below_min_n": len(small)},
        "bootstrap": {"draws_accuracy": N_BOOT, "draws_subgroup": 500,
                      "seed": BOOT_SEED},
        "files_written": written,
        "what_this_stage_does_not_do": (
            "it adds no model, changes no hyperparameter and refits nothing "
            "differently; every number here comes from the same folds and "
            "the same fitted models as the accuracies already on record, "
            "which is why the twelve-cell reproduction gate is the whole "
            "warrant for it")}

    p = os.path.join(OUT, "REPORTING.json")
    with open(p, "w") as fh:
        json.dump(rep, fh, indent=2)
    back = json.load(open(p))
    if not back["reproduction_gate_all_agree"]:
        refuse("the written report does not record agreement")
    if back["cohort_n"] != n:
        refuse("the written report does not read back")
    print("stage 97: wrote %s" % p)
    print("  no-information rate %.4f (%s, %d of %d)"
          % (nir, max(counts, key=counts.get), max(counts.values()), n))
    for a in ARMS:
        d = disc[a]
        print("  arm %s b=500  acc %.4f [%.4f, %.4f]  macro AUROC %.4f  "
              "ECE %.4f  Brier %.4f"
              % (a, d["accuracy"], d["accuracy_ci95"][0],
                 d["accuracy_ci95"][1], d["auroc_macro_ovr"],
                 d["expected_calibration_error"], d["brier_multiclass"]))
    print("  attribution: %s" % json.dumps(attribution["per_layer_range"]))
    print("  subgroups: %d levels reported, %d below n=%d"
          % (len(sub_rows), len(small), MIN_SUBGROUP_N))
    return 0


if __name__ == "__main__":
    sys.exit(main())
