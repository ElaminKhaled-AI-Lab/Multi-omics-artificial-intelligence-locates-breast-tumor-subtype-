#!/usr/bin/env python3
"""
Project 2, stage 99 - is the allocation composition a property of the assays,
or of the operator and the endpoint?

WHY THIS STAGE EXISTS. The reframe of paper 1 for a molecular sciences journal
rests on one measured statement: at a 500-column budget the label-driven
allocation takes 286 to 305 columns from expression and 181 to 203 from
methylation, 6 to 9 from microRNA, 3 to 4 from the protein array, at most one
from somatic mutation and none at all from copy number. Three independent
adversarial readings of that statement reached the same objection, and it is a
fair one: the composition is produced by a per-column ANOVA F ranking scored
against a PAM50 call that is itself an expression classifier's output, so
expression's share may be a property of the ranking statistic, or of the
endpoint's provenance, rather than of where subtype information sits across a
tumour's assays. Nothing in the paper separates those.

This stage separates them. It holds the cohort, the five site-grouped folds,
the 5,000-column per-layer prefilter, the 500-column budget, the imputation,
the standardisation and the estimator fixed, and changes ONE thing at a time.

  R  reference   PAM50 five-class endpoint, ANOVA F        (must reproduce)
  A  statistic   PAM50 five-class endpoint, mutual information
  B  endpoint    three-marker IHC receptor label, ANOVA F
  C  both        three-marker IHC receptor label, mutual information
  N  null        PAM50 labels permuted inside the training fold, ANOVA F

Cell B is the one that matters most. The IHC receptor label is read from
protein staining and a FISH rescue. It is in none of the six layers, so it
breaks the endpoint's dependence on the predictor matrix outright, which no
run in the paper does. Its endpoint is binary and imbalanced (77 triple
negative against 405, with 46 indeterminate patients excluded), so its
composition is not numerically comparable to the five-class composition; what
it answers is the qualitative question, whether copy number still receives
nothing when the label cannot have come from expression.

Cell N answers the question none of the others do: what composition this pool
gives with no label information at all. Without it, a concentration in
expression could just be a property of the column counts.

THE BARS ARE FIXED HERE, BEFORE THE RUN, AND WRITTEN INTO THE ARTIFACT.
See PREREG below. This stage reports PASS or FAIL against them and does not
choose them afterwards.

Usage:  python3 -u code/99_composition_provenance.py
"""
from __future__ import annotations

import csv
import datetime
import hashlib
import importlib.util
import json
import os
import sys

import numpy as np
from sklearn.feature_selection import f_classif, mutual_info_classif

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "99_composition_provenance")
S56 = os.path.join(ROOT, "results", "56_matched_budget", "MATCHED_BUDGET.json")
IHC = os.path.join(ROOT, "results", "68_receptor_label",
                   "RECEPTOR_LABEL_per_patient.tsv")

BUDGET = 500
N_PERM = 20
MI_SEED = 0
PERM_SEED = 20261202

PREREG = {
    "fixed_before_the_run": True,
    "what_is_held_fixed": (
        "the 528-patient frozen cohort, the five site-grouped folds of "
        "splits_primary.tsv, the per-layer 5,000-column variance prefilter "
        "computed on the whole cohort, the 500-column budget, median "
        "imputation and standardisation fitted on training rows, and the "
        "pooled single-ranking selection rule"),
    "B0_reference_reproduces": (
        "cell R must reproduce stage 56's per-fold composition at b = 500 "
        "exactly. If it does not, no other cell may be read, because the "
        "ranking code in this stage would then differ from the ranking code "
        "that produced the number on record."),
    "B1_concentration_is_label_driven": (
        "expression's summed share of the 2,500 slot-assignments under the "
        "real PAM50 label exceeds the 95th percentile of its share across "
        "the %d permuted-label draws of cell N" % N_PERM),
    "B2_zero_is_not_an_F_artifact": (
        "in cell A, under mutual information instead of ANOVA F, copy number "
        "receives 0 of 500 columns in all five folds and somatic mutation at "
        "most one per fold"),
    "B3_zero_is_not_an_endpoint_artifact": (
        "in cell B, under an endpoint read from protein staining rather than "
        "from expression, copy number receives 0 of 500 columns in all five "
        "folds"),
    "B4_molecular_reading_is_licensed": (
        "B1 and B2 and B3 all hold. If B4 fails, the composition is a "
        "property of the operator or of the endpoint's provenance and the "
        "paper may report it only as that, never as a statement about where "
        "subtype information sits across a tumour's assays."),
    "what_a_pass_does_NOT_license": (
        "a pass says the composition survives a change of ranking statistic "
        "and a change of endpoint provenance. It does not make the "
        "composition causal, does not show methylation's share is "
        "independent of expression, and does not extend past b = 500, where "
        "copy number is already known to take 48 summed columns at b = 2000 "
        "and 197 at b = 3000."),
}

PROBLEMS = []


def refuse(m):
    PROBLEMS.append(m)


def sha16(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def load_budgetlib():
    spec = importlib.util.spec_from_file_location(
        "budgetlib", os.path.join(ROOT, "code", "budgetlib.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["budgetlib"] = mod
    spec.loader.exec_module(mod)
    return mod


def rank_anova(X, y):
    F, _ = f_classif(X, y)
    F = np.nan_to_num(F, nan=-np.inf)
    return F


def rank_mi(X, y):
    return mutual_info_classif(X, y, random_state=MI_SEED)


def composition(B, M, y, folds, rank_fn, rows=None, budget=BUDGET):
    """Per-fold per-layer composition of the pooled top-b selection.

    This mirrors budgetlib.run_arm's pooled branch with the ranking function
    made a parameter. Cell R exists so that the mirror can be checked against
    the number on record before any other cell is believed.
    """
    layers = list(B.LAYERS)
    keep = np.ones(len(y), bool) if rows is None else rows
    whole = {nm: B.var_top(M[nm], np.ones(len(y), bool), B.K_PREFILTER)
             for nm in layers}
    cols, owner = [], []
    for nm in layers:
        cols.append(M[nm][:, whole[nm]])
        owner += [nm] * len(whole[nm])
    Xcat = np.hstack(cols)
    owner = np.array(owner)
    pool = {nm: int((owner == nm).sum()) for nm in layers}
    out = []
    for f in sorted(set(folds.tolist())):
        tr = (folds != f) & keep
        if tr.sum() < 10 or len(set(y[tr].tolist())) < 2:
            refuse("fold %d has no usable training rows" % f)
            continue
        Xtr = Xcat[tr]
        med = np.nanmedian(Xtr, axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
        Xtr = np.where(np.isfinite(Xtr), Xtr, med)
        sc = rank_fn(Xtr, y[tr])
        sel = np.argsort(-sc)[:budget]
        out.append({nm: int((owner[sel] == nm).sum()) for nm in layers})
    return out, pool


def summed(comp, layers):
    return {nm: int(sum(c[nm] for c in comp)) for nm in layers}


def main() -> int:
    os.makedirs(OUT, exist_ok=True)
    B = load_budgetlib()
    layers = list(B.LAYERS)
    cohort, folds, y5, classes, imap = B.load_cohort(ROOT)
    n = len(cohort)
    print("cohort %d, folds %s" % (n, sorted(set(folds.tolist()))), flush=True)
    M = B.load_full_layers(ROOT, imap, cohort)
    print("layers loaded", flush=True)

    # ---- the IHC endpoint, which is in none of the six layers -------------
    lab = {}
    with open(IHC) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lab[r["patient"]] = r["receptor_label"].strip()
    missing = [p for p in cohort if p not in lab]
    if missing:
        refuse("%d cohort patients have no receptor label" % len(missing))
    raw = np.array([lab.get(p, "") for p in cohort])
    keep_ihc = raw != "INDETERMINATE"
    yihc = (raw == "TNBC").astype(int)
    print("IHC endpoint: %d TNBC, %d non-TNBC, %d indeterminate excluded"
          % (int((raw == "TNBC").sum()), int((raw == "non-TNBC").sum()),
             int((~keep_ihc).sum())), flush=True)

    cells = {}

    # ---- R, the reference, which must reproduce --------------------------
    print("cell R: PAM50, ANOVA F ...", flush=True)
    compR, pool = composition(B, M, y5, folds, rank_anova)
    s56 = json.load(open(S56))["arms"]["protocol_B_site_grouped"]["P"] \
        ["b_500"]["detail"]["per_fold_composition"]
    agree = (len(compR) == len(s56)
             and all({k: int(v) for k, v in a.items()}
                     == {k: int(b[k]) for k in a} for a, b in zip(compR, s56)))
    cells["R_pam50_anovaF"] = {"per_fold": compR,
                               "summed": summed(compR, layers),
                               "reproduces_stage_56": bool(agree)}
    if not agree:
        refuse("cell R does not reproduce stage 56's composition: %s versus "
               "%s" % (compR, s56))

    if PROBLEMS:
        print("refusing: %d problem(s); no other cell was run."
              % len(PROBLEMS), file=sys.stderr)
        for p in PROBLEMS:
            print("  " + p, file=sys.stderr)
        return 4
    print("   reproduces stage 56 exactly", flush=True)

    # ---- A, the statistic swap -------------------------------------------
    print("cell A: PAM50, mutual information ...", flush=True)
    compA, _ = composition(B, M, y5, folds, rank_mi)
    cells["A_pam50_mutualinfo"] = {"per_fold": compA,
                                   "summed": summed(compA, layers)}
    print("   %s" % summed(compA, layers), flush=True)

    # ---- B, the endpoint swap --------------------------------------------
    print("cell B: IHC receptor label, ANOVA F ...", flush=True)
    compB, _ = composition(B, M, yihc, folds, rank_anova, rows=keep_ihc)
    cells["B_ihc_anovaF"] = {"per_fold": compB,
                             "summed": summed(compB, layers)}
    print("   %s" % summed(compB, layers), flush=True)

    # ---- C, both ----------------------------------------------------------
    print("cell C: IHC receptor label, mutual information ...", flush=True)
    compC, _ = composition(B, M, yihc, folds, rank_mi, rows=keep_ihc)
    cells["C_ihc_mutualinfo"] = {"per_fold": compC,
                                 "summed": summed(compC, layers)}
    print("   %s" % summed(compC, layers), flush=True)

    # ---- N, the label-free null ------------------------------------------
    print("cell N: %d permuted-label draws, ANOVA F ..." % N_PERM, flush=True)
    rng = np.random.default_rng(PERM_SEED)
    null = []
    for i in range(N_PERM):
        yp = y5.copy()
        rng.shuffle(yp)
        cp, _ = composition(B, M, yp, folds, rank_anova)
        null.append(summed(cp, layers))
        if (i + 1) % 5 == 0:
            print("   %d/%d" % (i + 1, N_PERM), flush=True)
    tot_slots = BUDGET * len(set(folds.tolist()))
    null_share = {nm: sorted(d[nm] / tot_slots for d in null)
                  for nm in layers}
    cells["N_permuted_label_anovaF"] = {
        "n_draws": N_PERM, "summed_per_draw": null,
        "share_p50": {nm: round(float(np.percentile(null_share[nm], 50)), 4)
                      for nm in layers},
        "share_p95": {nm: round(float(np.percentile(null_share[nm], 95)), 4)
                      for nm in layers}}

    # ---- enrichment against the pool -------------------------------------
    pool_tot = sum(pool.values())
    pool_share = {nm: pool[nm] / pool_tot for nm in layers}
    enrich = {}
    for key in ("R_pam50_anovaF", "A_pam50_mutualinfo", "B_ihc_anovaF",
                "C_ihc_mutualinfo"):
        sm = cells[key]["summed"]
        tot = sum(sm.values())
        enrich[key] = {nm: {"selected_share": round(sm[nm] / tot, 4),
                            "pool_share": round(pool_share[nm], 4),
                            "enrichment": (round((sm[nm] / tot) /
                                                 pool_share[nm], 3)
                                           if pool_share[nm] else None)}
                       for nm in layers}

    # ---- the bars, as fixed above ----------------------------------------
    expr_share_R = (cells["R_pam50_anovaF"]["summed"]["expression"]
                    / tot_slots)
    b1 = bool(expr_share_R > np.percentile(null_share["expression"], 95))
    b2 = bool(all(c["cnv"] == 0 for c in compA)
              and all(c["mutation"] <= 1 for c in compA))
    b3 = bool(all(c["cnv"] == 0 for c in compB))
    b4 = bool(b1 and b2 and b3)
    verdict = {
        "B1_concentration_is_label_driven": b1,
        "B1_detail": {"expression_share_real": round(float(expr_share_R), 4),
                      "expression_share_null_p95": round(
                          float(np.percentile(null_share["expression"], 95)),
                          4),
                      "expression_share_null_p50": round(
                          float(np.percentile(null_share["expression"], 50)),
                          4)},
        "B2_zero_is_not_an_F_artifact": b2,
        "B2_detail": {"cnv_per_fold_cell_A": [c["cnv"] for c in compA],
                      "mutation_per_fold_cell_A": [c["mutation"]
                                                   for c in compA]},
        "B3_zero_is_not_an_endpoint_artifact": b3,
        "B3_detail": {"cnv_per_fold_cell_B": [c["cnv"] for c in compB]},
        "B4_molecular_reading_is_licensed": b4,
    }

    rep = {
        "stage": 99,
        "title": "is the allocation composition a property of the assays, "
                 "of the ranking statistic, or of the endpoint's provenance",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/99_composition_provenance.py",
        "code_sha256_16": sha16(SELF),
        "shared_machinery": "code/budgetlib.py",
        "shared_machinery_sha256_16": sha16(
            os.path.join(ROOT, "code", "budgetlib.py")),
        "prereg": PREREG,
        "budget": BUDGET,
        "cohort_n": n,
        "ihc_endpoint": {
            "source": "results/68_receptor_label/"
                      "RECEPTOR_LABEL_per_patient.tsv",
            "sha256_16": sha16(IHC),
            "tnbc": int((raw == "TNBC").sum()),
            "non_tnbc": int((raw == "non-TNBC").sum()),
            "indeterminate_excluded": int((~keep_ihc).sum()),
            "why": "protein staining with a FISH rescue, measured by none of "
                   "the six layers, so the label cannot be an output of the "
                   "predictor matrix"},
        "pool": pool, "pool_share": {nm: round(pool_share[nm], 4)
                                     for nm in layers},
        "cells": cells, "enrichment": enrich, "verdict": verdict}
    p = os.path.join(OUT, "COMPOSITION_PROVENANCE.json")
    with open(p, "w") as fh:
        json.dump(rep, fh, indent=2)
    back = json.load(open(p))
    if back["verdict"]["B4_molecular_reading_is_licensed"] != b4:
        print("refusing: the report does not read back", file=sys.stderr)
        return 4

    print()
    print("stage 99: wrote %s" % p)
    print("  pool share      %s" % {nm: round(pool_share[nm], 4)
                                    for nm in layers})
    for k in ("R_pam50_anovaF", "A_pam50_mutualinfo", "B_ihc_anovaF",
              "C_ihc_mutualinfo"):
        print("  %-20s %s" % (k, cells[k]["summed"]))
    print("  null p50 share  %s" % cells["N_permuted_label_anovaF"]
          ["share_p50"])
    print()
    for k in ("B1_concentration_is_label_driven",
              "B2_zero_is_not_an_F_artifact",
              "B3_zero_is_not_an_endpoint_artifact",
              "B4_molecular_reading_is_licensed"):
        print("  %-40s %s" % (k, "PASS" if verdict[k] else "FAIL"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
