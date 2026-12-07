#!/usr/bin/env python3
"""
Project 2, stage 53 - THE FEATURE-DELETION CONTROL ON THE FIVE-CLASS ENDPOINT.

Pre-registered in docs/STAGES_53_54_55_SPEC.md (verbatim, as received) and
docs/STAGES_53_54_55_PREREG_ADDENDUM.md. Both were written before this ran.

THE QUESTION. Stage 21's control A3 deleted the top-k label-associated expression
features in-fold and re-measured the endpoint, returning 0.9927 at k = 1000. It
was run on E1 only. E5 leads the manuscript under pre-registration record 28's ruling 1
and has never had this control. The manuscript currently extends a circularity
reading from E1 to E5 on no measurement.

THE DECLARED BAR, quoted verbatim from the spec:

  "Retention is five-class accuracy at k = 1000 minus five-class accuracy at
   k = 0. If retention lies within twice the draw-to-draw spread of the k = 0
   arm, the circularity reading extends to the leading endpoint, which weakens
   the manuscript's own lead result and must be written up as such. If accuracy
   falls by more than twice that spread, E5 is the non-circular endpoint of the
   two, the field's use of it is vindicated, and the lead result strengthens.
   Both outcomes are reportable; the manuscript paragraph is written after the
   number."

WHAT IS REUSED. The deletion shape is stage 21 control A3's, unchanged: delete
the k most label-associated features inside the training fold, then take the
usual top-500 of what remains. The estimator, the ANOVA-F screen and the
partitions are stage 32's five-class configuration, which is what produced the
0.8958 the bar is measured against, re-derived exactly before this was written.

WHAT THIS STAGE CANNOT ESTABLISH, quoted from the spec: that a model has stopped
using the label, only that the endpoint does not depend on those particular
features. Venet and colleagues' null applies to this deletion arm exactly as it
applies to stage 21's.

NOTHING HERE CREATES OR ALTERS A GATE. No verdict on record changes.
Usage:  python3 code/53_deletion_control_fiveclass.py
"""
from __future__ import annotations
import os, sys

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

import csv, gzip, hashlib, importlib.util, json, re, shutil, datetime, warnings
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import f_classif
from sklearn.metrics import accuracy_score, f1_score
from sklearn.exceptions import ConvergenceWarning
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "53_deletion_control_fiveclass")
if os.path.exists(os.path.join(OUT, "DELETION_CONTROL.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr); sys.exit(3)
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc18)
GATES18 = gc18.GATES
chunked_top_variance = gc18.chunked_top_variance

PRE = {
    "variance_prefilter_per_modality": GATES18["variance_prefilter_per_modality"],   # 5000
    "univariate_top_per_modality": GATES18["univariate_top_per_modality"],           # 500
    "deletion_k": [0, 50, 200, 1000, 5000],
    "bar_k": 1000,
    "n_draws_protocol_A": 20,
    "protocol_A_seed_base": 20261124,     # stage 32's, reproduced bit-for-bit
    "estimator": "L2 multinomial logistic, C=0.1, lbfgs, max_iter=20000, tol=1e-6 "
                 "(stage 32's five-class configuration)",
    "max_iter": 20000,
    "c53_1_signal_levels": [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0],
    "c53_1_k": [0, 1000],
    "c53_1b_carrier_features": 200,
    "c53_1b_signal_levels": [0.0, 0.5, 1.0, 2.0, 4.0, 8.0],
    "seed": 20261127,
    "blas_threads": THREADS,
}
FORBIDDEN = [r"outperform", r"better than", r"superior", r"\bnovel\b", r"\bfirst\b",
             r"\bTNBC\b", r"triple-negative", r"proteomic"]
CW = {"count": 0}
H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))


def sha16(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def main() -> int:
    rng = np.random.default_rng(PRE["seed"])
    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n = len(cohort)
    fprim = {r["patient"]: int(r["fold"]) for r in
             csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    site = np.array([fprim[p] for p in cohort])
    fsec = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_secondary.tsv")), delimiter="\t")}
    secondary = np.array([fsec[p] for p in cohort])

    PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    md5 = hashlib.md5(open(PCA, "rb").read()).hexdigest()
    if md5 != "b1d07433e6009878ef2d3a14526535cb":
        print(f"refusing: label table md5 {md5} is not the verified one", file=sys.stderr)
        return 3
    call = {}
    with gzip.open(PCA, "rt", errors="replace") as fh:
        hd = [c.strip().lower() for c in fh.readline().rstrip("\n").split("\t")]
        si = hd.index("sampleid") if "sampleid" in hd else 0
        ti = hd.index("subtype_selected")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) <= max(si, ti): continue
            sid, sub = f[si], f[ti].strip()
            if not sub.startswith("BRCA.") or len(sid) < 15 or sid[13:15] != "01": continue
            call[sid[:12]] = sub.replace("BRCA.", "BRCA_")
    pam = np.array([call.get(p, "NO_CALL") for p in cohort])
    if (pam == "NO_CALL").any():
        print("refusing: unlabelled cohort patients", file=sys.stderr); return 3
    classes = sorted(set(pam))
    y5 = np.array([classes.index(v) for v in pam])
    prev = np.array([(y5 == i).mean() for i in range(len(classes))])

    ci = np.array(imap["maps"]["expression_tumor"]["cohort_column_indices"])
    XE, _ = chunked_top_variance(os.path.join(P1, "expression_tumor.npy"), ci,
                                 PRE["variance_prefilter_per_modality"])
    print(f"cohort {n}; classes {classes}; expression {XE.shape} (label-free prefilter)")

    def prep(a, b):
        med = np.nanmedian(a, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(a), a, med); B = np.where(np.isfinite(b), b, med)
        sc = StandardScaler().fit(A)
        return sc.transform(A), sc.transform(B)

    def anova_order(X, y):
        Xf = np.where(np.isfinite(X), X, 0.0)
        with np.errstate(all="ignore"):
            F, _ = f_classif(Xf, y)
        F[~np.isfinite(F)] = -1
        return np.argsort(-F)

    def deletion_run(y, folds, drop_top):
        """stage 21 control A3's deletion shape with stage 32's five-class estimator."""
        pred = np.full(len(y), -1)
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            if te.sum() == 0 or len(set(y[tr])) < 2: continue
            order = anova_order(XE[tr], y[tr])
            pool = order[drop_top:] if drop_top else order
            if len(pool) == 0: continue
            sel = pool[:min(PRE["univariate_top_per_modality"], len(pool))]
            A, B = prep(XE[tr][:, sel], XE[te][:, sel])
            m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                                   max_iter=PRE["max_iter"], tol=1e-6, random_state=0)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always", ConvergenceWarning)
                m.fit(A, y[tr])
                CW["count"] += sum(1 for x in w if issubclass(x.category, ConvergenceWarning))
            pred[te] = m.predict(B)
        ok = pred >= 0
        if ok.sum() == 0 or len(set(pred[ok])) == 0:
            return None
        return {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
                "macro_f1": round(float(f1_score(y[ok], pred[ok], average="macro")), 4),
                "n_scored": int(ok.sum()),
                "n_features_available_after_deletion": int(
                    max(0, XE.shape[1] - drop_top))}

    rep = {
        "stage": 53,
        "title": "the feature-deletion control on the five-class endpoint",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/53_deletion_control_fiveclass.py",
        "code_sha256_16": CODE_SHA[:16],
        "code_copy_beside_this_artifact": "53_deletion_control_fiveclass.py",
        "prereg": {"spec": "docs/STAGES_53_54_55_SPEC.md",
                   "spec_sha256_16": sha16(os.path.join(ROOT, "docs",
                                                        "STAGES_53_54_55_SPEC.md")),
                   "addendum": "docs/STAGES_53_54_55_PREREG_ADDENDUM.md",
                   "addendum_sha256_16": sha16(os.path.join(
                       ROOT, "docs", "STAGES_53_54_55_PREREG_ADDENDUM.md")),
                   "both_written_before_this_stage_ran": True},
        "declared_bar_verbatim": (
            "Retention is five-class accuracy at k = 1000 minus five-class accuracy at k = 0. "
            "If retention lies within twice the draw-to-draw spread of the k = 0 arm, the "
            "circularity reading extends to the leading endpoint, which weakens the "
            "manuscript's own lead result and must be written up as such. If accuracy falls by "
            "more than twice that spread, E5 is the non-circular endpoint of the two, the "
            "field's use of it is vindicated, and the lead result strengthens. Both outcomes "
            "are reportable; the manuscript paragraph is written after the number."),
        "what_this_stage_does_NOT_establish": [
            "that a model has stopped using the label, only that the endpoint does not depend "
            "on those particular features",
            "Venet and colleagues' null applies to this deletion arm exactly as it applies to "
            "stage 21's control A3",
            "anything about the quantity this programme bars; it is absent here under every "
            "wording",
            "that pre-registration record 29 authorised this stage - no such record exists in this "
            "repository (addendum section A)",
        ],
        "machinery_reused_and_from_where": {
            "deletion_shape": "code/21_cc1_admissibility.py control A3, unchanged: delete the k "
                              "most label-associated features inside the training fold, then "
                              "take the top-500 of what remains",
            "estimator_screen_and_partitions": "code/32_protocol_cost.py five-class "
                                               "configuration, which produced the 0.8958 this "
                                               "bar is measured against",
            "chunked_top_variance": "code/18_gate_c.py, imported",
        },
        "prereg_constants": PRE,
        "cohort": {"n": n, "classes": classes,
                   "class_counts": {c: int((pam == c).sum()) for c in classes},
                   "label_md5": md5},
        "anchor_reproduced_before_this_stage_was_written": {
            "stage_32_expression_alone_protocol_B_accuracy": 0.8958,
            "re_derived_here": None,
            "note": "filled below from the k=0 protocol B cell; stage 32's value is 0.8958 and "
                    "an inequality here would invalidate every number in this stage"},
        "deviations_from_the_spec_as_written": [
            {"spec_names": "20 draws per cell, both protocols from the two splits files",
             "reality": "splits_primary.tsv and splits_secondary.tsv are each a single "
                        "partition; stage 32 builds its 20-draw protocol A at runtime",
             "substitute": "protocol A is stage 32's twenty random ungrouped partitions "
                           "reproduced bit-for-bit, which is the only arm carrying a "
                           "draw-to-draw spread; protocol B and the secondary partition are "
                           "each reported as the single partition they are",
             "recorded_in": "addendum sections B3 and B4"},
            {"spec_names": "k = 5000 in the deletion grid",
             "reality": "the variance prefilter is 5,000 features, so deleting the top 5,000 "
                        "leaves nothing to fit; stage 21's control A3 returned null at this "
                        "same k for this same reason",
             "substitute": "the cell is computed, returns null, and is reported as null rather "
                           "than dropped",
             "recorded_in": "addendum section D1"},
        ],
    }
    DEV = rep["deviations_from_the_spec_as_written"]

    # ---------------- the deletion grid -------------------------------------
    print("\n=== the deletion arm, five-class, expression alone ===")
    GRID = {}
    for pname, folds in [("protocol_B_site_grouped", site),
                         ("protocol_A_secondary_partition", secondary)]:
        GRID[pname] = {}
        for k in PRE["deletion_k"]:
            r = deletion_run(y5, folds, k)
            GRID[pname][f"k_{k}"] = r if r else {
                "accuracy": None, "macro_f1": None,
                "UNDEFINED": "deleting the top 5,000 of a 5,000-feature pool leaves no "
                             "feature to fit; stage 21's control A3 returned null here too"}
            a = r["accuracy"] if r else None
            print(f"  {pname:34s} delete top {k:<5} accuracy {a}")
    GRID["protocol_A_random_ungrouped_20_draws"] = {}
    for k in PRE["deletion_k"]:
        per = []
        for s in range(PRE["n_draws_protocol_A"]):
            rr = np.random.default_rng(PRE["protocol_A_seed_base"] + s)
            rf = rr.permutation(n) % 5
            r = deletion_run(y5, rf, k)
            per.append(r)
        got = [p for p in per if p]
        if not got:
            GRID["protocol_A_random_ungrouped_20_draws"][f"k_{k}"] = {
                "accuracy": None, "macro_f1": None,
                "UNDEFINED": "deleting the top 5,000 of a 5,000-feature pool leaves no "
                             "feature to fit"}
            print(f"  protocol_A_random_ungrouped_20_draws delete top {k:<5} accuracy None")
            continue
        acc = [g["accuracy"] for g in got]; mf = [g["macro_f1"] for g in got]
        GRID["protocol_A_random_ungrouped_20_draws"][f"k_{k}"] = {
            "per_draw": got, "n_draws": len(got),
            "aggregate": {
                "accuracy": {"mean": round(float(np.mean(acc)), 4),
                             "sd": round(float(np.std(acc, ddof=1)), 4),
                             "min": round(float(np.min(acc)), 4),
                             "max": round(float(np.max(acc)), 4)},
                "macro_f1": {"mean": round(float(np.mean(mf)), 4),
                             "sd": round(float(np.std(mf, ddof=1)), 4)}}}
        print(f"  protocol_A_random_ungrouped_20_draws delete top {k:<5} "
              f"accuracy mean {np.mean(acc):.4f} sd {np.std(acc, ddof=1):.4f}")
    rep["deletion_grid"] = GRID
    rep["anchor_reproduced_before_this_stage_was_written"]["re_derived_here"] = \
        GRID["protocol_B_site_grouped"]["k_0"]["accuracy"]
    anchor_ok = (GRID["protocol_B_site_grouped"]["k_0"]["accuracy"] == 0.8958)
    rep["anchor_reproduced_before_this_stage_was_written"]["agrees_with_stage_32"] = anchor_ok
    if not anchor_ok:
        print("refusing: the k=0 protocol B cell does not reproduce stage 32's 0.8958",
              file=sys.stderr)
        return 4

    # ---------------- the spread yardstick and the bar -----------------------
    sd0 = GRID["protocol_A_random_ungrouped_20_draws"]["k_0"]["aggregate"]["accuracy"]["sd"]
    twice = round(2 * sd0, 4)
    BAR = {}
    for pname in GRID:
        c0 = GRID[pname]["k_0"]; ck = GRID[pname][f"k_{PRE['bar_k']}"]
        a0 = c0["aggregate"]["accuracy"]["mean"] if "aggregate" in c0 else c0["accuracy"]
        ak = ck["aggregate"]["accuracy"]["mean"] if "aggregate" in ck else ck["accuracy"]
        ret = round(ak - a0, 4)
        within = bool(abs(ret) <= twice)
        BAR[pname] = {
            "accuracy_k_0": a0, "accuracy_k_1000": ak, "retention_k1000_minus_k0": ret,
            "twice_the_draw_to_draw_spread_of_the_k0_arm": twice,
            "retention_within_twice_that_spread": within,
            "reading": ("the circularity reading extends to the leading endpoint: deleting the "
                        "1,000 most label-associated expression features leaves five-class "
                        "accuracy within twice the k=0 arm's draw-to-draw spread, which weakens "
                        "the manuscript's own lead result and is written up as such"
                        if within else
                        "accuracy falls by more than twice that spread, so on this measurement "
                        "E5 is the non-circular endpoint of the two and the lead result "
                        "strengthens")}
        print(f"\n  {pname}: k0 {a0}  k1000 {ak}  retention {ret}  "
              f"2sd {twice}  within -> {within}")
    rep["bar_adjudication"] = {
        "spread_yardstick": {
            "value": twice,
            "definition": "twice the across-draw standard deviation of the k=0 arm's accuracy "
                          "over protocol A's 20 random ungrouped partitions",
            "why_this_one": "protocol B is a single site-grouped partition and has no "
                            "draw-to-draw spread; stage 32's artifact records none for it. The "
                            "across-draw spread of protocol A is the convention pre-registration record "
                            "28's ruling 1 already applied to these same values. Fixed in the "
                            "addendum before computation (section B4)."},
        "per_protocol": BAR}

    # ---------------- C53-1 power control ------------------------------------
    print("\n=== C53-1  power control: a five-class label NOT derived from the features ===")
    Z = StandardScaler().fit_transform(
        np.where(np.isfinite(XE), XE, np.nanmedian(XE, axis=0)))

    def synthetic_sweep(Zp, levels, rg):
        """Sweep a multinomial label of controlled strength through the deletion arm.
        Zp is one standardised projection score per class. Intercepts are solved by
        iterative proportional fitting so the synthetic prevalences match the real ones.
        VERDICT RULE, taken from the pre-registration verbatim: 'If deletion does not
        lower accuracy even at the highest signal level, the control has no power and
        stage 53 returns no verdict.' Resolution is therefore required AT THE HIGHEST
        SIGNAL LEVEL, not at any level."""
        rows = []
        for a in levels:
            c = np.zeros(len(classes))
            for _ in range(500):
                L = a * Zp + c
                P = np.exp(L - L.max(axis=1, keepdims=True)); P /= P.sum(axis=1, keepdims=True)
                c += np.log(prev / np.maximum(P.mean(axis=0), 1e-12)); c -= c.mean()
            L = a * Zp + c
            P = np.exp(L - L.max(axis=1, keepdims=True)); P /= P.sum(axis=1, keepdims=True)
            u = rg.random(len(P))
            ys = np.clip((P.cumsum(axis=1) < u[:, None]).sum(axis=1), 0, len(classes) - 1)
            if len(set(ys)) < len(classes):
                rows.append({"signal_a": a, "note": "degenerate draw, skipped"}); continue
            cells = {}
            for k in PRE["c53_1_k"]:
                r = deletion_run(ys, site, k)
                cells[k] = r["accuracy"] if r else None
            drop = (round(cells[0] - cells[1000], 4)
                    if (cells[0] is not None and cells[1000] is not None) else None)
            rows.append({
                "signal_a": a,
                "synthetic_class_counts": [int((ys == i).sum()) for i in range(len(classes))],
                "accuracy_k_0": cells[0], "accuracy_k_1000": cells[1000],
                "accuracy_lost_to_deletion": drop,
                "label_is_learnable_above_the_majority_baseline": bool(
                    cells[0] is not None and cells[0] - float(prev.max()) > twice),
                "deletion_lowers_accuracy_by_more_than_twice_the_spread":
                    bool(drop is not None and drop > twice)})
            print(f"  a={a:<5} k0 {cells[0]}  k1000 {cells[1000]}  lost {drop}  "
                  f"learnable {rows[-1]['label_is_learnable_above_the_majority_baseline']}  "
                  f"deletion resolvable {rows[-1]['deletion_lowers_accuracy_by_more_than_twice_the_spread']}")
        done = [r for r in rows if "note" not in r]
        top = done[-1] if done else None
        zero = next((r for r in done if r["signal_a"] == 0.0), None)
        return rows, {
            "at_zero_signal_accuracy_is_at_the_prevalence_baseline": bool(
                zero and abs(zero["accuracy_k_0"] - float(prev.max())) <= twice),
            "at_zero_signal_deletion_changes_nothing": bool(
                zero and abs(zero["accuracy_lost_to_deletion"]) <= twice),
            "highest_signal_level_tested": top["signal_a"] if top else None,
            "label_learnable_at_the_highest_signal_level": bool(
                top and top["label_is_learnable_above_the_majority_baseline"]),
            "deletion_lowers_accuracy_at_the_highest_signal_level": bool(
                top and top["deletion_lowers_accuracy_by_more_than_twice_the_spread"]),
            "signal_levels_at_which_deletion_resolvably_lowers_accuracy": [
                r["signal_a"] for r in done
                if r["deletion_lowers_accuracy_by_more_than_twice_the_spread"]],
        }

    W = rng.normal(size=(Z.shape[1], len(classes)))
    W /= np.linalg.norm(W, axis=0, keepdims=True)
    Zp = Z @ W
    Zp = (Zp - Zp.mean(axis=0)) / Zp.std(axis=0)
    lv, summ = synthetic_sweep(Zp, PRE["c53_1_signal_levels"], rng)
    C1 = {"design": "a multinomial label from a fixed random projection of the expression "
                    "matrix (one random direction per class, spread across all "
                    f"{XE.shape[1]} prefiltered features), class intercepts solved by "
                    "iterative proportional fitting so the synthetic prevalences match the "
                    "real ones, swept over signal levels; the deletion arm is then run "
                    "unchanged at k=0 and k=1000. Built in the manner of stage 21's control A1.",
          "pre_stated_expectation": "at zero signal, accuracy is at the prevalence baseline and "
                                    "deletion changes nothing; at high signal, deletion lowers "
                                    "accuracy resolvably",
          "verdict_rule_quoted_from_the_prereg":
              "If deletion does not lower accuracy even at the highest signal level, the "
              "control has no power and stage 53 returns no verdict.",
          "real_class_prevalences": [round(float(p), 4) for p in prev],
          "majority_class_baseline": round(float(prev.max()), 4),
          "levels": lv, **summ}
    C1["C53_1"] = "PASS" if summ["deletion_lowers_accuracy_at_the_highest_signal_level"] else "FAIL"
    C1["reading"] = (
        "the deletion arm has power: it lowers accuracy resolvably at the highest signal level "
        "for a label that is not a function of the deleted features, so a retention result on "
        "the real label is informative"
        if C1["C53_1"] == "PASS" else
        "deletion does not lower accuracy at the highest signal level, so under the "
        "pre-registration this control has NO POWER and stage 53 returns NO VERDICT. The "
        "measured reason is in the next field: the label's signal is spread across all "
        f"{XE.shape[1]} prefiltered features while the estimator only ever sees the in-fold top "
        f"{PRE['univariate_top_per_modality']}, so the label is barely learnable at any signal "
        "level and deletion has almost nothing to delete. That is a property of this control's "
        "construction, not of the deletion arm, which is why C53-1b is added as an amendment "
        "rather than the result being read around.")
    C1["diagnosis_of_the_failure"] = {
        "accuracy_at_the_highest_signal_level": (
            lv[-1].get("accuracy_k_0") if lv else None),
        "majority_class_baseline": round(float(prev.max()), 4),
        "label_learnable_at_the_highest_signal_level":
            summ["label_learnable_at_the_highest_signal_level"],
        "why": "a label whose carriers are 5,000 features cannot be learned from 500 of them, "
               "so this construction cannot exhibit the loss it was built to exhibit"}
    rep["C53_1_power_control"] = C1

    # ---------------- C53-1b AMENDMENT: the power control given carriers ------
    print("\n=== C53-1b  AMENDMENT: the power control with the label's signal on "
          "a small carrier set ===")
    rngb = np.random.default_rng(PRE["seed"] + 1)
    m = PRE["c53_1b_carrier_features"]
    carriers = np.sort(rngb.choice(XE.shape[1], size=m, replace=False))
    Wb = np.zeros((Z.shape[1], len(classes)))
    Wb[carriers, :] = rngb.normal(size=(m, len(classes)))
    Wb /= np.linalg.norm(Wb, axis=0, keepdims=True)
    Zb = Z @ Wb
    Zb = (Zb - Zb.mean(axis=0)) / Zb.std(axis=0)
    lvb, summb = synthetic_sweep(Zb, PRE["c53_1b_signal_levels"], rngb)
    C1B = {
        "amendment": "C53-1b, replacing C53-1's construction, which had no power",
        "why": "C53-1's label is carried by all 5,000 prefiltered features and the estimator "
               "sees 500 of them, so the label is barely learnable and deletion cannot lower "
               "an accuracy that was never raised. Nothing is read around: C53-1's FAIL stands "
               "above and this is an addition.",
        "what_changed_and_what_did_not": "CHANGED: the label's signal is confined to a "
                                         f"label-free, seeded random set of {m} carrier "
                                         "features, so deleting the top-k can actually remove "
                                         "the carriers. UNCHANGED: the deletion arm, the "
                                         "estimator, the folds, the k grid, the spread "
                                         "yardstick and the verdict rule.",
        "carrier_selection": f"{m} feature indices drawn uniformly without replacement from the "
                             "label-free variance-prefiltered pool, seed "
                             f"{PRE['seed'] + 1}; the draw does not look at any label",
        "pre_stated_expectation": "at zero signal, accuracy is at the prevalence baseline and "
                                  "deletion changes nothing; at the highest signal level the "
                                  "label is learnable above the majority baseline AND deletion "
                                  "lowers accuracy by more than twice the spread",
        "verdict_rule_quoted_from_the_prereg":
            "If deletion does not lower accuracy even at the highest signal level, the control "
            "has no power and stage 53 returns no verdict.",
        "levels": lvb, **summb}
    C1B["C53_1b"] = ("PASS" if (summb["deletion_lowers_accuracy_at_the_highest_signal_level"]
                                and summb["label_learnable_at_the_highest_signal_level"])
                     else "FAIL")
    C1B["reading"] = (
        "the deletion arm has power once the label has carriers deletion can reach: at the "
        "highest signal level the label is learnable above the majority baseline and deleting "
        "the top 1,000 features lowers accuracy by more than twice the spread. A retention "
        "result on the real label is therefore informative, and stage 53's retention number is "
        "read under THIS control, with C53-1's failure on record."
        if C1B["C53_1b"] == "PASS" else
        "even with the label's signal on a small carrier set, deletion did not resolvably lower "
        "accuracy at the highest signal level. The deletion arm has no demonstrated power on "
        "this endpoint under either construction, and stage 53's retention number cannot be "
        "read as evidence either way.")
    rep["C53_1b_power_control_amended"] = C1B

    # ---------------- verdict -------------------------------------------------
    pb = BAR["protocol_B_site_grouped"]
    agree = len(set(v["retention_within_twice_that_spread"] for v in BAR.values())) == 1
    reading_if_powered = ("CIRCULARITY_READING_EXTENDS_TO_E5"
                          if pb["retention_within_twice_that_spread"]
                          else "E5_IS_THE_NON_CIRCULAR_ENDPOINT")
    # The pre-registration ties the no-verdict consequence to C53-1 BY NAME. C53-1 failed,
    # so the primary verdict is no verdict, whatever the amended control returns. The
    # amended adjudication is reported beside it, clearly labelled, and does not replace it.
    verdict = ("NO_VERDICT_prereg_power_control_C53_1_FAILED" if C1["C53_1"] == "FAIL"
               else reading_if_powered)
    rep["verdict_against_the_declared_bar"] = {
        "VERDICT": verdict,
        "why": ("the pre-registration states that if deletion does not lower accuracy even at "
                "the highest signal level, the control has no power and stage 53 returns no "
                "verdict. C53-1 did not, so this stage returns no verdict. The retention "
                "number below is reported because it was pre-registered and measured, not "
                "because it is adjudicated."
                if C1["C53_1"] == "FAIL" else
                "C53-1 passed, so the retention number is adjudicated against the declared bar"),
        "adjudicated_on": "protocol_B_site_grouped, the programme's primary design",
        "retention_protocol_B": pb["retention_k1000_minus_k0"],
        "twice_the_spread": twice,
        "all_three_partitions_agree": agree,
        "per_protocol_within_twice_the_spread": {
            k: v["retention_within_twice_that_spread"] for k, v in BAR.items()},
        "C53_1_prereg_power_control": C1["C53_1"],
        "C53_1b_amended_power_control": C1B["C53_1b"],
        "adjudication_conditional_on_the_amended_control_C53_1b": {
            "valid_only_if_C53_1b_passed": C1B["C53_1b"] == "PASS",
            "reading": reading_if_powered if C1B["C53_1b"] == "PASS" else
                       "unavailable: the amended control did not pass either",
            "status": "SECONDARY. This does not replace the primary verdict above. The "
                      "pre-registration named C53-1, C53-1 failed, and an amendment written "
                      "after that failure cannot retroactively license the pre-registered "
                      "verdict. It is reported so the measurement is not lost."},
        "consequence_for_the_manuscript": (
            "stage 53 returns no verdict, so the manuscript may NOT claim on this stage that "
            "the circularity reading extends to E5, and may not claim that it does not. What "
            "the manuscript may say is that the deletion control was run on E5, that its "
            "pre-registered power control failed, that the retention number is "
            f"{pb['retention_k1000_minus_k0']} against a yardstick of {twice}, and that under "
            "an amended power control that does have power the reading would be "
            f"'{reading_if_powered}'. The gap between those two sentences is the result."
            if C1["C53_1"] == "FAIL" else
            "the circularity reading extends to the leading endpoint and the manuscript must "
            "say so; this weakens its own lead result and the paragraph is written after this "
            "number, not before it"
            if verdict == "CIRCULARITY_READING_EXTENDS_TO_E5" else
            "on this measurement E5 does depend on the deleted features, so the circularity "
            "reading does not extend from E1 to E5 and the manuscript may not carry it across")}
    rep["convergence_warnings"] = CW["count"]
    print(f"\nVERDICT against the declared bar: {verdict}  "
          f"(convergence warnings {CW['count']})")

    jp = os.path.join(OUT, "DELETION_CONTROL.json")
    with open(jp, "w") as fh: json.dump(rep, fh, indent=1)
    blob = open(jp).read()
    hits = [p for p in FORBIDDEN if re.search(p, blob, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) {hits}", file=sys.stderr); return 8
    shutil.copy2(SELF, os.path.join(OUT, os.path.basename(SELF)))

    L = ["# Stage 53 — the feature-deletion control on the five-class endpoint\n",
         f"Run {rep['generated_utc']}. Code `code/53_deletion_control_fiveclass.py`, "
         f"sha256[:16] `{CODE_SHA[:16]}`, copied beside this file. Pre-registered in "
         f"`docs/STAGES_53_54_55_SPEC.md` (`{rep['prereg']['spec_sha256_16']}`) and its "
         f"addendum (`{rep['prereg']['addendum_sha256_16']}`), both written before this ran.\n",
         "## The declared bar, quoted verbatim\n", "> " + rep["declared_bar_verbatim"] + "\n",
         f"## Verdict: **{verdict}**\n",
         f"The k=0 protocol B cell re-derives stage 32's **0.8958** exactly, which is the "
         f"fixture the whole stage rests on.\n",
         "| partition | accuracy k=0 | accuracy k=1000 | retention | twice the spread | within |",
         "|---|---:|---:|---:|---:|---|"]
    for p, v in BAR.items():
        L.append(f"| {p} | {v['accuracy_k_0']} | {v['accuracy_k_1000']} | "
                 f"{v['retention_k1000_minus_k0']} | {v['twice_the_draw_to_draw_spread_of_the_k0_arm']} | "
                 f"{'yes' if v['retention_within_twice_that_spread'] else 'no'} |")
    L += ["", "## The full deletion grid, protocol B\n",
          "| deleted top k | accuracy | macro-F1 |", "|---:|---:|---:|"]
    for k in PRE["deletion_k"]:
        c = GRID["protocol_B_site_grouped"][f"k_{k}"]
        L.append(f"| {k} | {c['accuracy']} | {c['macro_f1']} |")
    L += ["", f"k = 5000 is null: deleting the top 5,000 of a 5,000-feature pool leaves nothing "
              f"to fit. Stage 21's control A3 returned null at this same k for this same reason.\n",
          f"## C53-1, the pre-registered power control: **{C1['C53_1']}**\n",
          "| signal a | accuracy k=0 | accuracy k=1000 | accuracy lost | label learnable | "
          "deletion resolvable |",
          "|---:|---:|---:|---:|---|---|"]
    for l in C1["levels"]:
        if "note" in l:
            L.append(f"| {l['signal_a']} | — | — | — | — | {l['note']} |"); continue
        L.append(f"| {l['signal_a']} | {l['accuracy_k_0']} | {l['accuracy_k_1000']} | "
                 f"{l['accuracy_lost_to_deletion']} | "
                 f"{'yes' if l['label_is_learnable_above_the_majority_baseline'] else 'no'} | "
                 f"{'yes' if l['deletion_lowers_accuracy_by_more_than_twice_the_spread'] else 'no'} |")
    L += ["", C1["reading"] + "\n",
          f"## C53-1b, the amended power control: **{C1B['C53_1b']}**\n",
          C1B["why"] + "\n",
          "| signal a | accuracy k=0 | accuracy k=1000 | accuracy lost | label learnable | "
          "deletion resolvable |",
          "|---:|---:|---:|---:|---|---|"]
    for l in C1B["levels"]:
        if "note" in l:
            L.append(f"| {l['signal_a']} | — | — | — | — | {l['note']} |"); continue
        L.append(f"| {l['signal_a']} | {l['accuracy_k_0']} | {l['accuracy_k_1000']} | "
                 f"{l['accuracy_lost_to_deletion']} | "
                 f"{'yes' if l['label_is_learnable_above_the_majority_baseline'] else 'no'} | "
                 f"{'yes' if l['deletion_lowers_accuracy_by_more_than_twice_the_spread'] else 'no'} |")
    L += ["", C1B["reading"] + "\n",
          "## What may and may not be written from this stage\n",
          rep["verdict_against_the_declared_bar"]["consequence_for_the_manuscript"] + "\n",
          "## What this stage does not establish\n"]
    for s in rep["what_this_stage_does_NOT_establish"]:
        L.append(f"- {s}")
    L += ["", "## Where the spec was unrunnable as written\n"]
    for d in DEV:
        L.append(f"- **{d['spec_names']}** — {d['reality']} Substitute: {d['substitute']} "
                 f"({d['recorded_in']}).")
    txt = "\n".join(L) + "\n"
    hits = [p for p in FORBIDDEN if re.search(p, txt, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) {hits} in the report", file=sys.stderr)
        return 8
    open(os.path.join(OUT, "DELETION_CONTROL.md"), "w").write(txt)
    print(f"written: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
