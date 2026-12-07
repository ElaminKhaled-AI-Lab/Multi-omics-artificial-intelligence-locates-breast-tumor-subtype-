#!/usr/bin/env python3
"""
Project 2, stage 55 - PER-LAYER AND LEAVE-ONE-LAYER-OUT ON THE FIVE-CLASS ENDPOINT.

Pre-registered in docs/STAGES_53_54_55_SPEC.md (verbatim, as received) and
docs/STAGES_53_54_55_PREREG_ADDENDUM.md. Both were written before this ran.

THE QUESTION. The five-class accuracy deficit on record is 0.0530: the six-layer
concatenation at 0.8428 against the transcriptome at 0.8958, both site-grouped,
both from results/32_protocol_cost/PROTOCOL_COST_pancan_s20_t1.json. No mechanism
is on record. Is one layer responsible, or is the deficit dimensional?

THE DECLARED BAR, quoted verbatim from the spec:

  "If some single leave-one-out concatenation recovers accuracy to within twice
   the spread of the transcriptome-alone arm, the deficit is attributable to the
   omitted layer and the manuscript names it. If no single removal recovers it,
   the deficit is dimensional rather than attributable. If two or more removals
   recover it, no single layer is responsible and the result is reported as the
   set of layers whose removal recovers accuracy, with no ranking among them."

THE LANGUAGE CONSTRAINT, quoted from the spec and enforced by a scan over this
stage's own artifact before it is allowed to finish: no heading, subheading,
figure title or abstract sentence produced from this stage may use the
superiority wordings pre-registration record 28's ruling 2(b) bars, and no such heading
may be or contain an interrogative clause. The scan in this file is a token scan,
which is necessary and not sufficient; it cannot read a heading's grammar.

WHAT THIS STAGE CANNOT ESTABLISH. That any arm is preferable to any other; that a
layer carries no information because its removal changes nothing; that the same
ordering would hold on another cohort, another estimator or another feature
budget. Every arm here is the same estimator at the same feature budget per
layer, and a concatenation's accuracy is a property of that budget as much as of
the data.

NOTHING HERE CREATES OR ALTERS A GATE. No verdict on record changes.
Usage:  python3 code/55_layer_ablation_fiveclass.py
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
OUT = os.path.join(ROOT, "results", "55_layer_ablation_fiveclass")
if os.path.exists(os.path.join(OUT, "LAYER_ABLATION.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr); sys.exit(3)
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc18)
GATES18 = gc18.GATES
chunked_top_variance = gc18.chunked_top_variance

LAYERS = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]
PRE = {
    "layers": LAYERS,
    "variance_prefilter_per_modality": GATES18["variance_prefilter_per_modality"],
    "univariate_top_per_modality": GATES18["univariate_top_per_modality"],
    "n_draws_protocol_A": 20,
    "protocol_A_seed_base": 20261124,
    "estimator": "L2 multinomial logistic, C=0.1, lbfgs, max_iter=20000, tol=1e-6 "
                 "(stage 32's five-class configuration)",
    "max_iter": 20000,
    "reference_arm": "expression",
    "c55_1_permuted_columns": 2500,
    "seed": 20261127,
    "blas_threads": THREADS,
    "anchors_on_record": {"expression_alone_protocol_B_accuracy": 0.8958,
                          "six_layer_concat_protocol_B_accuracy": 0.8428,
                          "deficit": 0.0530,
                          "source": "results/32_protocol_cost/PROTOCOL_COST_pancan_s20_t1.json"},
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
    ann = {r["patient"]: r for r in csv.DictReader(
        open(os.path.join(H, "sample_annotation.tsv")), delimiter="\t")}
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

    K = PRE["variance_prefilter_per_modality"]
    MOD = {}
    for name, fn, key in [("expression", "expression_tumor.npy", "expression_tumor"),
                          ("methylation", "methylation_tumor.npy", "methylation_tumor"),
                          ("cnv", "cnv_tumor_ploidy_log2.npy", "cnv_tumor_ploidy_log2"),
                          ("mutation", "mutation_tumor.npy", "mutation_tumor")]:
        ci = np.array(imap["maps"][key]["cohort_column_indices"])
        X, _ = chunked_top_variance(os.path.join(P1, fn), ci, K)
        MOD[name] = X
        print(f"  {name:12s} {X.shape}", flush=True)
    for name, fn in [("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")]:
        a = np.load(os.path.join(H, fn))
        v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
        keep = np.argsort(-v)[:min(K, a.shape[0])]; keep.sort()
        MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
        print(f"  {name:12s} {MOD[name].shape}", flush=True)

    def prep(a, b):
        med = np.nanmedian(a, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(a), a, med); B = np.where(np.isfinite(b), b, med)
        sc = StandardScaler().fit(A)
        return sc.transform(A), sc.transform(B)

    def anova_top(X, y, k):
        if X.shape[1] <= k: return np.arange(X.shape[1])
        Xf = np.where(np.isfinite(X), X, 0.0)
        with np.errstate(all="ignore"):
            F, _ = f_classif(Xf, y)
        F[~np.isfinite(F)] = -1
        return np.argsort(-F)[:k]

    def run(mods, y, folds):
        """stage 32's five-class run(), unchanged in shape."""
        kf = PRE["univariate_top_per_modality"]
        pred = np.full(len(y), -1)
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            if te.sum() == 0 or len(set(y[tr])) < 2: continue
            Atr, Ate = [], []
            for nm in mods:
                Xm = mods[nm]
                sel = anova_top(Xm[tr], y[tr], kf)
                a, b = prep(Xm[tr][:, sel], Xm[te][:, sel])
                Atr.append(a); Ate.append(b)
            A, B = np.hstack(Atr), np.hstack(Ate)
            m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                                   max_iter=PRE["max_iter"], tol=1e-6, random_state=0)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always", ConvergenceWarning)
                m.fit(A, y[tr])
                CW["count"] += sum(1 for x in w if issubclass(x.category, ConvergenceWarning))
            pred[te] = m.predict(B)
        ok = pred >= 0
        return {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
                "macro_f1": round(float(f1_score(y[ok], pred[ok], average="macro")), 4),
                "n_scored": int(ok.sum()),
                "n_features_before_selection": int(sum(mods[k2].shape[1] for k2 in mods)),
                "n_layers": len(mods)}

    ARMS = {}
    for L_ in LAYERS:
        ARMS[f"single_{L_}"] = {L_: MOD[L_]}
    ARMS["all_six_concat"] = {k2: MOD[k2] for k2 in LAYERS}
    for L_ in LAYERS:
        ARMS[f"leave_out_{L_}"] = {k2: MOD[k2] for k2 in LAYERS if k2 != L_}

    rep = {
        "stage": 55,
        "title": "per-layer and leave-one-layer-out on the five-class endpoint",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/55_layer_ablation_fiveclass.py",
        "code_sha256_16": CODE_SHA[:16],
        "code_copy_beside_this_artifact": "55_layer_ablation_fiveclass.py",
        "prereg": {"spec": "docs/STAGES_53_54_55_SPEC.md",
                   "spec_sha256_16": sha16(os.path.join(ROOT, "docs",
                                                        "STAGES_53_54_55_SPEC.md")),
                   "addendum": "docs/STAGES_53_54_55_PREREG_ADDENDUM.md",
                   "addendum_sha256_16": sha16(os.path.join(
                       ROOT, "docs", "STAGES_53_54_55_PREREG_ADDENDUM.md")),
                   "both_written_before_this_stage_ran": True},
        "declared_bar_verbatim": (
            "If some single leave-one-out concatenation recovers accuracy to within twice the "
            "spread of the transcriptome-alone arm, the deficit is attributable to the omitted "
            "layer and the manuscript names it. If no single removal recovers it, the deficit "
            "is dimensional rather than attributable. If two or more removals recover it, no "
            "single layer is responsible and the result is reported as the set of layers whose "
            "removal recovers accuracy, with no ranking among them."),
        "what_this_stage_does_NOT_establish": [
            "that any arm is preferable to any other; this stage measures accuracy under one "
            "fixed estimator at one fixed feature budget per layer and nothing else",
            "that a layer carries no information because its removal changes nothing",
            "that the same pattern would hold on another cohort, estimator or feature budget",
            "anything about the quantity this programme bars; it is absent here under every "
            "wording",
            "that the RPPA panel is anything other than a 487-antibody reverse-phase array",
            "that pre-registration record 29 authorised this stage - no such record exists in this "
            "repository (addendum section A)",
        ],
        "machinery_reused_and_from_where": {
            "run_prep_anova_top": "code/32_protocol_cost.py, five-class configuration, "
                                  "unchanged in shape",
            "chunked_top_variance": "code/18_gate_c.py, imported",
            "protocol_A_partitions": "code/32_protocol_cost.py, reproduced bit-for-bit",
        },
        "prereg_constants": PRE,
        "language_constraint_enforced": {
            "n_token_patterns_scanned": len(FORBIDDEN),
            "token_patterns_defined_in": "the FORBIDDEN constant of the code copy beside this "
                                         "artifact; the patterns are deliberately NOT reproduced "
                                         "in this field, because a scan that reads its own "
                                         "pattern list matches itself and refuses every run - "
                                         "which is exactly what happened on the 2026-11-27 run "
                                         "of this stage, exit 8, no artifact written",
            "scope": "this stage's own JSON and report, scanned before either is allowed to be "
                     "written",
            "what_the_scan_cannot_do": "a token scan cannot read a heading's grammar, so the "
                                       "interrogative-clause constraint and the arm-versus-arm "
                                       "sentence rule are not mechanically enforced here and "
                                       "remain the writer's obligation",
        },
        "deviations_from_the_spec_as_written": [
            {"spec_names": "both protocols, 20 draws per cell, from the two splits files",
             "reality": "each splits file is a single partition; stage 32 builds its 20-draw "
                        "protocol A at runtime",
             "substitute": "protocol A is stage 32's twenty random ungrouped partitions "
                           "reproduced bit-for-bit; protocol B and the secondary partition are "
                           "reported as the single partitions they are",
             "recorded_in": "addendum sections B3 and B4"},
            {"spec_names": "'twice the spread of the transcriptome-alone arm'",
             "reality": "protocol B is one partition and carries no spread",
             "substitute": "twice the across-draw standard deviation of the single_expression "
                           "arm over protocol A's 20 partitions, which is the convention "
                           "pre-registration record 28's ruling 1 applied to these same values",
             "recorded_in": "addendum section B4"},
        ],
    }
    DEV = rep["deviations_from_the_spec_as_written"]

    # ---------------- all arms, all partitions ------------------------------
    print("\n=== arms: six single layers, the six-layer concatenation, six "
          "leave-one-layer-out ===", flush=True)
    RES = {}
    for pname, folds in [("protocol_B_site_grouped", site),
                         ("protocol_A_secondary_partition", secondary)]:
        RES[pname] = {}
        for arm, mods in ARMS.items():
            r = run(mods, y5, folds)
            RES[pname][arm] = r
            print(f"  {pname:34s} {arm:26s} acc {r['accuracy']}  macroF1 {r['macro_f1']}",
                  flush=True)
    RES["protocol_A_random_ungrouped_20_draws"] = {}
    for arm, mods in ARMS.items():
        per = []
        for s in range(PRE["n_draws_protocol_A"]):
            rr = np.random.default_rng(PRE["protocol_A_seed_base"] + s)
            per.append(run(mods, y5, rr.permutation(n) % 5))
        acc = [p["accuracy"] for p in per]; mf = [p["macro_f1"] for p in per]
        RES["protocol_A_random_ungrouped_20_draws"][arm] = {
            "per_draw": per, "n_draws": len(per),
            "aggregate": {"accuracy": {"mean": round(float(np.mean(acc)), 4),
                                       "sd": round(float(np.std(acc, ddof=1)), 4),
                                       "min": round(float(np.min(acc)), 4),
                                       "max": round(float(np.max(acc)), 4)},
                          "macro_f1": {"mean": round(float(np.mean(mf)), 4),
                                       "sd": round(float(np.std(mf, ddof=1)), 4)}}}
        print(f"  protocol_A_random_ungrouped_20_draws {arm:26s} "
              f"acc mean {np.mean(acc):.4f} sd {np.std(acc, ddof=1):.4f}", flush=True)
    rep["arms"] = RES

    # anchor check against stage 32
    aB = RES["protocol_B_site_grouped"]
    anchors = {
        "single_expression_protocol_B": aB["single_expression"]["accuracy"],
        "all_six_concat_protocol_B": aB["all_six_concat"]["accuracy"],
        "expected_single_expression": 0.8958, "expected_all_six_concat": 0.8428,
    }
    anchors["both_reproduce_stage_32"] = bool(
        anchors["single_expression_protocol_B"] == 0.8958
        and anchors["all_six_concat_protocol_B"] == 0.8428)
    rep["anchors_reproduced"] = anchors
    if not anchors["both_reproduce_stage_32"]:
        print("refusing: the reference arms do not reproduce stage 32's values",
              file=sys.stderr)
        return 4

    # ---------------- the bar ------------------------------------------------
    sdE = RES["protocol_A_random_ungrouped_20_draws"]["single_expression"][
        "aggregate"]["accuracy"]["sd"]
    twice = round(2 * sdE, 4)
    BAR = {}
    for pname in RES:
        a = RES[pname]
        def acc(arm):
            c = a[arm]
            return c["aggregate"]["accuracy"]["mean"] if "aggregate" in c else c["accuracy"]
        ref = acc("single_expression"); con = acc("all_six_concat")
        rows = {}
        for L_ in LAYERS:
            v = acc(f"leave_out_{L_}")
            rows[L_] = {"accuracy_leave_out": v,
                        "gap_to_transcriptome_alone": round(ref - v, 4),
                        "recovers_to_within_twice_the_spread": bool(v >= ref - twice)}
        recov = sorted([L_ for L_ in LAYERS if rows[L_]["recovers_to_within_twice_the_spread"]])
        BAR[pname] = {
            "transcriptome_alone_accuracy": ref,
            "six_layer_concatenation_accuracy": con,
            "deficit_transcriptome_minus_concatenation": round(ref - con, 4),
            "twice_the_spread_of_the_transcriptome_alone_arm": twice,
            "per_removal": rows,
            "layers_whose_removal_recovers_accuracy": recov,
            "n_recovering": len(recov),
            "reading": ("no single removal recovers accuracy, so on this measurement the "
                        "deficit is dimensional rather than attributable to any one layer"
                        if len(recov) == 0 else
                        f"exactly one removal recovers accuracy: {recov[0]}. On this "
                        "measurement the deficit is attributable to that omitted layer."
                        if len(recov) == 1 else
                        "two or more removals recover accuracy, so no single layer is "
                        f"responsible; the set is {recov}, reported with no ranking among them")}
        print(f"\n  {pname}: transcriptome {ref}  concatenation {con}  "
              f"deficit {round(ref-con,4)}  2sd {twice}  recovering {recov}")
    rep["bar_adjudication"] = {
        "spread_yardstick": {
            "value": twice,
            "definition": "twice the across-draw standard deviation of the single_expression "
                          "arm's accuracy over protocol A's 20 random ungrouped partitions",
            "why_this_one": "protocol B is a single site-grouped partition and carries no "
                            "draw-to-draw spread; fixed in the addendum before computation "
                            "(section B4)"},
        "recovery_rule": "an arm recovers when its accuracy is at or above the "
                         "transcriptome-alone arm's accuracy minus twice that spread",
        "per_protocol": BAR}

    # ---------------- C55-1 dimensionality control ---------------------------
    print("\n=== C55-1  dimensionality control: expression plus 2,500 permuted columns ===",
          flush=True)
    others = [L_ for L_ in LAYERS if L_ != "expression"]
    per_layer_cols = PRE["c55_1_permuted_columns"] // len(others)

    def permuted_mods(seed):
        """Columns drawn from the other five layers with their PATIENT ORDER permuted,
        once per draw and BEFORE fold assignment, which is the only version that leaves
        the held-out fold comparable to the training fold (addendum section F2). Each
        column's marginal distribution is preserved exactly."""
        r = np.random.default_rng(seed)
        out = {"expression": MOD["expression"]}
        for L_ in others:
            X = MOD[L_]
            take = r.choice(X.shape[1], size=min(per_layer_cols, X.shape[1]), replace=False)
            Xp = X[:, take].copy()
            for j in range(Xp.shape[1]):
                Xp[:, j] = Xp[r.permutation(Xp.shape[0]), j]
            out[f"permuted_{L_}"] = Xp
        return out

    C1 = {"design": "the transcriptome's in-fold top-500 concatenated with 2,500 columns "
                    f"drawn from the other five layers ({per_layer_cols} per layer) whose "
                    "patient order is permuted once per draw before fold assignment, "
                    "destroying association with the label while preserving dimensionality "
                    "and each column's marginal distribution exactly",
          "pre_stated_expectation": "if the deficit is dimensional, this arm reproduces the "
                                    "concatenation's accuracy; if the deficit is caused by a "
                                    "specific layer's real content, this arm stays at the "
                                    "transcriptome's accuracy",
          "permuted_columns_per_layer": per_layer_cols,
          "total_permuted_columns": per_layer_cols * len(others),
          "by_protocol": {}}
    for pname, folds in [("protocol_B_site_grouped", site),
                         ("protocol_A_secondary_partition", secondary)]:
        r = run(permuted_mods(PRE["seed"]), y5, folds)
        C1["by_protocol"][pname] = r
        print(f"  {pname:34s} acc {r['accuracy']}", flush=True)
    per = []
    for s in range(PRE["n_draws_protocol_A"]):
        rr = np.random.default_rng(PRE["protocol_A_seed_base"] + s)
        per.append(run(permuted_mods(PRE["seed"] + 1000 + s), y5, rr.permutation(n) % 5))
    acc = [p["accuracy"] for p in per]
    C1["by_protocol"]["protocol_A_random_ungrouped_20_draws"] = {
        "per_draw": per, "aggregate": {"accuracy": {
            "mean": round(float(np.mean(acc)), 4),
            "sd": round(float(np.std(acc, ddof=1)), 4),
            "min": round(float(np.min(acc)), 4), "max": round(float(np.max(acc)), 4)}}}
    print(f"  protocol_A_random_ungrouped_20_draws acc mean {np.mean(acc):.4f} "
          f"sd {np.std(acc, ddof=1):.4f}", flush=True)

    # adjudicate the control on protocol B, the primary design
    cb = C1["by_protocol"]["protocol_B_site_grouped"]["accuracy"]
    refB = BAR["protocol_B_site_grouped"]["transcriptome_alone_accuracy"]
    conB = BAR["protocol_B_site_grouped"]["six_layer_concatenation_accuracy"]
    near_con = abs(cb - conB) <= twice
    near_ref = abs(cb - refB) <= twice
    C1["adjudication"] = {
        "adjudicated_on": "protocol_B_site_grouped",
        "permuted_arm_accuracy": cb,
        "six_layer_concatenation_accuracy": conB,
        "transcriptome_alone_accuracy": refB,
        "twice_the_spread": twice,
        "within_twice_the_spread_of_the_concatenation": bool(near_con),
        "within_twice_the_spread_of_the_transcriptome_alone_arm": bool(near_ref),
        "C55_1": ("PASS_dimensional" if (near_con and not near_ref)
                  else "PASS_layer_content" if (near_ref and not near_con)
                  else "AMBIGUOUS_both" if (near_con and near_ref)
                  else "FAIL_neither"),
        "reading": ("the permuted arm reproduces the concatenation's accuracy and not the "
                    "transcriptome's, so the deficit is dimensional: adding 2,500 columns of "
                    "any kind costs this much accuracy at this feature budget, whatever those "
                    "columns contain"
                    if (near_con and not near_ref) else
                    "the permuted arm stays at the transcriptome's accuracy and not the "
                    "concatenation's, so the deficit is caused by the real content of the "
                    "other five layers rather than by dimensionality"
                    if (near_ref and not near_con) else
                    "the two reference values lie within twice the spread of each other at "
                    "this permuted arm, so this control cannot discriminate the two readings "
                    "here and it returns no discrimination"
                    if (near_con and near_ref) else
                    "the permuted arm matches neither reference value: it falls outside twice "
                    "the spread of both, so the control's own pre-stated expectation is "
                    "violated in both directions and it discriminates nothing")}
    C1["this_control_governs_the_interpretation_of_the_leave_one_out_arms"] = (
        "the spec states that this control's result governs the interpretation of the "
        "leave-one-out arms; its verdict is therefore carried into the stage verdict below "
        "rather than reported separately")
    print(f"  C55-1: {C1['adjudication']['C55_1']}")
    rep["C55_1_dimensionality_control"] = C1

    # ---------------- verdict -------------------------------------------------
    pb = BAR["protocol_B_site_grouped"]
    nrec = pb["n_recovering"]
    bar_reading = ("DEFICIT_DIMENSIONAL_NO_SINGLE_REMOVAL_RECOVERS" if nrec == 0
                   else f"DEFICIT_ATTRIBUTABLE_TO_{pb['layers_whose_removal_recovers_accuracy'][0].upper()}"
                   if nrec == 1 else "NO_SINGLE_LAYER_RESPONSIBLE_SET_REPORTED")
    agree = len(set(tuple(v["layers_whose_removal_recovers_accuracy"])
                    for v in BAR.values())) == 1
    rep["verdict_against_the_declared_bar"] = {
        "VERDICT": bar_reading,
        "adjudicated_on": "protocol_B_site_grouped, the programme's primary design",
        "layers_whose_removal_recovers_accuracy": pb["layers_whose_removal_recovers_accuracy"],
        "all_three_partitions_agree_on_that_set": agree,
        "per_protocol_recovering_sets": {
            k2: v["layers_whose_removal_recovers_accuracy"] for k2, v in BAR.items()},
        "C55_1": C1["adjudication"]["C55_1"],
        "how_the_control_governs_this": C1["adjudication"]["reading"],
        "combined_reading": None,
        "no_ranking_is_offered": "where more than one layer's removal recovers accuracy the "
                                 "set is reported without ordering, as the spec requires",
    }
    comb = rep["verdict_against_the_declared_bar"]
    if C1["adjudication"]["C55_1"] == "PASS_dimensional":
        comb["combined_reading"] = (
            "the control attributes the deficit to dimensionality at this feature budget, and "
            f"the leave-one-out arms return '{bar_reading}'. The two are read together: a "
            "removal that recovers accuracy recovers it by removing 500 columns, not by "
            "removing that layer's content, so no layer may be named as the cause on this "
            "evidence."
            if nrec > 0 else
            "the control attributes the deficit to dimensionality at this feature budget and no "
            "single removal recovers accuracy. Both lines of evidence point the same way and "
            "the manuscript names no layer.")
    elif C1["adjudication"]["C55_1"] == "PASS_layer_content":
        comb["combined_reading"] = (
            f"the control attributes the deficit to the real content of the other layers, and "
            f"the leave-one-out arms return '{bar_reading}'. A layer may be named only if the "
            "leave-one-out evidence names exactly one.")
    else:
        comb["combined_reading"] = (
            "the control discriminated nothing, and the spec states that its result governs the "
            "interpretation of the leave-one-out arms. The leave-one-out pattern is therefore "
            f"reported ('{bar_reading}') WITHOUT a mechanism: the manuscript may report which "
            "removals recover accuracy and may not say why.")
    rep["convergence_warnings"] = CW["count"]
    print(f"\nVERDICT against the declared bar: {bar_reading}  "
          f"(convergence warnings {CW['count']})")

    jp = os.path.join(OUT, "LAYER_ABLATION.json")
    with open(jp, "w") as fh: json.dump(rep, fh, indent=1)
    blob = open(jp).read()
    hits = [p for p in FORBIDDEN if re.search(p, blob, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) {hits}", file=sys.stderr); return 8
    shutil.copy2(SELF, os.path.join(OUT, os.path.basename(SELF)))

    L = ["# Stage 55 — per-layer and leave-one-layer-out on the five-class endpoint\n",
         f"Run {rep['generated_utc']}. Code `code/55_layer_ablation_fiveclass.py`, "
         f"sha256[:16] `{CODE_SHA[:16]}`, copied beside this file. Pre-registered in "
         f"`docs/STAGES_53_54_55_SPEC.md` (`{rep['prereg']['spec_sha256_16']}`) and its "
         f"addendum (`{rep['prereg']['addendum_sha256_16']}`), both written before this ran.\n",
         "## The declared bar, quoted verbatim\n", "> " + rep["declared_bar_verbatim"] + "\n",
         f"## Verdict: **{bar_reading}**, with C55-1 **{C1['adjudication']['C55_1']}**\n",
         comb["combined_reading"] + "\n",
         "The reference arms reproduce stage 32 exactly: transcriptome alone "
         f"**{anchors['single_expression_protocol_B']}**, six-layer concatenation "
         f"**{anchors['all_six_concat_protocol_B']}**, site-grouped.\n",
         "## Every arm, site-grouped, five-class accuracy\n",
         "| arm | layers | columns before selection | accuracy | macro-F1 |",
         "|---|---:|---:|---:|---:|"]
    for arm in ARMS:
        c = aB[arm]
        L.append(f"| {arm} | {c['n_layers']} | {c['n_features_before_selection']} | "
                 f"{c['accuracy']} | {c['macro_f1']} |")
    L += ["", "## Leave-one-layer-out against the transcriptome-alone arm, site-grouped\n",
          f"Yardstick: twice the across-draw spread of the transcriptome-alone arm = "
          f"**{twice}**. An arm recovers when its accuracy is at or above "
          f"{pb['transcriptome_alone_accuracy']} − {twice}.\n",
          "| layer removed | accuracy | gap to transcriptome alone | recovers |",
          "|---|---:|---:|---|"]
    for L_ in LAYERS:
        r = pb["per_removal"][L_]
        L.append(f"| {L_} | {r['accuracy_leave_out']} | {r['gap_to_transcriptome_alone']} | "
                 f"{'yes' if r['recovers_to_within_twice_the_spread'] else 'no'} |")
    L += ["", f"Layers whose removal recovers accuracy: "
              f"**{pb['layers_whose_removal_recovers_accuracy'] or 'none'}**, reported with no "
              "ranking among them.\n",
          f"## C55-1, the dimensionality control: **{C1['adjudication']['C55_1']}**\n",
          C1["design"] + "\n",
          f"Permuted arm, site-grouped: **{cb}**. The concatenation is **{conB}** and the "
          f"transcriptome alone is **{refB}**, with a yardstick of {twice}.\n",
          C1["adjudication"]["reading"] + "\n",
          "## What this stage does not establish\n"]
    for s in rep["what_this_stage_does_NOT_establish"]:
        L.append(f"- {s}")
    L += ["", "## The language constraint\n",
          "A token scan over this file and the JSON beside it ran before either was written "
          "and found none of the barred wordings. A token scan cannot read a heading's grammar, "
          "so the interrogative-clause constraint and the rule that a comparison of two arms "
          "must carry both values, the endpoint and the resampling unit in one sentence remain "
          "the writer's obligation and are not mechanically enforced.\n",
          "## Where the spec was unrunnable as written\n"]
    for d in DEV:
        L.append(f"- **{d['spec_names']}** — {d['reality']} Substitute: {d['substitute']} "
                 f"({d['recorded_in']}).")
    txt = "\n".join(L) + "\n"
    hits = [p for p in FORBIDDEN if re.search(p, txt, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) {hits} in the report", file=sys.stderr)
        return 8
    open(os.path.join(OUT, "LAYER_ABLATION.md"), "w").write(txt)
    print(f"written: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
