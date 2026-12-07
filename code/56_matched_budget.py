#!/usr/bin/env python3
"""
Project 2, stage 56 - THE MATCHED-BUDGET ARM.

Pre-registered in docs/STAGE_56_SPEC.md, written before this ran. Authorised by
pre-registration record 29, ruling 9.

THE QUESTION. Stage 55 located the 0.0530 five-class deficit in dimensionality AT
THE BUDGET THIS PROGRAMME HAS ALWAYS USED - 500 features per layer, so 3,000
columns for the concatenation against 500 for the transcriptome. The deficit has
never been measured at MATCHED TOTAL dimensionality. Two readings make opposite
predictions about arms nobody has run, and this stage runs them.

THE DECLARED BAR is quoted verbatim into the artifact from the spec.

TWO FIXTURES, OR THE STAGE REFUSES. Arm T at budget 500 must return 0.8958 and
Arm E at budget 3000 must return 0.8428, site-grouped, both from stage 32's
designated run. They are the same arms under new names.

WHAT THIS STAGE CANNOT ESTABLISH. That any arm is preferable to any other; that
any feature budget is right or wrong - a budget is a design choice and this stage
measures what the choice is worth. Nothing here is an experiment on cells.

NOTHING HERE CREATES OR ALTERS A GATE. No verdict on record changes.
Usage:  python3 code/56_matched_budget.py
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
OUT = os.path.join(ROOT, "results", "56_matched_budget")
if os.path.exists(os.path.join(OUT, "MATCHED_BUDGET.json")):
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
    "total_budgets": [500, 1000, 2000, 3000],
    "arms": {"T": "transcriptome at total budget b",
             "P": "pooled-selection concatenation at total budget b",
             "E": "equal-allocation concatenation, floor(b/6) per layer"},
    "n_draws_protocol_A": 20,
    "protocol_A_seed_base": 20261124,
    "max_iter": 20000,
    "fixtures": {"arm_T_budget_500_site_grouped": 0.8958,
                 "arm_E_budget_3000_site_grouped": 0.8428,
                 "source": "results/32_protocol_cost/PROTOCOL_COST_pancan_s20_t1.json"},
    "c56_2_permuted_anchor_from_stage_55": 0.8295,
    "c56_1_vacuity_threshold_expression_share": 0.90,
    "blas_threads": THREADS,
}
FORBIDDEN = [r"outperform", r"better than", r"superior", r"\bnovel\b", r"\bfirst\b",
             r"\bTNBC\b", r"triple-negative", r"proteomic"]
CW = {"count": 0}
H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))


def sha16(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def main() -> int:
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
        print(f"refusing: label md5 {md5} is not the verified one", file=sys.stderr); return 3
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
    y = np.array([classes.index(v) for v in pam])

    K = PRE["variance_prefilter_per_modality"]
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

    def prep(a, b):
        med = np.nanmedian(a, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(a), a, med); B = np.where(np.isfinite(b), b, med)
        sc = StandardScaler().fit(A)
        return sc.transform(A), sc.transform(B)

    def fstat(X, yy):
        Xf = np.where(np.isfinite(X), X, 0.0)
        with np.errstate(all="ignore"):
            F, _ = f_classif(Xf, yy)
        F[~np.isfinite(F)] = -1
        return F

    def fit_predict(Atr, Ate, ytr, pred, te):
        m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                               max_iter=PRE["max_iter"], tol=1e-6, random_state=0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always", ConvergenceWarning)
            m.fit(Atr, ytr)
            CW["count"] += sum(1 for x in w if issubclass(x.category, ConvergenceWarning))
        pred[te] = m.predict(Ate)

    def score(pred):
        ok = pred >= 0
        return {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
                "macro_f1": round(float(f1_score(y[ok], pred[ok], average="macro")), 4),
                "n_scored": int(ok.sum())}

    def run_T(b, folds):
        pred = np.full(n, -1)
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            X = MOD["expression"]
            sel = np.argsort(-fstat(X[tr], y[tr]))[:min(b, X.shape[1])]
            A, B = prep(X[tr][:, sel], X[te][:, sel])
            fit_predict(A, B, y[tr], pred, te)
        return score(pred), None

    def run_E(b, folds):
        per = b // len(LAYERS)
        pred = np.full(n, -1)
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            Atr, Ate = [], []
            for nm in LAYERS:
                X = MOD[nm]
                sel = np.argsort(-fstat(X[tr], y[tr]))[:min(per, X.shape[1])]
                a, c = prep(X[tr][:, sel], X[te][:, sel])
                Atr.append(a); Ate.append(c)
            fit_predict(np.hstack(Atr), np.hstack(Ate), y[tr], pred, te)
        return score(pred), {"features_per_layer": per,
                             "total_features": per * len(LAYERS)}

    def run_P(b, folds):
        """pooled selection: standardise each layer inside the training fold, pool all
        prefiltered features into one space, take the top-b by ANOVA F in-fold."""
        pred = np.full(n, -1)
        comp = []
        owner = np.concatenate([np.full(MOD[nm].shape[1], i) for i, nm in enumerate(LAYERS)])
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            Atr, Ate = [], []
            for nm in LAYERS:
                a, c = prep(MOD[nm][tr], MOD[nm][te])
                Atr.append(a); Ate.append(c)
            Ptr, Pte = np.hstack(Atr), np.hstack(Ate)
            sel = np.argsort(-fstat(Ptr, y[tr]))[:min(b, Ptr.shape[1])]
            comp.append({LAYERS[i]: int((owner[sel] == i).sum()) for i in range(len(LAYERS))})
            fit_predict(Ptr[:, sel], Pte[:, sel], y[tr], pred, te)
        tot = {nm: sum(c[nm] for c in comp) for nm in LAYERS}
        allf = sum(tot.values())
        return score(pred), {
            "per_fold_composition": comp,
            "summed_composition": tot,
            "expression_share_of_selected": round(tot["expression"] / max(allf, 1), 4)}

    RUN = {"T": run_T, "P": run_P, "E": run_E}

    rep = {
        "stage": 56,
        "title": "the matched-budget arm: the five-class deficit at matched total "
                 "dimensionality",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/56_matched_budget.py",
        "code_sha256_16": CODE_SHA[:16],
        "code_copy_beside_this_artifact": "56_matched_budget.py",
        "prereg": {"spec": "docs/STAGE_56_SPEC.md",
                   "spec_sha256_16": sha16(os.path.join(ROOT, "docs", "STAGE_56_SPEC.md")),
                   "authorised_by": "preregistration/record-29.md"
                                    " ruling 9",
                   "prereg_record_sha256_16": sha16(os.path.join(
                       ROOT, "preregistration",
                       "record-29.md")),
                   "written_before_this_stage_ran": True},
        "declared_bar_verbatim": (
            "The budget reading is supported if Arm T at b = 3000 falls to within twice the "
            "across-draw spread of Arm T at the matching budget of 0.8428 - that is, if the "
            "transcriptome alone, given 3,000 of its own features, loses the deficit too. The "
            "allocation reading is supported if Arm P or Arm E at b = 500 recovers to within "
            "twice that spread of Arm T at b = 500, while Arm T at b = 3000 does not fall. "
            "Both supported is reported as both, with no ranking. Neither supported means "
            "dimensionality at matched budget does not explain the deficit, and stage 55's "
            "dimensional reading is then restricted to the permuted-column construction that "
            "produced it."),
        "what_this_stage_does_NOT_establish": [
            "that any arm is preferable to any other",
            "that any feature budget is right or wrong; a budget is a design choice and this "
            "stage measures what the choice is worth, not what it should be",
            "that the pattern would hold on another cohort, estimator, endpoint or selection "
            "statistic",
            "anything about the quantity this programme bars; it is absent here under every "
            "wording",
            "that the RPPA panel is anything other than a 487-antibody reverse-phase array",
            "that any experiment on cells was performed; no reagent exists and nothing was "
            "assayed",
        ],
        "prereg_constants": PRE,
    }

    # ---------------- the grid ----------------------------------------------
    print("\n=== arms T, P, E at total budgets 500, 1000, 2000, 3000 ===", flush=True)
    RES = {}
    for pname, folds in [("protocol_B_site_grouped", site),
                         ("protocol_A_secondary_partition", secondary)]:
        RES[pname] = {}
        for arm in ["T", "P", "E"]:
            RES[pname][arm] = {}
            for b in PRE["total_budgets"]:
                s, extra = RUN[arm](b, folds)
                RES[pname][arm][f"b_{b}"] = {**s, **({"detail": extra} if extra else {})}
                print(f"  {pname:34s} arm {arm} b={b:<5} acc {s['accuracy']}  "
                      f"macroF1 {s['macro_f1']}", flush=True)
    RES["protocol_A_random_ungrouped_20_draws"] = {}
    for arm in ["T", "P", "E"]:
        RES["protocol_A_random_ungrouped_20_draws"][arm] = {}
        for b in PRE["total_budgets"]:
            per = []
            for sd in range(PRE["n_draws_protocol_A"]):
                rr = np.random.default_rng(PRE["protocol_A_seed_base"] + sd)
                s, _ = RUN[arm](b, rr.permutation(n) % 5)
                per.append(s)
            acc = [p["accuracy"] for p in per]
            RES["protocol_A_random_ungrouped_20_draws"][arm][f"b_{b}"] = {
                "per_draw": per, "n_draws": len(per),
                "aggregate": {"accuracy": {
                    "mean": round(float(np.mean(acc)), 4),
                    "sd": round(float(np.std(acc, ddof=1)), 4),
                    "min": round(float(np.min(acc)), 4),
                    "max": round(float(np.max(acc)), 4)}}}
            print(f"  protocol_A_20_draws               arm {arm} b={b:<5} "
                  f"acc mean {np.mean(acc):.4f} sd {np.std(acc, ddof=1):.4f}", flush=True)
    rep["arms"] = RES

    # ---------------- fixtures ----------------------------------------------
    aB = RES["protocol_B_site_grouped"]
    fx = {"arm_T_b500": aB["T"]["b_500"]["accuracy"],
          "arm_E_b3000": aB["E"]["b_3000"]["accuracy"],
          "expected_arm_T_b500": 0.8958, "expected_arm_E_b3000": 0.8428}
    fx["both_hold"] = bool(fx["arm_T_b500"] == 0.8958 and fx["arm_E_b3000"] == 0.8428)
    rep["fixtures_checked"] = fx
    if not fx["both_hold"]:
        print(f"refusing: fixtures failed, arm T b500 {fx['arm_T_b500']} "
              f"(expected 0.8958), arm E b3000 {fx['arm_E_b3000']} (expected 0.8428)",
              file=sys.stderr)
        return 4
    print(f"\nfixtures hold: arm T b=500 {fx['arm_T_b500']}, arm E b=3000 {fx['arm_E_b3000']}")

    # ---------------- C56-1 composition -------------------------------------
    C1 = {"pre_stated_expectation": "at b=500 the expression share of arm P's selection is "
                                    "below 0.90",
          "vacuity_threshold": PRE["c56_1_vacuity_threshold_expression_share"],
          "by_budget": {}}
    for b in PRE["total_budgets"]:
        d = aB["P"][f"b_{b}"]["detail"]
        sh = d["expression_share_of_selected"]
        C1["by_budget"][f"b_{b}"] = {
            "summed_composition": d["summed_composition"],
            "expression_share_of_selected": sh,
            "arm_P_vacuous_at_this_budget": bool(sh >= PRE["c56_1_vacuity_threshold_expression_share"])}
        print(f"  C56-1 b={b:<5} expression share {sh}  vacuous "
              f"{C1['by_budget'][f'b_{b}']['arm_P_vacuous_at_this_budget']}")
    C1["C56_1"] = ("PASS" if not C1["by_budget"]["b_500"]["arm_P_vacuous_at_this_budget"]
                   else "FAIL_arm_P_vacuous_at_b500")
    C1["consequence_if_FAIL"] = ("arm P is the transcriptome arm under another name at that "
                                 "budget and the allocation reading is adjudicated on arm E "
                                 "only")
    rep["C56_1_composition_control"] = C1

    # ---------------- the bar ------------------------------------------------
    sdT = {b: RES["protocol_A_random_ungrouped_20_draws"]["T"][f"b_{b}"][
        "aggregate"]["accuracy"]["sd"] for b in PRE["total_budgets"]}
    BAR = {}
    for pname in RES:
        a = RES[pname]
        def acc(arm, b):
            c = a[arm][f"b_{b}"]
            return c["aggregate"]["accuracy"]["mean"] if "aggregate" in c else c["accuracy"]
        tw3 = round(2 * sdT[3000], 4); tw5 = round(2 * sdT[500], 4)
        T3 = acc("T", 3000); T5 = acc("T", 500)
        budget = bool(abs(T3 - 0.8428) <= tw3)
        recP = bool(acc("P", 500) >= T5 - tw5)
        recE = bool(acc("E", 500) >= T5 - tw5)
        if C1["by_budget"]["b_500"]["arm_P_vacuous_at_this_budget"]:
            recP = None
        alloc = bool((recP is True or recE) and not budget)
        BAR[pname] = {
            "arm_T_curve": {f"b_{b}": acc("T", b) for b in PRE["total_budgets"]},
            "arm_P_curve": {f"b_{b}": acc("P", b) for b in PRE["total_budgets"]},
            "arm_E_curve": {f"b_{b}": acc("E", b) for b in PRE["total_budgets"]},
            "twice_spread_arm_T_b3000": tw3, "twice_spread_arm_T_b500": tw5,
            "arm_T_b3000": T3,
            "arm_T_b3000_falls_to_the_concatenation_value": budget,
            "arm_P_b500_recovers_arm_T_b500": recP,
            "arm_E_b500_recovers_arm_T_b500": recE,
            "budget_reading_supported": budget,
            "allocation_reading_supported": alloc}
        print(f"\n  {pname}: arm T b3000 {T3} vs 0.8428 (2sd {tw3}) -> budget {budget}; "
              f"arm P b500 recovers {recP}, arm E b500 recovers {recE}")
    rep["bar_adjudication"] = {
        "spread_yardstick": "twice the across-draw sd of arm T at the matching budget over "
                            "protocol A's 20 partitions",
        "arm_T_spreads": sdT, "per_protocol": BAR}

    # ---------------- C56-2 permuted anchor ----------------------------------
    pb = BAR["protocol_B_site_grouped"]
    anc = PRE["c56_2_permuted_anchor_from_stage_55"]
    within = bool(abs(pb["arm_T_b3000"] - anc) <= pb["twice_spread_arm_T_b3000"])
    C2 = {"anchor": anc,
          "anchor_source": "results/55_layer_ablation_fiveclass/, control C55-1, the "
                           "transcriptome's 500 features plus 2,500 permuted columns, "
                           "site-grouped",
          "arm_T_b3000": pb["arm_T_b3000"],
          "within_twice_the_spread_of_the_anchor": within,
          "pre_stated_expectation": "if the budget reading holds, arm T at b=3000 and the "
                                    "permuted arm lie within twice the spread of each other",
          "C56_2": "PASS_consistent_with_the_budget_reading" if within else
                   "THIRD_READING_added_columns_cost_accuracy_only_when_they_are_not_the_"
                   "transcriptomes_own",
          "reading": ("arm T at 3,000 of its own features and the transcriptome plus 2,500 "
                      "permuted columns agree within twice the spread, so the cost of the "
                      "extra columns does not depend on what is in them"
                      if within else
                      "arm T holds its accuracy at 3,000 of its own features while the "
                      "transcriptome plus 2,500 permuted columns does not, so added columns "
                      "cost accuracy only when they are not the transcriptome's own. Neither "
                      "stage anticipated this and it is reported as a third reading, not "
                      "folded into either of the two.")}
    rep["C56_2_permuted_anchor"] = C2
    print(f"  C56-2: arm T b3000 {pb['arm_T_b3000']} against anchor {anc} -> {C2['C56_2']}")

    # ---------------- verdict -------------------------------------------------
    if pb["budget_reading_supported"] and pb["allocation_reading_supported"]:
        v = "BOTH_READINGS_SUPPORTED_reported_without_ranking"
    elif pb["budget_reading_supported"]:
        v = "BUDGET_READING_SUPPORTED_deficit_is_dimensional_not_about_combining_layers"
    elif pb["allocation_reading_supported"]:
        v = "ALLOCATION_READING_SUPPORTED_deficit_is_about_spending_a_budget_across_layers"
    else:
        v = "NEITHER_READING_SUPPORTED_stage_55_dimensional_reading_restricted_to_its_control"
    agree = len(set(b["budget_reading_supported"] for b in BAR.values())) == 1
    rep["verdict_against_the_declared_bar"] = {
        "VERDICT": v,
        "adjudicated_on": "protocol_B_site_grouped, the programme's primary design",
        "all_three_partitions_agree_on_the_budget_reading": agree,
        "C56_1": C1["C56_1"], "C56_2": C2["C56_2"],
        "what_this_changes_for_the_manuscript": (
            "the integration deficit this programme reports is a dimensionality effect "
            "measured at an unmatched feature budget, and the manuscript must say so in the "
            "sentence that reports the deficit"
            if v.startswith("BUDGET") else
            "at matched total dimensionality the concatenation does not give up accuracy, so "
            "the deficit is a statement about allocating a budget across layers"
            if v.startswith("ALLOCATION") else
            "both readings hold and are reported together with no ranking between them"
            if v.startswith("BOTH") else
            "dimensionality at matched budget does not explain the deficit, and stage 55's "
            "dimensional reading is restricted in scope to the permuted-column construction "
            "that produced it")}
    rep["convergence_warnings"] = CW["count"]
    print(f"\nVERDICT against the declared bar: {v}  (convergence warnings {CW['count']})")

    jp = os.path.join(OUT, "MATCHED_BUDGET.json")
    blob = json.dumps(rep, indent=1)
    hits = [p for p in FORBIDDEN if re.search(p, blob, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) in the artifact", file=sys.stderr)
        return 8
    open(jp, "w").write(blob)
    shutil.copy2(SELF, os.path.join(OUT, os.path.basename(SELF)))

    L = ["# Stage 56 — the five-class deficit at matched total dimensionality\n",
         f"Run {rep['generated_utc']}. Code `code/56_matched_budget.py`, sha256[:16] "
         f"`{CODE_SHA[:16]}`, copied beside this file. Pre-registered in "
         f"`docs/STAGE_56_SPEC.md` (`{rep['prereg']['spec_sha256_16']}`), written before this "
         f"ran, on pre-registration record 29, ruling 9.\n",
         "## The declared bar, quoted verbatim\n", "> " + rep["declared_bar_verbatim"] + "\n",
         f"## Verdict: **{v}**\n",
         rep["verdict_against_the_declared_bar"]["what_this_changes_for_the_manuscript"] + "\n",
         f"Fixtures hold: arm T at b=500 returns **{fx['arm_T_b500']}** and arm E at b=3000 "
         f"returns **{fx['arm_E_b3000']}**, reproducing stage 32 exactly.\n",
         "## Accuracy against total feature budget, site-grouped\n",
         "| total budget | arm T, transcriptome | arm P, pooled selection | arm E, equal allocation |",
         "|---:|---:|---:|---:|"]
    for b in PRE["total_budgets"]:
        L.append(f"| {b} | {pb['arm_T_curve'][f'b_{b}']} | {pb['arm_P_curve'][f'b_{b}']} | "
                 f"{pb['arm_E_curve'][f'b_{b}']} |")
    L += ["", f"Yardsticks: twice the across-draw spread of arm T is **{pb['twice_spread_arm_T_b500']}** "
              f"at b=500 and **{pb['twice_spread_arm_T_b3000']}** at b=3000.\n",
          "## Controls\n", "| control | outcome |", "|---|---|",
          f"| C56-1 composition | **{C1['C56_1']}** |",
          f"| C56-2 permuted anchor | **{C2['C56_2']}** |", "",
          C2["reading"] + "\n", "## Layer composition of arm P's in-fold selection\n",
          "| total budget | expression share | composition |", "|---:|---:|---|"]
    for b in PRE["total_budgets"]:
        c = C1["by_budget"][f"b_{b}"]
        L.append(f"| {b} | {c['expression_share_of_selected']} | "
                 f"{c['summed_composition']} |")
    L += ["", "## What this stage does not establish\n"]
    for s in rep["what_this_stage_does_NOT_establish"]:
        L.append(f"- {s}")
    txt = "\n".join(L) + "\n"
    hits = [p for p in FORBIDDEN if re.search(p, txt, re.I)]
    if hits:
        print("refusing to finish: forbidden token(s) in the report", file=sys.stderr); return 8
    open(os.path.join(OUT, "MATCHED_BUDGET.md"), "w").write(txt)
    print(f"written: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
