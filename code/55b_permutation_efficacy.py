#!/usr/bin/env python3
"""
Project 2, stage 55b - PERMUTATION EFFICACY: a declared amendment to stage 55.

WHY THIS EXISTS. Stage 55's control C55-1 asserted that permuting the 2,500 added
columns destroys their association with the label while preserving dimensionality
and every marginal. The benchmarking discipline this programme applies requires a
permutation null to be MEASURED to destroy what it is asserted to destroy, never
asserted in prose. Stage 55 asserted it. This stage measures it.

STAGE 55'S VERDICT IS NOT REOPENED. It stands as written. This stage can only
withdraw the support for its C55-1 reading, and the bar for doing so is declared
below before anything is computed.

WHAT THE PERMUTATION ACTUALLY IS, MEASURED FROM THE CODE RATHER THAN DESCRIBED.
A peer session asked for this control on the premise that stage 55 applied a
ROW-WISE permutation, which would leave each added block's feature-by-feature
covariance matrix exactly unchanged, since a covariance matrix does not depend on
row order. That premise is incorrect for this code. Stage 55's permuted_mods()
draws a FRESH, INDEPENDENT permutation for every column j:

    for j in range(Xp.shape[1]):
        Xp[:, j] = Xp[r.permutation(Xp.shape[0]), j]

An independent per-column permutation destroys three things at once - each
column's association with the label, each column's association with the
transcriptome, and the added block's INTERNAL column-by-column covariance - while
preserving each column's marginal distribution exactly. The pre-stated
expectation is therefore corrected: BOTH the label association and the internal
correlation are expected to collapse. Recording the peer's expectation unchanged
would have manufactured a failure out of a misreading of the construction.

AND THE CONTROL THAT WAS GENUINELY NOT RUN IS THE OPPOSITE ONE. A single SHARED
row permutation applied to all added columns preserves the block's internal
covariance exactly while destroying the patient correspondence to the
transcriptome and the label. That isolates whether an added block's internal
structure, misaligned to the label, can cost accuracy on its own. Stage 55 did
not run it. It is declared and run here as C55-3.

PRE-REGISTERED, BEFORE ANY NUMBER WAS SEEN
------------------------------------------
C55-2, permutation efficacy, measured on the ADDED COLUMNS ONLY, before and
after the permutation:
  (a) mean |univariate association| with the five-class label, by f_classif, the
      statistic stage 32's selection step consumes, so the quantity measured is
      the one the estimator actually sees;
  (b) the MAXIMUM of that association, because one surviving informative column
      would be enough to break the reading;
  (c) the mean |off-diagonal correlation| among the added columns, reported for
      reference so the construction's effect on internal structure is visible
      rather than hidden.
  The null level for (a) and (b) is empirical: the same statistics computed with
  the LABEL permuted, 200 draws, which is the reference an uninformative column
  block should match.
  PRE-STATED EXPECTATION: after permutation, (a) and (b) fall to the
  label-permuted null level, AND (c) also collapses, because the permutation is
  independent per column.
  THE BAR: if the label association does NOT collapse to its null level, the
  0.8295 arm is NOT a noise arm, stage 55's dimensionality reading is
  UNSUPPORTED, and this stage says so in those words.

C55-3, the unrun control, declared here before computation: one shared row
permutation across all added columns, preserving the block's internal covariance.
  PRE-STATED EXPECTATION: if an added block's internal structure alone can cost
  accuracy, this arm sits near the six-layer concatenation's 0.8428; if it cannot,
  it sits near the per-column permuted arm's 0.8295. Either outcome is reportable
  and neither changes stage 55's verdict.

WHAT THIS STAGE CANNOT ESTABLISH. That the added columns carry no information of
any kind - only that the statistic the estimator consumes finds none. That a
different estimator could not extract something. Nothing here is an experiment on
cells.

Usage:  python3 code/55b_permutation_efficacy.py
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
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "55b_permutation_efficacy")
if os.path.exists(os.path.join(OUT, "PERMUTATION_EFFICACY.json")):
    print(f"refusing: {OUT} already holds an artifact", file=sys.stderr); sys.exit(3)
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc18)
GATES18 = gc18.GATES
chunked_top_variance = gc18.chunked_top_variance

LAYERS = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]
OTHERS = [L for L in LAYERS if L != "expression"]
PRE = {
    "variance_prefilter_per_modality": GATES18["variance_prefilter_per_modality"],
    "univariate_top_per_modality": GATES18["univariate_top_per_modality"],
    "permuted_columns_total": 2500,
    "n_label_permutation_draws": 200,
    "n_draws_protocol_A": 20,
    "protocol_A_seed_base": 20261124,
    "stage55_seed_for_the_reported_permuted_arm": 20261127,
    "max_iter": 20000,
    "anchors": {"six_layer_concatenation_site_grouped": 0.8428,
                "per_column_permuted_arm_site_grouped": 0.8295,
                "transcriptome_alone_site_grouped": 0.8958,
                "twice_spread_yardstick": 0.0200},
    "blas_threads": THREADS,
}
FORBIDDEN = [r"outperform", r"better than", r"superior", r"\bnovel\b", r"\bfirst\b",
             r"\bTNBC\b", r"triple-negative", r"proteomic"]
H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))


def sha16(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def main() -> int:
    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n = len(cohort)
    fprim = {r["patient"]: int(r["fold"]) for r in
             csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    site = np.array([fprim[p] for p in cohort])

    PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    md5 = hashlib.md5(open(PCA, "rb").read()).hexdigest()
    if md5 != "b1d07433e6009878ef2d3a14526535cb":
        print("refusing: label md5 mismatch", file=sys.stderr); return 3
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
        print("refusing: unlabelled patients", file=sys.stderr); return 3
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
        MOD[name] = X
    for name, fn in [("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")]:
        a = np.load(os.path.join(H, fn))
        v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
        keep = np.argsort(-v)[:min(K, a.shape[0])]; keep.sort()
        MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
    per_layer = PRE["permuted_columns_total"] // len(OTHERS)
    print(f"cohort {n}; {per_layer} columns per added layer, "
          f"{per_layer*len(OTHERS)} total", flush=True)

    def assoc(X):
        """f_classif against the real label - the statistic stage 32's selection consumes."""
        Xf = np.where(np.isfinite(X), X, 0.0)
        with np.errstate(all="ignore"):
            F, _ = f_classif(Xf, y)
        F = np.abs(F); F[~np.isfinite(F)] = 0.0
        return F

    def assoc_vs(X, yy):
        Xf = np.where(np.isfinite(X), X, 0.0)
        with np.errstate(all="ignore"):
            F, _ = f_classif(Xf, yy)
        F = np.abs(F); F[~np.isfinite(F)] = 0.0
        return F

    def mean_abs_offdiag(X):
        Xf = np.where(np.isfinite(X), X, np.nanmedian(np.where(np.isfinite(X), X, np.nan),
                                                      axis=0))
        Xf = np.where(np.isfinite(Xf), Xf, 0.0)
        Z = StandardScaler().fit_transform(Xf)
        m = Z.shape[1]
        if m > 600:   # subsample columns for the correlation reference, declared
            idx = np.random.default_rng(7).choice(m, 600, replace=False)
            Z = Z[:, idx]; m = 600
        C = np.corrcoef(Z, rowvar=False)
        C = np.where(np.isfinite(C), C, 0.0)
        iu = np.triu_indices(m, k=1)
        return float(np.abs(C[iu]).mean())

    # ---------- build the two blocks: raw added columns, and stage 55's permuted ones
    r = np.random.default_rng(PRE["stage55_seed_for_the_reported_permuted_arm"])
    RAW, PERM, SHARED = {}, {}, {}
    for L_ in OTHERS:
        X = MOD[L_]
        take = r.choice(X.shape[1], size=min(per_layer, X.shape[1]), replace=False)
        raw = X[:, take].copy()
        RAW[L_] = raw
        # stage 55's construction, reproduced EXACTLY: fresh permutation per column
        p = raw.copy()
        for j in range(p.shape[1]):
            p[:, j] = p[r.permutation(p.shape[0]), j]
        PERM[L_] = p
        # C55-3: ONE shared row permutation for the whole block
        SHARED[L_] = raw[np.random.default_rng(
            PRE["stage55_seed_for_the_reported_permuted_arm"] + 991).permutation(raw.shape[0]), :]
    rawB = np.hstack([RAW[L_] for L_ in OTHERS])
    permB = np.hstack([PERM[L_] for L_ in OTHERS])
    sharedB = np.hstack([SHARED[L_] for L_ in OTHERS])

    # ---------- C55-2 -------------------------------------------------------
    print("\n=== C55-2  permutation efficacy, measured on the added columns only ===")
    Fraw, Fperm = assoc(rawB), assoc(permB)
    # empirical null: permute the LABEL, leave the raw columns intact
    mn, mx = [], []
    for i in range(PRE["n_label_permutation_draws"]):
        ys = np.random.default_rng(4242 + i).permutation(y)
        F = assoc_vs(rawB, ys)
        mn.append(float(F.mean())); mx.append(float(F.max()))
    null_mean = {"mean": round(float(np.mean(mn)), 4),
                 "p2_5": round(float(np.percentile(mn, 2.5)), 4),
                 "p97_5": round(float(np.percentile(mn, 97.5)), 4)}
    null_max = {"mean": round(float(np.mean(mx)), 4),
                "p2_5": round(float(np.percentile(mx, 2.5)), 4),
                "p97_5": round(float(np.percentile(mx, 97.5)), 4)}
    mean_ok = bool(null_mean["p2_5"] <= float(Fperm.mean()) <= null_mean["p97_5"])
    max_ok = bool(float(Fperm.max()) <= null_max["p97_5"])
    corr_raw, corr_perm = mean_abs_offdiag(rawB), mean_abs_offdiag(permB)
    C2 = {
        "measured_on": "the 2,500 added columns only, never the transcriptome's 500",
        "statistic": "f_classif against the five-class label, the statistic stage 32's "
                     "selection step consumes",
        "label_association_mean_abs_F": {
            "before_permutation": round(float(Fraw.mean()), 4),
            "after_permutation": round(float(Fperm.mean()), 4),
            "label_permuted_null": null_mean,
            "after_lies_inside_the_null_interval": mean_ok},
        "label_association_max_abs_F": {
            "before_permutation": round(float(Fraw.max()), 4),
            "after_permutation": round(float(Fperm.max()), 4),
            "label_permuted_null": null_max,
            "after_at_or_below_the_null_upper_bound": max_ok},
        "internal_mean_abs_offdiagonal_correlation": {
            "before_permutation": round(corr_raw, 4),
            "after_permutation": round(corr_perm, 4),
            "note": "reported for reference, on a declared 600-column subsample for "
                    "tractability. This collapses BECAUSE the permutation is independent "
                    "per column; a shared row permutation would leave it exactly unchanged, "
                    "and that is C55-3 below"},
        "pre_stated_expectation": "after permutation the label association falls to the "
                                  "label-permuted null level, and the internal correlation "
                                  "also collapses, because the permutation is independent "
                                  "per column",
        "the_declared_bar": "if the label association does NOT collapse to its null level, "
                            "the 0.8295 arm is not a noise arm, stage 55's dimensionality "
                            "reading is UNSUPPORTED, and this stage says so",
    }
    C2["C55_2"] = "PASS" if (mean_ok and max_ok) else "FAIL"
    C2["reading"] = (
        "the permutation does what stage 55 asserted: the added columns' association with "
        "the label is indistinguishable from the label-permuted null in both the mean and "
        "the maximum, so no single informative column survives. The 0.8295 arm is a noise "
        "arm and stage 55's dimensionality reading is supported by measurement rather than "
        "by assertion."
        if C2["C55_2"] == "PASS" else
        "the permutation did NOT collapse the added columns' association with the label to "
        "its null level. The 0.8295 arm is therefore not a noise arm, and stage 55's "
        "dimensionality reading is UNSUPPORTED on this evidence.")
    print(f"  mean |F|  before {Fraw.mean():.4f}  after {Fperm.mean():.4f}  "
          f"null [{null_mean['p2_5']}, {null_mean['p97_5']}]  inside -> {mean_ok}")
    print(f"  max  |F|  before {Fraw.max():.4f}  after {Fperm.max():.4f}  "
          f"null p97.5 {null_max['p97_5']}  at or below -> {max_ok}")
    print(f"  mean |off-diag r|  before {corr_raw:.4f}  after {corr_perm:.4f}")
    print(f"  C55-2 {C2['C55_2']}")

    # ---------- C55-3, the unrun control -------------------------------------
    print("\n=== C55-3  the control stage 55 did not run: ONE shared row permutation ===")
    print(f"  internal mean |off-diag r| of the shared-permutation block "
          f"{mean_abs_offdiag(sharedB):.4f}  (expected equal to the raw block's "
          f"{corr_raw:.4f})", flush=True)

    def prep(a, b):
        med = np.nanmedian(a, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(a), a, med); B = np.where(np.isfinite(b), b, med)
        sc = StandardScaler().fit(A)
        return sc.transform(A), sc.transform(B)

    def anova_top(X, yy, k):
        if X.shape[1] <= k: return np.arange(X.shape[1])
        Xf = np.where(np.isfinite(X), X, 0.0)
        with np.errstate(all="ignore"):
            F, _ = f_classif(Xf, yy)
        F[~np.isfinite(F)] = -1
        return np.argsort(-F)[:k]

    def run_arm(block, folds):
        kf = PRE["univariate_top_per_modality"]
        pred = np.full(n, -1)
        pieces = {"expression": MOD["expression"]}
        off = 0
        for L_ in OTHERS:
            w = RAW[L_].shape[1]
            pieces[f"added_{L_}"] = block[:, off:off+w]; off += w
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            Atr, Ate = [], []
            for nm in pieces:
                Xm = pieces[nm]
                sel = anova_top(Xm[tr], y[tr], kf)
                a, b = prep(Xm[tr][:, sel], Xm[te][:, sel])
                Atr.append(a); Ate.append(b)
            m = LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                                   max_iter=PRE["max_iter"], tol=1e-6, random_state=0)
            m.fit(np.hstack(Atr), y[tr])
            pred[te] = m.predict(np.hstack(Ate))
        ok = pred >= 0
        return {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
                "macro_f1": round(float(f1_score(y[ok], pred[ok], average="macro")), 4)}

    s3 = run_arm(sharedB, site)
    A = PRE["anchors"]; tw = A["twice_spread_yardstick"]
    near_con = abs(s3["accuracy"] - A["six_layer_concatenation_site_grouped"]) <= tw
    near_perm = abs(s3["accuracy"] - A["per_column_permuted_arm_site_grouped"]) <= tw
    C3 = {
        "design": "one shared row permutation applied to the whole added block, preserving "
                  "its internal column-by-column covariance exactly while destroying the "
                  "patient correspondence to the transcriptome and to the label",
        "why_it_was_missing": "stage 55 permuted each column independently, which destroys "
                              "internal covariance as well, so the question of whether "
                              "internal structure alone can cost accuracy was never asked",
        "internal_mean_abs_offdiagonal_correlation": {
            "shared_permutation_block": round(mean_abs_offdiag(sharedB), 4),
            "raw_block": round(corr_raw, 4),
            "per_column_permuted_block": round(corr_perm, 4)},
        "site_grouped": s3,
        "anchors": A,
        "within_twice_the_spread_of_the_concatenation": bool(near_con),
        "within_twice_the_spread_of_the_per_column_permuted_arm": bool(near_perm),
        "pre_stated_expectation": "if an added block's internal structure alone can cost "
                                  "accuracy, this arm sits near 0.8428; if it cannot, near "
                                  "0.8295",
        "C55_3": ("structure_alone_reproduces_the_concatenation" if (near_con and not near_perm)
                  else "structure_alone_reproduces_the_noise_arm" if (near_perm and not near_con)
                  else "indistinguishable_both_anchors_within_the_yardstick"
                  if (near_con and near_perm) else "matches_neither_anchor"),
        "changes_no_verdict": "stage 55's verdict stands whatever this returns",
    }
    print(f"  shared-permutation arm, site-grouped: acc {s3['accuracy']}  -> {C3['C55_3']}")

    rep = {
        "stage": "55b",
        "title": "permutation efficacy and the shared-row control: a declared amendment to "
                 "stage 55",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/55b_permutation_efficacy.py",
        "code_sha256_16": CODE_SHA[:16],
        "code_copy_beside_this_artifact": "55b_permutation_efficacy.py",
        "amends": "results/55_layer_ablation_fiveclass/, control C55-1",
        "stage_55_verdict_is_not_reopened": True,
        "prereg": {"declared_in": "the module docstring of the code copy beside this "
                                  "artifact, written before any number was computed",
                   "spec_lineage": "docs/STAGES_53_54_55_SPEC.md + its addendum + "
                                   "amendments 1 and 2"},
        "the_peer_premise_that_was_corrected": (
            "this control was requested on the premise that stage 55 used a ROW-WISE "
            "permutation, which preserves a block's covariance matrix. Stage 55 in fact "
            "draws a fresh independent permutation per column, which does not. The "
            "pre-stated expectation was corrected accordingly before computation, because "
            "adopting the premise unchanged would have manufactured a failure out of a "
            "misreading of the construction. The control that the premise describes was "
            "genuinely missing and is run here as C55-3."),
        "what_this_stage_cannot_establish": [
            "that the added columns carry no information of any kind; only that the "
            "statistic the estimator consumes finds none",
            "that a different estimator or statistic could not extract something",
            "anything about the quantity this programme bars; it is absent here under every "
            "wording",
            "that any experiment on cells was performed",
        ],
        "prereg_constants": PRE,
        "C55_2_permutation_efficacy": C2,
        "C55_3_shared_row_permutation": C3,
    }
    blob = json.dumps(rep, indent=1)
    if [p for p in FORBIDDEN if re.search(p, blob, re.I)]:
        print("refusing to finish: forbidden token in the artifact", file=sys.stderr); return 8
    open(os.path.join(OUT, "PERMUTATION_EFFICACY.json"), "w").write(blob)
    shutil.copy2(SELF, os.path.join(OUT, os.path.basename(SELF)))

    L = ["# Stage 55b — permutation efficacy, and the control stage 55 did not run\n",
         f"Run {rep['generated_utc']}. Code `code/55b_permutation_efficacy.py`, sha256[:16] "
         f"`{CODE_SHA[:16]}`, copied beside this file. A **declared amendment** to stage 55's "
         "control C55-1. **Stage 55's verdict is not reopened.**\n",
         "## Why this exists\n",
         "Stage 55 *asserted* that permuting the added columns destroys their association "
         "with the label. The benchmarking discipline requires that to be **measured**. It is "
         "measured here.\n",
         "## A premise that had to be corrected before computing\n",
         rep["the_peer_premise_that_was_corrected"] + "\n",
         f"## C55-2, permutation efficacy: **{C2['C55_2']}**\n",
         "| quantity, added columns only | before | after | label-permuted null |",
         "|---|---:|---:|---|",
         f"| mean abs F against the label | {C2['label_association_mean_abs_F']['before_permutation']} "
         f"| {C2['label_association_mean_abs_F']['after_permutation']} "
         f"| [{null_mean['p2_5']}, {null_mean['p97_5']}] |",
         f"| max abs F against the label | {C2['label_association_max_abs_F']['before_permutation']} "
         f"| {C2['label_association_max_abs_F']['after_permutation']} "
         f"| upper bound {null_max['p97_5']} |",
         f"| mean abs off-diagonal correlation | {round(corr_raw,4)} | {round(corr_perm,4)} | — |",
         "", C2["reading"] + "\n",
         f"## C55-3, the shared row permutation: **{C3['C55_3']}**\n",
         C3["why_it_was_missing"] + "\n",
         f"Site-grouped accuracy **{s3['accuracy']}**, against the concatenation's "
         f"{A['six_layer_concatenation_site_grouped']} and the per-column permuted arm's "
         f"{A['per_column_permuted_arm_site_grouped']}, yardstick {tw}. Internal mean abs "
         f"off-diagonal correlation of this block is "
         f"{C3['internal_mean_abs_offdiagonal_correlation']['shared_permutation_block']} "
         f"against the raw block's {round(corr_raw,4)}.\n",
         "## What this stage cannot establish\n"]
    for s in rep["what_this_stage_cannot_establish"]:
        L.append(f"- {s}")
    txt = "\n".join(L) + "\n"
    if [p for p in FORBIDDEN if re.search(p, txt, re.I)]:
        print("refusing to finish: forbidden token in the report", file=sys.stderr); return 8
    open(os.path.join(OUT, "PERMUTATION_EFFICACY.md"), "w").write(txt)
    print(f"\nwritten: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
