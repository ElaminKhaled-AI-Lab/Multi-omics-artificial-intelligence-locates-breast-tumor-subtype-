#!/usr/bin/env python3
"""
Stage 32 - what the validation protocol is worth.

WHY THIS EXISTS. The head-to-head census (literature/HEAD_TO_HEAD_EVIDENCE_MEMO.md,
20 agents, five published frameworks read in full text) returned two findings that
remove the manuscript's intended headline:

  1. FOUR of the five frameworks DO report a single-modality baseline. The claim
     that the field omits them is false as written.
  2. Our basal-like AUROC is NOT superior to the published record on the one matched
     contrast: MCOF reports basal-like one-vs-rest AUROC 1.000 +/- 0.000 on 1,002
     TCGA tumours, and OmicsFootPrint 0.98 +/- 0.02 from expression alone.

What the memo identified instead, twice, as the honest repair: EVERY one of the
five frameworks, and both same-metric comparators, resamples by individual patient
and NAMES NO GROUPING VARIABLE. Tissue source site, batch, plate and sequencing
centre appear in none of them. Our protocol holds whole tissue-source-sites out.

So the measurement nobody has published is the DIFFERENCE BETWEEN TWO OF OUR OWN
NUMBERS: the same data, the same features, the same model, scored once under the
random ungrouped protocol the literature uses and once under a site-grouped
protocol. That difference is what the stricter protocol costs, and it is a
property of the task rather than a comparison between papers, so it needs no
comparability caveat.

AND THE SECOND QUESTION, which matters more. Four frameworks report an integration
gain over the strongest single layer of 0.0172, 0.0430, 0.009 and 6.06 points,
three of them with no significance test. All four measured that gain under a
random ungrouped split. DOES THE GAIN SURVIVE A GROUPED SPLIT? If the gain is
smaller under grouping than the grouping cost itself, then the reported gains are
not separable from the protocol, which is a statement about the benchmark and not
about any method.

PRE-REGISTERED, before the run:
  - Metrics are those the literature reports: 5-class PAM50 accuracy and macro-F1,
    plus basal-like-vs-rest AUROC for continuity with Gate C.
  - Arms: expression alone, and all six modalities concatenated.
  - Protocol A: random ungrouped stratified 5-fold, repeated over SEEDS seeds,
    reported as mean +/- SD, which is how all five frameworks report.
  - Protocol B: 5 folds grouped by tissue source site, whole sites held out, the
    programme's primary design. One partition exists, so no SD.
  - The quantity of interest is delta = A - B per arm, and the integration gain
    (concat minus expression) computed separately WITHIN each protocol.
  - Nothing here is a claim about any published method's performance. It is a
    measurement of what a protocol choice is worth on this task.

HOW TO LAUNCH IT, which is not a style note. This stage runs for roughly an hour.
On 2026-11-25 a run was launched with `nohup python3 ... &` from a sandboxed
shell; that shell exited after the launch and the run was killed about fifteen
minutes in, having written one line of its second arm and no artifact. Nothing
reported a failure - the log simply stopped. `ps` and `pgrep` cannot see these
processes in this sandbox, so LOG FRESHNESS IS THE ONLY LIVENESS SIGNAL, and a
watcher that waits only for the output file cannot tell a dead run from a slow
one: it must also give up on a stale log. Launch this as a tracked background
command, never with nohup, and if you watch it, watch for staleness as well as
for the artifact.
"""
import csv, importlib.util, json, os, sys
import warnings, argparse

# --------------------------------------------------------- bit reproducibility
# WHY THIS IS HERE AND NOT FURTHER DOWN. These variables are read by the BLAS
# library when NumPy is imported, so they must be set BEFORE that import or they
# have no effect at all.
#
# Measured 2026-11-24. Two runs of this script, identical code, identical seeds,
# differing only in thread count, disagreed on ONE patient out of 509 on ONE of
# five seeds: five-class concatenation accuracy 0.8605 against 0.8585 on seed 0,
# moving the reported mean from 0.8589 to 0.8585 and the protocol cost from
# +0.0180 to +0.0176. The cause is reduction order in multithreaded matrix
# products, which perturbs the L-BFGS trajectory enough to flip one borderline
# sample's predicted class. Nothing about the finding changes, and a number that
# moves with the core count of the machine is still not reproducible.
#
# The default is therefore ONE thread, which is bit-reproducible on any machine
# with the same package versions rather than only on a machine with the same
# number of cores. Override with PROTOCOL_COST_THREADS for a faster exploratory
# run, and the value is recorded in the artifact so a reader can tell which kind
# of run they are holding.
THREADS = os.environ.get("PROTOCOL_COST_THREADS", "1")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS
import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression

CONVERGENCE_WARNINGS = {"count": 0}
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import f_classif
from sklearn.metrics import roc_auc_score, accuracy_score, f1_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)

spec = importlib.util.spec_from_file_location("gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc18)
GATES = gc18.GATES
chunked_top_variance = gc18.chunked_top_variance

OUT = os.path.join(ROOT, "results", "32_protocol_cost"); os.makedirs(OUT, exist_ok=True)
CFG = json.load(open(os.path.join(ROOT, "config", "paths.json")))
if "pam50_full" in CFG["external"]:
    sys.exit("refusing: config still exposes external.pam50_full; that derived file is "
             "deprecated as a label source under refusal 26")

# --------------------------------------------------------------------------- run identity
# WHY THIS EXISTS. This stage used to write one fixed path, results/32_protocol_cost/
# PROTOCOL_COST.json. On 2026-11-24 a background shell launched hours earlier was
# still running an older version of this file and, at 19:14, overwrote the converged
# 18:24 run whose values had already been reported in the manuscript. Nothing in the
# programme noticed, because the path was the same. Three changes prevent a repeat:
#   * every run writes PROTOCOL_COST_<tag>.json and nothing else;
#   * a run REFUSES to start if its own output already exists;
#   * which run is reported is an explicit decision recorded in REPORTED.txt, which
#     stage 33 reads. A late process can no longer promote itself to "the result".
_ap = argparse.ArgumentParser(description="protocol cost: random ungrouped vs site-grouped")
_ap.add_argument("--tag", required=True,
                 help="run identity, e.g. lbfgs5_s5; output is PROTOCOL_COST_<tag>.json")
_ap.add_argument("--seeds", type=int, default=5,
                 help="repeats of protocol A (the literature reports 5 or 10)")
_ap.add_argument("--estimator", choices=["split", "saga"], default="split",
                 help="split: L2 lbfgs for five-class, elastic-net saga for binary "
                      "(the reported configuration). saga: elastic-net saga for BOTH, "
                      "which is Gate C's estimator throughout and much slower.")
_ap.add_argument("--max-iter", type=int, default=20000)
# LABEL SOURCE IS REQUIRED AND HAS NO DEFAULT. Every subtype number in this
# programme was for weeks read from an artifact scored on a derived annotation
# that drops 116 of 1,097 primary tumours, while the verified PanCanAtlas table
# sat on disk; one claim crossed its threshold when the two were compared. A
# default here would let the next run inherit that choice silently, so the
# choice must be typed on the command line and is written into the artifact.
_ap.add_argument("--label-source", choices=["pancan", "derived"], required=True,
                 help="pancan: the verified PanCanAtlas TCGASubtype.20170308 table, "
                      "which labels all 528 of the cohort (basal-like 88). This is the "
                      "citable source (refusal 26). derived: sample_annotation.tsv's "
                      "PAM50 column, which labels 509 (basal-like 86) and is kept ONLY "
                      "to reproduce an earlier run; it may not be reported.")
ARGS = _ap.parse_args()
OUTFILE = os.path.join(OUT, f"PROTOCOL_COST_{ARGS.tag}.json")
if os.path.exists(OUTFILE):
    print(f"refusing: {OUTFILE} already exists. Outputs in this programme are immutable; "
          f"choose another --tag.", file=sys.stderr)
    sys.exit(3)
print(f"run tag {ARGS.tag}  estimator {ARGS.estimator}  seeds {ARGS.seeds}  "
      f"max_iter {ARGS.max_iter}  blas_threads {THREADS}\noutput {OUTFILE}\n", flush=True)
H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))
SEEDS = list(range(ARGS.seeds))   # the literature reports 5 or 10 random splits
KFEAT = GATES["univariate_top_per_modality"]

imap = json.load(open(os.path.join(H, "project1_index_map.json")))
cohort = imap["cohort_order"]; n = len(cohort)
ann = {r["patient"]: r for r in csv.DictReader(open(os.path.join(H, "sample_annotation.tsv")), delimiter="\t")}
fold = {r["patient"]: int(r["fold"]) for r in csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
site_folds = np.array([fold[p] for p in cohort])
print(f"cohort {n} patients; site-grouped folds {sorted(set(site_folds))}")

K = GATES["variance_prefilter_per_modality"]
MOD = {}
for name, fn, key in [("expression", "expression_tumor.npy", "expression_tumor"),
                      ("methylation", "methylation_tumor.npy", "methylation_tumor"),
                      ("cnv", "cnv_tumor_ploidy_log2.npy", "cnv_tumor_ploidy_log2"),
                      ("mutation", "mutation_tumor.npy", "mutation_tumor")]:
    ci = np.array(imap["maps"][key]["cohort_column_indices"])
    X, _ = chunked_top_variance(os.path.join(P1, fn), ci, K)
    MOD[name] = X; print(f"  {name:12s} {X.shape}")
for name, fn in [("mirna", "mirna_tumor.npy"), ("rppa", "protein_rppa_tumor.npy")]:
    a = np.load(os.path.join(H, fn))
    v = np.nanvar(a, axis=1); v[~np.isfinite(v)] = -1
    keep = np.argsort(-v)[:min(K, a.shape[0])]; keep.sort()
    MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
    print(f"  {name:12s} {MOD[name].shape}")

# ---- the subtype label, from the source named on the command line
if ARGS.label_source == "derived":
    pam = np.array([ann[p]["pam50"] for p in cohort])
    LABEL_PATH = os.path.join(H, "sample_annotation.tsv")
    LABEL_MD5 = None
else:
    import gzip, hashlib
    _lp = CFG["external"]["pam50_pancanatlas_verified"]
    if not os.path.isabs(_lp):
        _lp = os.path.join(ROOT, _lp)
    if not os.path.exists(_lp):
        sys.exit(f"refusing: verified subtype table absent at {_lp}; this stage will not "
                 "fall back to the derived annotation (refusal 26)")
    LABEL_PATH = os.path.relpath(_lp, ROOT)
    LABEL_MD5 = hashlib.md5(open(_lp, "rb").read()).hexdigest()
    if LABEL_MD5 != "b1d07433e6009878ef2d3a14526535cb":
        sys.exit(f"refusing: {LABEL_PATH} has md5 {LABEL_MD5}, not the verified "
                 "b1d07433e6009878ef2d3a14526535cb recorded when G5 closed")
    _call = {}
    with gzip.open(_lp, "rt") as _fh:
        _hd = [c.strip().lower() for c in _fh.readline().rstrip("\n").split("\t")]
        _si = _hd.index("sampleid") if "sampleid" in _hd else 0
        _ti = _hd.index("subtype_selected")
        for _ln in _fh:
            _f = _ln.rstrip("\n").split("\t")
            if len(_f) <= max(_si, _ti):
                continue
            _sid, _sub = _f[_si], _f[_ti].strip()
            if not _sub.startswith("BRCA.") or len(_sid) < 15 or _sid[13:15] != "01":
                continue
            _call[_sid[:12]] = _sub.replace("BRCA.", "BRCA_")
    pam = np.array([_call.get(p, "NO_CALL") for p in cohort])
    _miss = int((pam == "NO_CALL").sum())
    if _miss:
        sys.exit(f"refusing: the verified table leaves {_miss} of {n} cohort patients "
                 "unlabelled. It labelled all 528 when G5 closed, so a gap here means "
                 "the cohort or the table changed and the two no longer correspond.")
    print(f"label source: {LABEL_PATH} (md5 {LABEL_MD5}), all {n} labelled")
keep5 = pam != "NO_CALL"
classes = sorted(set(pam[keep5]))
print(f"\n5-class endpoint: {len(classes)} classes {classes}")
for c in classes:
    print(f"    {c:16s} {(pam[keep5]==c).sum()}")
y5 = np.array([classes.index(v) if k else -1 for v, k in zip(pam, keep5)])
ybin = np.where(pam == "BRCA_Basal", 1, 0).astype(float); ybin[pam == "NO_CALL"] = np.nan
print(f"binary endpoint: basal-like {int(np.nansum(ybin))} of {int((~np.isnan(ybin)).sum())}")

def prep(Xtr, Xte):
    med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
    A = np.where(np.isfinite(Xtr), Xtr, med); B = np.where(np.isfinite(Xte), Xte, med)
    sc = StandardScaler().fit(A)
    return sc.transform(A), sc.transform(B)

def anova_top(X, y, k):
    """ANOVA F pre-screen INSIDE the training fold. HyperTMO uses the same statistic
    but applies it at dataset level; here it is refit per fold, which is the point."""
    if X.shape[1] <= k:
        return np.arange(X.shape[1])
    Xf = np.where(np.isfinite(X), X, 0.0)
    with np.errstate(all="ignore"):
        F, _ = f_classif(Xf, y)
    F[~np.isfinite(F)] = -1
    return np.argsort(-F)[:k]

def MODEL(seed, multi):
    """Two estimators, each applied IDENTICALLY under both protocols.

    Binary arm: elastic-net logistic with exactly Gate C's hyperparameters, so the
    site-grouped value here is continuous with the value reported there (0.9971 on
    the verified label; stage 18's 0.9972 is superseded and its own report forbids
    publishing it).

    Five-class arm: L2 multinomial logistic with lbfgs. The elastic-net saga solver
    does not finish this task at 3,000 concatenated features in reasonable time, and
    the quantity of interest is a DIFFERENCE BETWEEN TWO PROTOCOLS under one fixed
    estimator, not an absolute accuracy, so the estimator need not match Gate C's -
    it need only be the same in both arms, which it is. Stated here rather than
    left for a reader to discover.
    """
    if multi and ARGS.estimator == "split":
        return LogisticRegression(penalty="l2", C=0.1, solver="lbfgs",
                                  max_iter=ARGS.max_iter, tol=1e-6, random_state=seed)
    # --estimator saga uses Gate C's estimator for the five-class task as well, which is
    # the sensitivity check on whether the protocol cost depends on the estimator.
    return LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=0.1, solver="saga",
                              max_iter=ARGS.max_iter, tol=1e-5, random_state=seed)

def run(mods, y, fold_vec, multi, seed=0):
    m = (y >= 0) if multi else ~np.isnan(y)
    yy = y[m]; ff = fold_vec[m]
    pred = np.full(len(yy), -1)
    prob = np.full(len(yy), np.nan)
    for f in sorted(set(ff)):
        tr, te = ff != f, ff == f
        if te.sum() == 0 or len(set(yy[tr])) < 2: continue
        Atr, Ate = [], []
        for nm in mods:
            Xm = mods[nm][m]
            sel = anova_top(Xm[tr], yy[tr], KFEAT)
            a, b = prep(Xm[tr][:, sel], Xm[te][:, sel])
            Atr.append(a); Ate.append(b)
        A, B = np.hstack(Atr), np.hstack(Ate)
        mdl = MODEL(seed, multi)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always", ConvergenceWarning)
            mdl.fit(A, yy[tr])
            CONVERGENCE_WARNINGS["count"] += sum(
                1 for x in w if issubclass(x.category, ConvergenceWarning))
        pred[te] = mdl.predict(B)
        if not multi:
            prob[te] = mdl.predict_proba(B)[:, 1]
    ok = pred >= 0
    if multi:
        return {"accuracy": round(float(accuracy_score(yy[ok], pred[ok])), 4),
                "macro_f1": round(float(f1_score(yy[ok], pred[ok], average="macro")), 4),
                "weighted_f1": round(float(f1_score(yy[ok], pred[ok], average="weighted")), 4),
                "n_scored": int(ok.sum())}
    o = ~np.isnan(prob)
    return {"auroc": round(float(roc_auc_score(yy[o], prob[o])), 4),
            "accuracy": round(float(accuracy_score(yy[o], pred[o])), 4),
            "n_scored": int(o.sum())}

ARMS = {"expression_alone": {"expression": MOD["expression"]},
        "six_modality_concat": {k: MOD[k] for k in
            ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]}}

RES = {}
for task, y, multi in [("pam50_5class", y5, True), ("basal_vs_rest", ybin, False)]:
    RES[task] = {}
    for arm, mods in ARMS.items():
        # --- Protocol A: random ungrouped, the literature's protocol, SEEDS repeats
        A = []
        print(f"   [{task} | {arm}] protocol A, {len(SEEDS)} random splits", flush=True)
        for s in SEEDS:
            rng = np.random.default_rng(20261124 + s)
            rf = rng.permutation(n) % 5
            A.append(run(mods, y, rf, multi, seed=s))
            print(f"      seed {s} done: {A[-1]}", flush=True)
        keys = [k for k in A[0] if k != "n_scored"]
        agg = {k: {"mean": round(float(np.mean([a[k] for a in A])), 4),
                   "sd": round(float(np.std([a[k] for a in A], ddof=1)), 4),
                   "min": round(float(np.min([a[k] for a in A])), 4),
                   "max": round(float(np.max([a[k] for a in A])), 4)} for k in keys}
        # --- Protocol B: site-grouped, whole sites held out, ours
        print(f"   [{task} | {arm}] protocol B, site-grouped", flush=True)
        B = run(mods, y, site_folds, multi, seed=0)
        RES[task][arm] = {
            "protocol_A_random_ungrouped": {"per_seed": A, "aggregate": agg,
                "n_seeds": len(SEEDS),
                "note": "the protocol used by all five published frameworks and by both "
                        "same-metric comparators; none of them names a grouping variable"},
            "protocol_B_site_grouped": B,
            "protocol_cost_A_minus_B": {k: round(agg[k]["mean"] - B[k], 4) for k in keys},
        }
        print(f"\n[{task} | {arm}]")
        for k in keys:
            print(f"   {k:12s} random {agg[k]['mean']:.4f} +/- {agg[k]['sd']:.4f}   "
                  f"site-grouped {B[k]:.4f}   cost {agg[k]['mean']-B[k]:+.4f}")

# ---- the integration gain, computed WITHIN each protocol
GAIN = {}
for task in RES:
    e, c = RES[task]["expression_alone"], RES[task]["six_modality_concat"]
    keys = list(e["protocol_cost_A_minus_B"].keys())
    GAIN[task] = {
      "under_random_ungrouped": {k: round(c["protocol_A_random_ungrouped"]["aggregate"][k]["mean"]
                                          - e["protocol_A_random_ungrouped"]["aggregate"][k]["mean"], 4) for k in keys},
      "under_site_grouped": {k: round(c["protocol_B_site_grouped"][k]
                                      - e["protocol_B_site_grouped"][k], 4) for k in keys},
    }
    GAIN[task]["gain_change_when_grouping"] = {
        k: round(GAIN[task]["under_site_grouped"][k] - GAIN[task]["under_random_ungrouped"][k], 4)
        for k in keys}
    print(f"\n=== integration gain, {task} (six-modality concat minus expression alone) ===")
    for k in keys:
        print(f"   {k:12s} random {GAIN[task]['under_random_ungrouped'][k]:+.4f}   "
              f"site-grouped {GAIN[task]['under_site_grouped'][k]:+.4f}")

V = {"stage": 32, "what": "what the validation protocol is worth on this task",
     "why": "the head-to-head census found that all five published frameworks and both "
            "same-metric comparators resample by patient and name no grouping variable; "
            "this measures the difference between two of our own numbers under the two "
            "protocols, which needs no cross-study comparability caveat",
     "run_tag": ARGS.tag, "estimator_mode": ARGS.estimator,
     "max_iter": ARGS.max_iter, "blas_threads": THREADS,
     "reproducibility_note": "blas_threads is pinned because thread count changes reduction order in matrix products and moved one of 509 predicted labels on one of five seeds, which moved the five-class concatenation protocol cost from +0.0180 to +0.0176. A run at blas_threads=1 is bit-reproducible on any machine with the same package versions.",
     "cohort_n": n, "classes": classes, "n_seeds_random_protocol": len(SEEDS),
     "features_per_modality": KFEAT, "variance_prefilter": K,
     "feature_selection": "ANOVA F, refit inside every training fold",
     "results": RES, "integration_gain": GAIN,
     "label_source": ARGS.label_source,
     "label_source_path": LABEL_PATH,
     "label_source_md5": LABEL_MD5,
     "n_labelled": int((pam != "NO_CALL").sum()),
     "n_basal_like": int((pam == "BRCA_Basal").sum()),
     "label_source_note": (
        "pancan: the verified PanCanAtlas TCGASubtype.20170308 table, which labels all "
        "528 of the cohort, basal-like 88. This is the citable source and the one Gate C "
        "amended used (stage 20), where expression alone gives 0.9971. "
        "derived: results/01_harmonise/sample_annotation.tsv's PAM50 column, which labels "
        "509 of 528, basal-like 86, and is DEPRECATED as a label source under refusal 26 "
        "because it silently drops 116 of the 1,097 primary tumours by a rule no file on "
        "disk reproduces. A run on the derived source is a reproduction of an earlier run "
        "and MAY NOT BE REPORTED; stage 33 refuses it. The difference between the two "
        "protocols would be defensible on either source, because the labels present are "
        "verified identical and what the derived file loses is coverage - but a paper that "
        "quotes one number from one source and the rest from another makes a reader "
        "reconcile two cohorts, so the whole paper sits on the verified table. "
        "Earlier copies of this note called 0.9972 the published value for expression "
        "alone; that number came from stage 18, whose own report forbids publishing it, "
        "and the citable value is 0.9971."),
     "estimators": {"binary": "elastic-net logistic, l1_ratio 0.5, C 0.1, saga - Gate C's "
                    "hyperparameters exactly, so the site-grouped binary value is continuous "
                    "with the value reported there - 0.9971 on the verified label, stage 20 "
                    "amended; stage 18's 0.9972 is superseded",
                    "five_class": ("L2 multinomial logistic, C 0.1, lbfgs. Differs from Gate C "
                    "because saga is far slower at 3,000 features; the quantity of interest is a "
                    "difference between protocols under one fixed estimator, and the estimator is "
                    "identical in both arms" if ARGS.estimator == "split" else
                    "elastic-net logistic, l1_ratio 0.5, C 0.1, saga - Gate C's estimator for the "
                    "five-class task too, run as the sensitivity check on whether the protocol "
                    "cost depends on the estimator")},
     "convergence_warnings": CONVERGENCE_WARNINGS["count"],
     # The cap is INTERPOLATED, not typed. It was typed as "max_iter=20000" while
     # --max-iter is a free parameter, so any run at another cap emitted an
     # artifact whose note contradicted its own max_iter field - and this note is
     # the one sentence an auditor reads to learn whether the zero-warning count
     # was earned at an adequate cap. The earlier version of this stage did
     # interpolate it (PROTOCOL_COST_maxiter1500_NONCONVERGED.json reads
     # "at max_iter=1500"), so the literal was a regression.
     "convergence_note": (f"Number of scikit-learn ConvergenceWarnings raised across all fits at "
        f"max_iter={ARGS.max_iter}. Recorded rather than suppressed: a non-converged fit would "
        "make a protocol difference uninterpretable, so if this count is non-zero the comparison "
        "is re-run at a higher iteration cap before any value is reported."),
     "what_this_is_not": "not a comparison against any published method's performance. "
                         "No published number appears in this artifact."}
json.dump(V, open(OUTFILE, "w"), indent=2)
print(f"\nwritten: {OUTFILE}")
print(f"convergence warnings: {CONVERGENCE_WARNINGS['count']}  "
      f"({'reportable' if CONVERGENCE_WARNINGS['count'] == 0 else 'NOT REPORTABLE, raise the cap'})")
print("this run is NOT the reported one until its tag is written into "
      f"{os.path.join(OUT, 'REPORTED.txt')}; stage 33 reads that pointer, not this file.")
