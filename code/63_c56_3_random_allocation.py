#!/usr/bin/env python3
"""
Project 2, stage 63 - CONTROL C56-3, THE RANDOM-ALLOCATION REFERENCE DISTRIBUTION.

Pre-registered at docs/C56_3_PREREG_2026-11-30.md, written and timestamped BEFORE
any allocation was drawn, and reviewed by pre-registration record 34 before this ran.
Route M2 of pre-registration record 32. Writes beside results/56_matched_budget/ and
edits nothing there.

THE ESTIMAND, ONCE
------------------
Where does the pooled rule's accuracy sit inside the distribution of accuracies
obtained by allocating the SAME total budget of 500 features across the same six
layers in ways that were NOT chosen by looking at the outcome across layers, on
the SAME partitions, with everything else held as stage 56 held it?

WHY IT MATTERS
--------------
The amended G6 census retrieved a published null in omics - arXiv:2601.00050
compares two allocations of a 1,300-feature budget over four omics layers and
cannot distinguish an informed allocation from equal budgets or from random
subsets of the same size. If this cohort behaves the same way, the manuscript's
central reading is wrong and no number already measured would reveal it.

WHAT THIS CONTROL CANNOT ESTABLISH
----------------------------------
That any allocation is preferable to any other. The oracle bound forbids it: a
leaky 12-cell oracle gains +0.0022 (paired sd 0.0038) over the transcriptome at
b = 500 against a noise floor of epsilon = 0.0162. This control cannot overturn
that and is not an attempt to. Nor does it say any budget is right. Nor anything
about another cohort, estimator, endpoint or selection statistic. Nor anything
about cells: no reagent exists and nothing was assayed.

THREE REFERENCE DISTRIBUTIONS
-----------------------------
  N1 CONDITIONAL (primary)  - expression frozen at the pooled rule's own per-fold
                              count; the rest split at random over five layers.
  N2 UNCONDITIONAL (context)- all six layers at random.
  N3 RANDOM-SUBSET          - allocation held at the pooled composition, the
                              features WITHIN each layer drawn at random. This
                              tests the RANKING step, not the allocation step,
                              and is included for comparability with the
                              published null.

REPORTING RULES, BINDING
------------------------
Position is "exceeds m of K", with K printed beside it. Never an interpolated
percentile. Every arm-versus-null difference carries its own paired spread.
epsilon = 0.0162 is printed beside every difference and a difference below it is
not resolvable wherever it sits in the null. The capacity-binding count and
every K are printed, so no coverage bound is silent.

Usage:  python3 code/63_c56_3_random_allocation.py
"""
from __future__ import annotations

import os
import sys

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

import csv
import datetime
import gzip
import hashlib
import importlib.util
import json
import time
import warnings

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import f_classif
from sklearn.metrics import accuracy_score, f1_score

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "63_c56_3_random_allocation")
PARTS = os.path.join(OUT, "partials")
if os.path.exists(os.path.join(OUT, "C56_3.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr)
    sys.exit(3)
os.makedirs(OUT, exist_ok=True)
os.makedirs(PARTS, exist_ok=True)

# EXECUTION TOPOLOGY, and why it changes no number. This machine reaps a background
# job at about 700 s and caps a foreground call at 600 s, while one partition of
# this control costs about 707 s and there are 21 of them. The stage therefore
# runs ONE partition per process, selected by argv, and writes a partial artifact;
# code/63r_c56_3_reduce.py assembles them and performs the adjudication. Every
# draw's seed is "seed_base + 1000 * partition_index + draw_index + a
# per-distribution offset", which depends only on the partition index and the
# draw index, so splitting by partition is BIT-IDENTICAL to one sequential run.
# No pre-registered quantity, threshold, K or partition is altered.
ONLY = None
if len(sys.argv) > 1:
    ONLY = int(sys.argv[1])

PREREG = os.path.join(ROOT, "docs", "C56_3_PREREG_2026-11-30.md")
SRC56 = os.path.join(ROOT, "results", "56_matched_budget", "MATCHED_BUDGET.json")

spec = importlib.util.spec_from_file_location(
    "gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gc18)
GATES18 = gc18.GATES
chunked_top_variance = gc18.chunked_top_variance

LAYERS = ["expression", "methylation", "cnv", "mutation", "mirna", "rppa"]

C = {
    "prereg": "docs/C56_3_PREREG_2026-11-30.md",
    "criteria_fixed_by": "pre-registration record 34, before this stage ran",
    "budget": 500,
    "layers": LAYERS,
    "variance_prefilter_per_modality": GATES18["variance_prefilter_per_modality"],
    "K_N1_conditional": 200,
    "K_N1a_restricted_coprimary": 200,
    "K_N2_unconditional": 200,
    "K_N3_random_subset": 100,
    "dirichlet_alpha": 1.0,
    "integerisation": "largest remainder, so the counts sum to the budget exactly",
    "capacity_rule": ("a draw exceeding a layer's prefiltered column count is truncated at it "
                      "and the excess redistributed by largest remainder among layers still "
                      "below capacity; the number of draws in which any bound binds is counted"),
    "seed_rule": "20261130 + 1000 * partition_index + draw_index",
    "seed_base": 20261130,
    "protocol_A_seed_base": 20261124,
    "n_protocol_A_draws": 20,
    "max_iter": 20000,
    "noise_floor_epsilon": 0.0162,
    "central_interval": ("the floor(0.025 K)-th and ceil(0.975 K)-th order statistics, so "
                         "the rule survives N3's K = 100"),
    "position_reporting": ("three-state in order statistics of K: OUTSIDE_HIGH if the value "
                           "exceeds at least ceil(0.975 K) draws, OUTSIDE_LOW if it exceeds at "
                           "most floor(0.025 K) - 1, else INSIDE. m counts draws STRICTLY "
                           "BELOW the value and the exact-tie count is printed beside it, "
                           "because accuracy lives on a 1/528 lattice and ties are guaranteed. "
                           "Never an interpolated percentile."),
    "adjudication_unit": "protocol_B_site_grouped alone; no other partition may select a cell",
    "concordance_rule": ("the 20 protocol-A partitions are CONCORDANT if at least 18 of 20 "
                         "fall in the same three-state class as the adjudicated verdict; "
                         "otherwise DISCORDANT, and the discordance is itself the result"),
    "concordance_threshold": 18,
    "selection_operator": ("ANOVA F computed on the PREPARED block (prep then f_classif), "
                           "i.e. run_P's statistic and NOT run_E's. One operator governs N1, "
                           "N1a, N2, N3, arm P's twin and every reference point."),
    "amendment": "docs/C56_3_PREREG_AMENDMENT_1_2026-11-30.md (pre-registration record 34)",
    "capacity_count_is_an_invariant_not_a_criterion": (
        "at b = 500 only rppa can bind and only above 487; under N1 and N1a its share comes "
        "from a free budget of about 200 so binding is arithmetically impossible, and under "
        "N2 it has probability about 1.2e-8 per draw. The count is printed as an invariant "
        "and no coverage claim rests on it."),
    "fixture_arm_T_b500_site": 0.8958,
    "fixture_arm_E_b500_site": 0.8447,
    "fixture_arm_P_b500_site": 0.9053,
    "label_md5": "b1d07433e6009878ef2d3a14526535cb",
    "advance_predictions": {
        "pooled_rule_INSIDE_N1_on_the_adjudication_unit": True,
        "equal_rule_above_N2_median": True,
        "predicted_cell": "B",
        "N3_far_below_the_rule": True,
        "N1a_residual_is_11_to_14_features_of_500": (
            "under 3 % of the budget, so the narrowest reading of the open question is very "
            "likely unresolvable against eps = 0.0162 BY CONSTRUCTION; if that is what comes "
            "back it is the pre-registered finding, not a failure"),
        "N1_does_not_contain_the_rules_own_strategy": (
            "arm P gives methylation 0.928-0.949 of the free budget, which under Dirichlet(1) "
            "on five components has probability about 1.2e-5 per draw"),
    },
}


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()[:16]


def largest_remainder(weights, total):
    """Integerise `weights` (summing to 1) to counts summing exactly to `total`."""
    raw = np.asarray(weights, dtype=float) * total
    base = np.floor(raw).astype(int)
    rem = total - int(base.sum())
    if rem > 0:
        order = np.argsort(-(raw - base))
        for i in range(rem):
            base[order[i % len(base)]] += 1
    return base


def apply_capacity(counts, caps):
    """Truncate at per-layer capacity and redistribute the excess by largest
    remainder among layers still below capacity. Returns (counts, bound_binds)."""
    counts = counts.astype(int).copy()
    caps = np.asarray(caps, dtype=int)
    binds = bool((counts > caps).any())
    guard = 0
    while True:
        over = counts > caps
        if not over.any():
            break
        excess = int((counts[over] - caps[over]).sum())
        counts[over] = caps[over]
        room = caps - counts
        free = room > 0
        if not free.any() or excess == 0:
            break
        w = room[free].astype(float) / room[free].sum()
        add = largest_remainder(w, excess)
        idx = np.where(free)[0]
        counts[idx] += add
        guard += 1
        if guard > 50:
            break
    return counts, binds


def main() -> int:
    t0 = time.time()
    # ---------------- cohort, labels, partitions --------------------------
    H = os.path.join(ROOT, "results", "01_harmonise")
    P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))
    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]
    n = len(cohort)
    fprim = {r["patient"]: int(r["fold"]) for r in
             csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    site = np.array([fprim[p] for p in cohort])

    PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    md5 = hashlib.md5(open(PCA, "rb").read()).hexdigest()
    if md5 != C["label_md5"]:
        print(f"refusing: label md5 {md5} is not the verified one", file=sys.stderr)
        return 3
    call = {}
    with gzip.open(PCA, "rt", errors="replace") as fh:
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
        print("refusing: unlabelled cohort patients", file=sys.stderr)
        return 3
    classes = sorted(set(pam))
    y = np.array([classes.index(v) for v in pam])

    # ---------------- the six layers -------------------------------------
    K = C["variance_prefilter_per_modality"]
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
        v = np.nanvar(a, axis=1)
        v[~np.isfinite(v)] = -1
        keep = np.argsort(-v)[:min(K, a.shape[0])]
        keep.sort()
        MOD[name] = np.asarray(a[keep, :], dtype=np.float32).T
        print(f"  {name:12s} {MOD[name].shape}", flush=True)
    CAPS = np.array([MOD[nm].shape[1] for nm in LAYERS], dtype=int)
    print("  capacities:", dict(zip(LAYERS, CAPS.tolist())), flush=True)

    def prep(a, b):
        med = np.nanmedian(a, axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isfinite(a), a, med)
        B = np.where(np.isfinite(b), b, med)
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
                               max_iter=C["max_iter"], tol=1e-6, random_state=0)
        m.fit(Atr, ytr)
        pred[te] = m.predict(Ate)

    def score(pred):
        ok = pred >= 0
        return {"accuracy": round(float(accuracy_score(y[ok], pred[ok])), 4),
                "macro_f1": round(float(f1_score(y[ok], pred[ok], average="macro")), 4)}

    # ---------------- the per-partition cache ----------------------------
    def build_cache(folds):
        """Per fold, per layer: prepared train/test blocks, plus TWO F orderings -
        one from the RAW columns (which is what stage 56's run_E uses) and one
        from the PREPARED columns (which is what its run_P pools). They should
        agree, because ANOVA F is per column and invariant to a positive
        per-column affine transform, but the two paths impute differently, so
        this stage MEASURES the agreement instead of assuming it."""
        cache = {}
        for f in sorted(set(folds)):
            tr, te = folds != f, folds == f
            lay = {}
            for nm in LAYERS:
                raw_tr = MOD[nm][tr]
                a, c = prep(raw_tr, MOD[nm][te])
                lay[nm] = {
                    "A": a, "B": c,
                    "order_raw": np.argsort(-fstat(raw_tr, y[tr])),
                    "order_prepared": np.argsort(-fstat(a, y[tr])),
                    "F_prepared": fstat(a, y[tr]),
                }
            cache[f] = {"tr": tr, "te": te, "lay": lay}
        return cache

    def run_alloc(cache, counts, folds, order_key="order_prepared", rng=None):
        """Fit a per-layer allocation. `counts` is either one vector applied to every
        fold, or a list of per-fold vectors. The selection operator is AMENDMENT A1's:
        ANOVA F on the PREPARED block (order_prepared), never run_E's raw-block F.
        If rng is given, the columns WITHIN each layer are drawn uniformly from the
        prepared block instead of taken by F - that is N3, and only the ranking step
        differs from arm P."""
        pred = np.full(n, -1)
        per_fold = isinstance(counts, (list, tuple)) and not np.isscalar(counts[0])
        for fi, (f, cf) in enumerate(cache.items()):
            cnt = counts[fi] if per_fold else counts
            Atr, Ate = [], []
            for i, nm in enumerate(LAYERS):
                k = int(cnt[i])
                if k <= 0:
                    continue
                L = cf["lay"][nm]
                if rng is None:
                    sel = L[order_key][:k]
                else:
                    sel = rng.choice(L["A"].shape[1], size=min(k, L["A"].shape[1]),
                                     replace=False)
                Atr.append(L["A"][:, sel])
                Ate.append(L["B"][:, sel])
            if not Atr:
                continue
            fit_predict(np.hstack(Atr), np.hstack(Ate), y[cf["tr"]], pred, cf["te"])
        return score(pred)

    def run_pooled(cache):
        """Stage 56's arm P: pool every prepared column, take the top-b by
        in-fold ANOVA F. Returns (score, per-fold composition)."""
        pred = np.full(n, -1)
        comp = []
        owner = np.concatenate([np.full(MOD[nm].shape[1], i)
                                for i, nm in enumerate(LAYERS)])
        for f, cf in cache.items():
            Ptr = np.hstack([cf["lay"][nm]["A"] for nm in LAYERS])
            Pte = np.hstack([cf["lay"][nm]["B"] for nm in LAYERS])
            Fp = np.concatenate([cf["lay"][nm]["F_prepared"] for nm in LAYERS])
            sel = np.argsort(-Fp)[:min(C["budget"], Ptr.shape[1])]
            comp.append([int((owner[sel] == i).sum()) for i in range(len(LAYERS))])
            fit_predict(Ptr[:, sel], Pte[:, sel], y[cf["tr"]], pred, cf["te"])
        return score(pred), comp

    # AMENDMENT A2: ONE Dirichlet proportion vector per (partition, draw), re-scaled
    # to each fold's own free budget and integerised PER FOLD. Five independent
    # per-fold draws are NOT what this control draws - that would narrow the null's
    # allocation component by about sqrt(5).
    FROZEN = {"N1": [0], "N1a": [0, 2, 3]}     # layer indices held at the rule's own counts

    def draw_vectors(rng, kind, comp):
        """Return (list of per-fold count vectors, proportion vector, any_bind).
        comp is the rule's own per-fold composition, shape (n_folds, 6)."""
        frozen = FROZEN[kind]
        free_idx = [i for i in range(len(LAYERS)) if i not in frozen]
        w = rng.dirichlet(np.ones(len(free_idx)) * C["dirichlet_alpha"])
        out, binds = [], False
        for f in range(comp.shape[0]):
            cnt = np.zeros(len(LAYERS), dtype=int)
            for i in frozen:
                cnt[i] = int(comp[f, i])
            free = C["budget"] - int(cnt.sum())
            if free < 0:
                free = 0
            cnt[free_idx] = largest_remainder(w, free)
            cnt, b = apply_capacity(cnt, CAPS)
            binds = binds or b
            out.append(cnt)
        return out, w, binds

    def draw_unconditional_vectors(rng, n_folds):
        w = rng.dirichlet(np.ones(len(LAYERS)) * C["dirichlet_alpha"])
        cnt, b = apply_capacity(largest_remainder(w, C["budget"]), CAPS)
        return [cnt] * n_folds, w, b

    # ---------------- the partitions -------------------------------------
    partitions = [("protocol_B_site_grouped", site)]
    for sd in range(C["n_protocol_A_draws"]):
        rr = np.random.default_rng(C["protocol_A_seed_base"] + sd)
        partitions.append((f"protocol_A_draw_{sd}", rr.permutation(n) % 5))

    src56 = json.load(open(SRC56))
    PER = {}
    FIX = []
    binds_total = 0

    for pidx, (pname, folds) in enumerate(partitions):
        if ONLY is not None and pidx != ONLY:
            continue
        pp = os.path.join(PARTS, "partition_%02d.json" % pidx)
        if os.path.exists(pp):
            print("  %-24s already done, skipping" % pname, flush=True)
            continue
        tc = time.time()
        cache = build_cache(folds)
        s_pool, comp = run_pooled(cache)
        comp = np.array(comp)

        # ---- the twin identity, MEASURED under the declared operator (A6) ----
        pred_prep = np.full(n, -1)
        pred_raw = np.full(n, -1)
        symdiff_prep, symdiff_raw = [], []
        off = np.cumsum([0] + [MOD[nm].shape[1] for nm in LAYERS])
        for j, (f, cf) in enumerate(cache.items()):
            cnt = comp[j]
            for key, pr in (("order_prepared", pred_prep), ("order_raw", pred_raw)):
                Atr, Ate = [], []
                for i, nm in enumerate(LAYERS):
                    k = int(cnt[i])
                    if k <= 0:
                        continue
                    L = cf["lay"][nm]
                    sel = L[key][:k]
                    Atr.append(L["A"][:, sel])
                    Ate.append(L["B"][:, sel])
                fit_predict(np.hstack(Atr), np.hstack(Ate), y[cf["tr"]], pr, cf["te"])
            Fp = np.concatenate([cf["lay"][nm]["F_prepared"] for nm in LAYERS])
            pooled_sel = set(np.argsort(-Fp)[:C["budget"]].tolist())
            for key, store in (("order_prepared", symdiff_prep), ("order_raw", symdiff_raw)):
                per_layer = {}
                allsel = set()
                for i, nm in enumerate(LAYERS):
                    k = int(cnt[i])
                    ss = set((cf["lay"][nm][key][:k] + off[i]).tolist()) if k > 0 else set()
                    pooled_in_layer = {x for x in pooled_sel if off[i] <= x < off[i + 1]}
                    per_layer[nm] = len(ss ^ pooled_in_layer)
                    allsel |= ss
                store.append({"total": len(pooled_sel ^ allsel), "by_layer": per_layer})
        s_twin_prep = score(pred_prep)
        s_twin_raw = score(pred_raw)

        # ---- declared reference points, under BOTH operators where it matters -
        s_T = run_alloc(cache, np.array([C["budget"], 0, 0, 0, 0, 0]), folds)
        s_T_raw = run_alloc(cache, np.array([C["budget"], 0, 0, 0, 0, 0]), folds,
                            order_key="order_raw")
        per = C["budget"] // len(LAYERS)
        EQ = np.array([per] * len(LAYERS))
        s_E_op = run_alloc(cache, EQ, folds)                        # fixture 2b
        s_E_raw = run_alloc(cache, EQ, folds, order_key="order_raw")  # fixture 2a

        if pname == "protocol_B_site_grouped":
            sd_prep_max = max(x["total"] for x in symdiff_prep)
            FIX = [
                {"id": "1", "name": ("THE TWIN IDENTITY, measured under the declared operator: "
                                     "the pooled composition as a FIXED per-layer allocation "
                                     "reproduces arm P exactly"),
                 "got": s_twin_prep["accuracy"], "want": C["fixture_arm_P_b500_site"],
                 "holds": s_twin_prep["accuracy"] == C["fixture_arm_P_b500_site"],
                 "symmetric_difference_per_fold": symdiff_prep,
                 "max_symmetric_difference": sd_prep_max,
                 "refusal_condition": True,
                 "note": ("the identity holds because both sides rank the SAME PREPARED "
                          "columns. It is NOT a consequence of F's invariance to a per-column "
                          "affine transform - prep() also IMPUTES and imputation is not "
                          "affine - so this is a measured identity on this cohort, not "
                          "arithmetic. The symmetric difference must be 0 in every fold and "
                          "every layer or the construction is void.")},
                {"id": "1b", "name": ("the excluded path: the same twin with F on the RAW "
                                      "layer, as run_E computes it - a DIAGNOSTIC, not a "
                                      "refusal condition"),
                 "got": s_twin_raw["accuracy"], "macro_f1": s_twin_raw["macro_f1"],
                 "symmetric_difference_per_fold": symdiff_raw,
                 "refusal_condition": False,
                 "delta_against_the_operator_twin": round(
                     s_twin_raw["accuracy"] - s_twin_prep["accuracy"], 4),
                 "below_noise_floor": bool(abs(s_twin_raw["accuracy"]
                                               - s_twin_prep["accuracy"])
                                           <= C["noise_floor_epsilon"]),
                 "note": ("this is stage 56's missing-value convention, not this control's. "
                          "Nothing in results/56_matched_budget/ is edited.")},
                {"id": "2a", "name": ("PROVENANCE: arm E through stage 56's own raw-layer F "
                                      "reproduces 0.8447 at 83 per layer (498 total)"),
                 "got": s_E_raw["accuracy"], "want": C["fixture_arm_E_b500_site"],
                 "holds": s_E_raw["accuracy"] == C["fixture_arm_E_b500_site"],
                 "refusal_condition": True,
                 "note": ("establishes only that this stage reads the same cohort, labels, "
                          "folds, prefilter and estimator as stage 56; its features are used "
                          "nowhere else")},
                {"id": "2b", "name": ("this stage's own arm E under the declared operator, "
                                      "with NO pre-declared expected value"),
                 "got": s_E_op["accuracy"], "want": None, "holds": None,
                 "refusal_condition": False,
                 "delta_against_2a": round(s_E_op["accuracy"] - s_E_raw["accuracy"], 4),
                 "patients_of_528": round((s_E_op["accuracy"] - s_E_raw["accuracy"]) * 528, 2),
                 "resolvable_against_epsilon": bool(abs(s_E_op["accuracy"]
                                                        - s_E_raw["accuracy"])
                                                    > C["noise_floor_epsilon"]),
                 "note": ("no artifact holds an expected value for this quantity, so none is "
                          "pre-stated. 0.8428 already appears in MATCHED_BUDGET.json as "
                          "arms.protocol_B_site_grouped.E.b_3000.accuracy, so any value here "
                          "is a different quantity, labelled with its budget and operator.")},
                {"id": "3", "name": "arm T reproduces at b=500 site-grouped",
                 "got": s_T["accuracy"], "want": C["fixture_arm_T_b500_site"],
                 "holds": s_T["accuracy"] == C["fixture_arm_T_b500_site"],
                 "refusal_condition": True,
                 "operator_invariant": bool(s_T["accuracy"] == s_T_raw["accuracy"]),
                 "raw_operator_value": s_T_raw["accuracy"],
                 "note": ("expression carries no non-finite cells after the variance "
                          "prefilter, so arm T's top-k set is identical under both "
                          "conventions; the invariance is printed rather than assumed")},
                {"id": "4", "name": "the arm P pooled value reproduces",
                 "got": s_pool["accuracy"], "want": C["fixture_arm_P_b500_site"],
                 "holds": s_pool["accuracy"] == C["fixture_arm_P_b500_site"],
                 "refusal_condition": True},
            ]
            hard = [f_ for f_ in FIX if f_.get("refusal_condition")]
            if not all(f_["holds"] for f_ in hard) or sd_prep_max != 0:
                print("refusing: a refusal-condition fixture failed", file=sys.stderr)
                for f_ in FIX:
                    print("   [%s] got %s want %s holds %s" % (f_["id"], f_.get("got"),
                                                               f_.get("want"), f_.get("holds")),
                          file=sys.stderr)
                print("   max symmetric difference under the declared operator: %d"
                      % sd_prep_max, file=sys.stderr)
                json.dump({"stage": 63, "verdict": "REFUSED_FIXTURE_FAILED",
                           "fixtures": FIX,
                           "note": ("if fixture 1's symmetric difference is non-zero the "
                                    "pooled rule is not a point in the allocation simplex "
                                    "this null covers and the construction is void")},
                          open(os.path.join(OUT, "C56_3.json"), "w"), indent=2)
                return 4

        # ---- the three nulls --------------------------------------------
        def classify(sorted_acc, value, Kd):
            """AMENDMENT A4: three-state position in order statistics of K, with the
            tie count printed. m counts draws STRICTLY BELOW the value."""
            lo_i = max(0, int(np.floor(0.025 * Kd)) - 1)
            hi_i = min(Kd - 1, int(np.ceil(0.975 * Kd)) - 1)
            m = int((sorted_acc < value).sum())
            ties = int((sorted_acc == value).sum())
            if m >= int(np.ceil(0.975 * Kd)):
                state = "OUTSIDE_HIGH"
            elif m <= int(np.floor(0.025 * Kd)) - 1:
                state = "OUTSIDE_LOW"
            else:
                state = "INSIDE"
            return {"exceeds_m_of_K": m, "K": Kd, "exact_ties": ties, "state": state,
                    "central_interval": [round(float(sorted_acc[lo_i]), 4),
                                         round(float(sorted_acc[hi_i]), 4)],
                    "order_statistic_indices_used": [lo_i + 1, hi_i + 1]}

        def sweep(kind, Kdraws):
            accs, binds, shown = [], 0, None
            for d in range(Kdraws):
                rng = np.random.default_rng(C["seed_base"] + 1000 * pidx + d
                                            + {"N1": 0, "N1a": 150000, "N2": 300000,
                                               "N3": 600000}[kind])
                if kind in ("N1", "N1a"):
                    vecs, w, bd = draw_vectors(rng, kind, comp)
                    s_ = run_alloc(cache, vecs, folds)
                elif kind == "N2":
                    vecs, w, bd = draw_unconditional_vectors(rng, comp.shape[0])
                    s_ = run_alloc(cache, vecs, folds)
                else:
                    vecs = [comp[f] for f in range(comp.shape[0])]
                    w, bd = None, False
                    s_ = run_alloc(cache, vecs, folds, rng=rng)
                binds += int(bd)
                accs.append(s_["accuracy"])
                if d == 0:
                    shown = {"draw_index": 0,
                             "proportion_vector": None if w is None
                             else [round(float(x), 6) for x in w],
                             "per_fold_integer_vectors": [v.tolist() for v in vecs]}
            arr = np.array(accs)
            a_s = np.sort(arr)
            pos_P = classify(a_s, s_pool["accuracy"], Kdraws)
            pos_E = classify(a_s, s_E_op["accuracy"], Kdraws)
            return {
                "K": Kdraws,
                "mean": round(float(arr.mean()), 4),
                "sd": round(float(arr.std(ddof=1)), 4),
                "min": round(float(a_s[0]), 4),
                "median": round(float(np.median(arr)), 4),
                "max": round(float(a_s[-1]), 4),
                "position_of_pooled_rule": pos_P,
                "position_of_equal_rule": pos_E,
                "equal_rule_above_median": bool(s_E_op["accuracy"] > float(np.median(arr))),
                "equal_rule_equals_median": bool(s_E_op["accuracy"] == float(np.median(arr))),
                "paired_d_pooled_minus_draw_mean": round(
                    s_pool["accuracy"] - float(arr.mean()), 4),
                "paired_d_equal_minus_draw_mean": round(
                    s_E_op["accuracy"] - float(arr.mean()), 4),
                "pooled_difference_exceeds_noise_floor": bool(
                    abs(s_pool["accuracy"] - float(arr.mean())) > C["noise_floor_epsilon"]),
                "capacity_invariant_bound_in_n_draws": binds,
                "first_draw_shown_in_full": shown,
                "per_draw_accuracy": accs,
            }

        PER[pname] = {
            "arm_P_pooled": s_pool,
            "arm_E_under_this_stages_operator_fixture_2b": s_E_op,
            "arm_E_under_stage_56_raw_F_fixture_2a": s_E_raw,
            "arm_E_operator_difference": {
                "accuracy_delta": round(s_E_op["accuracy"] - s_E_raw["accuracy"], 4),
                "patients_of_528": round((s_E_op["accuracy"] - s_E_raw["accuracy"]) * 528, 2),
                "noise_floor_epsilon": C["noise_floor_epsilon"],
                "resolvable": bool(abs(s_E_op["accuracy"] - s_E_raw["accuracy"])
                                   > C["noise_floor_epsilon"])},
            "arm_P_per_fold_composition": {nm: comp[:, i].tolist()
                                           for i, nm in enumerate(LAYERS)},
            "arm_T_corner_reference": s_T,
            "arm_T_under_raw_F": s_T_raw,
            "twin_under_declared_operator": s_twin_prep,
            "twin_under_raw_F_diagnostic": s_twin_raw,
            "symmetric_difference_declared_operator": symdiff_prep,
            "symmetric_difference_raw_F": symdiff_raw,
            "N1_conditional_PRIMARY": sweep("N1", C["K_N1_conditional"]),
            "N1a_restricted_COPRIMARY": sweep("N1a", C["K_N1a_restricted_coprimary"]),
            "N2_unconditional": sweep("N2", C["K_N2_unconditional"]),
            "N3_random_subset": sweep("N3", C["K_N3_random_subset"]),
        }
        binds_total += sum(PER[pname][k]["capacity_invariant_bound_in_n_draws"]
                           for k in ("N1_conditional_PRIMARY", "N1a_restricted_COPRIMARY",
                                     "N2_unconditional", "N3_random_subset"))
        # write this partition's partial BEFORE anything can go wrong downstream.
        # The first attempt at this stage lost 21 workers' compute because the
        # patch that was meant to add this write silently matched nothing, and the
        # process printed a success line it had not earned. The write is therefore
        # here, it is verified by reading the file back, and the success line below
        # is printed only after that read succeeds.
        with open(pp, "w") as fh:
            json.dump({"partition_index": pidx, "partition": pname,
                       "code_sha256_16": CODE_SHA[:16],
                       "wall_clock_seconds": round(time.time() - tc, 1),
                       "fixtures": FIX if pname == "protocol_B_site_grouped" else None,
                       "block": PER[pname]}, fh, indent=2)
        back = json.load(open(pp))
        assert back["partition"] == pname, pp
        assert back["block"]["N1_conditional_PRIMARY"]["K"] == C["K_N1_conditional"], pp
        del cache
        n1 = PER[pname]["N1_conditional_PRIMARY"]["position_of_pooled_rule"]
        n1a = PER[pname]["N1a_restricted_COPRIMARY"]["position_of_pooled_rule"]
        print("  %-24s P %.4f | N1 %-12s (%d/%d, %d ties) | N1a %-12s (%d/%d) | "
              "N2 E>med %s | N3 mean %.4f | [%.0fs]" % (
                  pname, s_pool["accuracy"], n1["state"], n1["exceeds_m_of_K"], n1["K"],
                  n1["exact_ties"], n1a["state"], n1a["exceeds_m_of_K"], n1a["K"],
                  PER[pname]["N2_unconditional"]["equal_rule_above_median"],
                  PER[pname]["N3_random_subset"]["mean"], time.time() - tc), flush=True)

    if ONLY is not None:
        print("\nwrote partial for partition %d; run code/63r_c56_3_reduce.py once all "
              "21 partials exist" % ONLY)
        return 0

    # ---------------- adjudication (AMENDMENT A4) --------------------------
    ADJ = "protocol_B_site_grouped"
    pa = [p for p in PER if p.startswith("protocol_A")]

    d1_state = PER[ADJ]["N1_conditional_PRIMARY"]["position_of_pooled_rule"]["state"]
    d1a_state = PER[ADJ]["N1a_restricted_COPRIMARY"]["position_of_pooled_rule"]["state"]
    e_above = PER[ADJ]["N2_unconditional"]["equal_rule_above_median"]
    e_equal = PER[ADJ]["N2_unconditional"]["equal_rule_equals_median"]
    d2_state = ("UNDETERMINED" if e_equal else ("ABOVE" if e_above else "BELOW"))

    def counts_over_pa(key, field):
        c = {}
        for p in pa:
            st = PER[p][key]["position_of_pooled_rule"]["state"] if field == "state" \
                else ("UNDETERMINED" if PER[p][key]["equal_rule_equals_median"]
                      else ("ABOVE" if PER[p][key]["equal_rule_above_median"] else "BELOW"))
            c[st] = c.get(st, 0) + 1
        return c

    c1 = counts_over_pa("N1_conditional_PRIMARY", "state")
    c1a = counts_over_pa("N1a_restricted_COPRIMARY", "state")
    c2 = counts_over_pa("N2_unconditional", "median")
    thr = C["concordance_threshold"]
    conc1 = c1.get(d1_state, 0) >= thr
    conc1a = c1a.get(d1a_state, 0) >= thr
    conc2 = c2.get(d2_state, 0) >= thr

    # the 2x2 cell, from the ADJUDICATION UNIT alone
    inside = (d1_state == "INSIDE")
    if d2_state == "UNDETERMINED":
        cell = "UNDETERMINED_DIMENSION_2"
    elif inside and d2_state == "ABOVE":
        cell = "B"
    elif (not inside) and d2_state == "ABOVE":
        cell = "A"
    elif inside and d2_state == "BELOW":
        cell = "D"
    else:
        cell = "C"

    licence = {
        "cell": cell,
        "cell_A_or_C_language_licensed": bool(
            d1_state == "OUTSIDE_HIGH" and conc1 and cell in ("A", "C")),
        "why_not": None,
    }
    if not licence["cell_A_or_C_language_licensed"]:
        if d1_state == "OUTSIDE_LOW":
            licence["why_not"] = ("dimension 1 is OUTSIDE_LOW. The manuscript's reading is "
                                  "directional, so cell A's and cell C's language is "
                                  "forbidden outright.")
        elif d1_state == "INSIDE":
            licence["why_not"] = "dimension 1 is INSIDE, so cells A and C do not apply."
        elif not conc1:
            licence["why_not"] = ("the 20 protocol-A partitions are DISCORDANT with the "
                                  "adjudicated verdict (fewer than %d of 20 agree). The "
                                  "discordance is itself the reported result: the manuscript "
                                  "may say only that the position of the pooled rule in the "
                                  "allocation null is not stable across this cohort's "
                                  "partitions at this budget." % thr)

    # the paired contrast (A5), descriptive, deciding nothing
    def paired(key, arm):
        ds = []
        for p in pa:
            mu = float(np.mean(PER[p][key]["per_draw_accuracy"]))
            v = (PER[p]["arm_P_pooled"]["accuracy"] if arm == "P"
                 else PER[p]["arm_E_under_this_stages_operator_fixture_2b"]["accuracy"]
                 if arm == "E" else PER[p]["arm_T_corner_reference"]["accuracy"])
            ds.append(v - mu)
        ds = np.array(ds)
        return {"n_partitions": len(ds), "mean_d": round(float(ds.mean()), 4),
                "sd_d": round(float(ds.std(ddof=1)), 4),
                "adjudicated_partition_d": round(
                    (PER[ADJ]["arm_P_pooled"]["accuracy"] if arm == "P"
                     else PER[ADJ]["arm_E_under_this_stages_operator_fixture_2b"]["accuracy"]
                     if arm == "E" else PER[ADJ]["arm_T_corner_reference"]["accuracy"])
                    - float(np.mean(PER[ADJ][key]["per_draw_accuracy"])), 4),
                "exceeds_noise_floor": bool(abs(float(ds.mean()))
                                            > C["noise_floor_epsilon"]),
                "decides_nothing": True}

    # Cell D's own contrast (A8): arm P minus arm E, paired across protocol-A
    pe = np.array([PER[p]["arm_P_pooled"]["accuracy"]
                   - PER[p]["arm_E_under_this_stages_operator_fixture_2b"]["accuracy"]
                   for p in pa])
    adjudication = {
        "adjudication_unit": ADJ,
        "dimension_1_N1_state": d1_state,
        "dimension_1a_N1a_state": d1a_state,
        "dimension_2_state": d2_state,
        "protocol_A_three_state_counts": {"N1": c1, "N1a": c1a, "N2_equal_vs_median": c2},
        "concordance_threshold_of_20": thr,
        "concordant": {"N1": bool(conc1), "N1a": bool(conc1a), "N2": bool(conc2)},
        "cell": cell,
        "advance_prediction": C["advance_predictions"]["predicted_cell"],
        "prediction_held": bool(cell == C["advance_predictions"]["predicted_cell"]),
        "licence": licence,
        "paired_contrasts_descriptive_only": {
            "P_vs_N1": paired("N1_conditional_PRIMARY", "P"),
            "P_vs_N1a": paired("N1a_restricted_COPRIMARY", "P"),
            "E_vs_N2": paired("N2_unconditional", "E"),
            "T_vs_N2": paired("N2_unconditional", "T"),
        },
        "cell_D_contrast_arm_P_minus_arm_E_paired": {
            "n_partitions": len(pe), "mean": round(float(pe.mean()), 4),
            "paired_sd": round(float(pe.std(ddof=1)), 4),
            "positive_in_m_of_n": int((pe > 0).sum()),
            "exceeds_noise_floor": bool(abs(float(pe.mean())) > C["noise_floor_epsilon"]),
            "what_it_is": ("a difference in the EXPRESSION SHARE of the two allocations, "
                           "which N1 and N1a hold fixed and therefore do not test"),
            "licenses_no_preference": ("the oracle bound still stands: the maximum over three "
                                       "arms at four budgets is +0.0022 with paired sd 0.0038"),
        },
        "prior_art_rule_A8": ("arXiv:2601.00050v4 compared two named allocations and "
                              "within-layer random subsets and drew NO distribution over "
                              "allocation vectors, so N1, N1a and N2 have no counterpart in "
                              "it. The only comparable axis is N3. The words comparable and "
                              "replicate are confined to N3."),
    }

    rep = {
        "stage": 63,
        "title": "control C56-3, the random-allocation reference distribution",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/63_c56_3_random_allocation.py",
        "code_sha256_16": CODE_SHA[:16],
        "prereg": {"path": C["prereg"], "sha256_16": sha16(PREREG),
                   "written_before_any_allocation_was_drawn": True},
        "source_56_sha256_16": sha16(SRC56),
        "prereg_constants": C,
        "fixtures": FIX,
        "per_partition": PER,
        "adjudication": adjudication,
        "capacity_bounds_bound_in_total_draws": binds_total,
        "total_allocations_fitted": len(partitions) * (C["K_N1_conditional"]
                                                       + C["K_N1a_restricted_coprimary"]
                                                       + C["K_N2_unconditional"]
                                                       + C["K_N3_random_subset"]),
        "wall_clock_seconds": round(time.time() - t0, 1),
        "what_this_stage_does_NOT_establish": [
            "that any allocation is preferable to any other; the oracle bound (+0.0022 against "
            "epsilon = 0.0162) forbids an accuracy claim for an allocation rule and this "
            "control does not overturn it",
            "that the budget of 500, or any budget, is right; a budget is a design choice",
            "anything about another cohort, estimator, endpoint or selection statistic",
            "that N3 says anything about allocation; it tests the within-layer ranking step",
            "anything about cells; no reagent exists and nothing was assayed",
        ],
        "scope": ("a control in the Methods plus one supplementary panel. It may NARROW the "
                  "abstract's allocation sentence; it may never widen it, and it creates and "
                  "alters no gate."),
    }
    p = os.path.join(OUT, "C56_3.json")
    with open(p, "w") as f:
        json.dump(rep, f, indent=2)
    print("\nwrote", p)
    print("adjudicated on %s: dim1 N1 %s, N1a %s, dim2 %s -> CELL %s (predicted %s, %s)"
          % (ADJ, d1_state, d1a_state, d2_state, cell,
             C["advance_predictions"]["predicted_cell"],
             "HELD" if adjudication["prediction_held"] else "FAILED"))
    print("protocol-A three-state counts: N1 %s  N1a %s  N2 %s   concordant N1=%s N1a=%s N2=%s"
          % (c1, c1a, c2, conc1, conc1a, conc2))
    print("cell A/C language licensed: %s%s" % (licence["cell_A_or_C_language_licensed"],
                                                "" if not licence["why_not"]
                                                else " - " + licence["why_not"][:120]))
    print("capacity bounds bound in %d draws of %d" % (binds_total,
                                                       rep["total_allocations_fitted"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
