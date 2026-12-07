#!/usr/bin/env python3
"""
Project 2, stage 54 - THE KEYSTONE: endpoint expression features against the
RNA-interference-admissible gene set.

Pre-registered in docs/STAGES_53_54_55_SPEC.md (verbatim, as received) and
docs/STAGES_53_54_55_PREREG_ADDENDUM.md (the substitutes for what that spec names
and this tree does not hold). Both were written before this file was run.

THE QUESTION. Are the expression features the published endpoints depend on the
same genes that an RNA-interference reagent can be shown to act on?

THE DECLARED BAR, quoted verbatim from the spec:

  "R resolvably below 1 - a 95% interval whose upper bound is below 1 - supports
   the keystone at that endpoint and k. An interval covering or lying above 1
   falsifies it at that endpoint and k. The keystone is supported overall only if
   the interval excludes 1 below for both endpoints at k = 1000, under at least
   one protocol, and the direction is the same in every cell computed. Any other
   pattern is a partial or failed result and is reported as one."

WHAT THIS STAGE REUSES, named because the brief required it to be named. From
code/21_cc1_admissibility.py: the univariate statistic `uni_d` (two-sample
standardised mean difference), reproduced here line-for-line as `uni_d`, and the
in-fold selection shape of its control A3 - select inside the training fold only,
on a label-free variance-prefiltered pool. The variance prefilter itself is
`chunked_top_variance`, imported from code/18_gate_c.py, which is the function
stage 21 also calls. For the five-class endpoint `uni_d` is undefined, so ANOVA F
is used; that is addendum section C, not a choice made here.

WHAT THIS STAGE CANNOT ESTABLISH, whatever it returns. Quoted from the spec:
that a gene which is admissible is a therapeutic target, that a gene which is not
admissible is undruggable by any modality, or that the overlap would be the same
in another cohort, cell-line panel or screening library. The admission instrument
is a statement about detectability in a breast RNA-interference panel, not about
biology.

NOTHING HERE CREATES OR ALTERS A GATE. No verdict on record changes.

Reads Project 1 matrices READ-ONLY. Writes only inside Project_2.
Usage:  python3 code/54_endpoint_admissibility_overlap.py
"""
from __future__ import annotations
import os, sys

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

import csv, gzip, hashlib, importlib.util, json, re, shutil, datetime, warnings
import numpy as np
from sklearn.feature_selection import f_classif
warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)

SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "54_endpoint_admissibility_overlap")
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("gc18", os.path.join(ROOT, "code", "18_gate_c.py"))
gc18 = importlib.util.module_from_spec(spec); spec.loader.exec_module(gc18)
GATES18 = gc18.GATES
chunked_top_variance = gc18.chunked_top_variance

PRE = {
    "variance_prefilter_per_modality": GATES18["variance_prefilter_per_modality"],   # 5000
    "k_grid": [50, 200, 1000, 5000],
    "bar_k": 1000,
    "n_bootstrap": 10000,
    "n_matched_null": 10000,
    "protocol_A_n_draws": 20,
    "protocol_A_seed_base": 20261124,      # stage 32's, reproduced bit-for-bit
    "seed": 20261127,
    "c54_3b_phi_grid": [0.0849, 0.15, 0.25, 0.35, 0.50, 0.75, 1.0],
}
FORBIDDEN = [r"outperform", r"better than", r"superior", r"\bnovel\b", r"\bfirst\b",
             r"\bTNBC\b", r"triple-negative", r"proteomic"]

H = os.path.join(ROOT, "results", "01_harmonise")
P1 = os.path.abspath(os.path.join(ROOT, "..", "results", "03_matrices"))
REF = os.path.abspath(os.path.join(ROOT, "..", "reference"))


def sha16(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]


def uni_d(X, y):
    """stage 21 control A3's univariate statistic, reproduced unchanged."""
    a, b = X[y == 1], X[y == 0]
    ma, mb = np.nanmean(a, axis=0), np.nanmean(b, axis=0)
    sa, sb = np.nanstd(a, axis=0), np.nanstd(b, axis=0)
    d = np.abs(ma - mb) / np.sqrt(sa**2 / max(len(a), 1) + sb**2 / max(len(b), 1) + 1e-12)
    d[~np.isfinite(d)] = -1
    return d


def anova_f(X, y):
    Xf = np.where(np.isfinite(X), X, 0.0)
    with np.errstate(all="ignore"):
        F, _ = f_classif(Xf, y)
    F[~np.isfinite(F)] = -1
    return F


def boot_frac_ci(n_admitted, n_decided, rng, B):
    """Exact bootstrap of a 0/1 sample mean: the resampled count is Binomial(m, p_hat).
    Returns (p_hat, lo, hi) at 95%."""
    if n_decided == 0:
        return float("nan"), float("nan"), float("nan")
    p = n_admitted / n_decided
    draws = rng.binomial(n_decided, p, size=B) / n_decided
    return float(p), float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))


def main() -> int:
    rng = np.random.default_rng(PRE["seed"])
    rep = {
        "stage": 54,
        "title": "the keystone: endpoint expression features against the "
                 "RNA-interference-admissible gene set",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/54_endpoint_admissibility_overlap.py",
        "code_sha256_16": CODE_SHA[:16],
        "code_copy_beside_this_artifact": "54_endpoint_admissibility_overlap.py",
        "prereg": {
            "spec": "docs/STAGES_53_54_55_SPEC.md",
            "spec_sha256_16": sha16(os.path.join(ROOT, "docs", "STAGES_53_54_55_SPEC.md")),
            "addendum": "docs/STAGES_53_54_55_PREREG_ADDENDUM.md",
            "addendum_sha256_16": sha16(os.path.join(ROOT, "docs",
                                                     "STAGES_53_54_55_PREREG_ADDENDUM.md")),
            "both_written_before_this_stage_ran": True,
        },
        "declared_bar_verbatim": (
            "R resolvably below 1 - a 95% interval whose upper bound is below 1 - supports the "
            "keystone at that endpoint and k. An interval covering or lying above 1 falsifies it "
            "at that endpoint and k. The keystone is supported overall only if the interval "
            "excludes 1 below for both endpoints at k = 1000, under at least one protocol, and "
            "the direction is the same in every cell computed. Any other pattern is a partial or "
            "failed result and is reported as one."),
        "what_this_stage_does_NOT_establish": [
            "that a gene which is admissible is a therapeutic target",
            "that a gene which is not admissible is undruggable by any modality",
            "that the overlap would be the same in another cohort, cell-line panel or "
            "screening library",
            "anything about the quantity this programme bars; it is absent here under every "
            "wording",
            "that any experiment was performed; no reagent exists and nothing was assayed",
            "that pre-registration record 29 authorised this stage - no such record exists in this "
            "repository (addendum section A)",
        ],
        "machinery_reused_and_from_where": {
            "uni_d": "code/21_cc1_admissibility.py, the univariate statistic of its control A3, "
                     "reproduced line-for-line in this file",
            "in_fold_selection_shape": "code/21_cc1_admissibility.py control A3: select inside "
                                       "the training fold only, from a label-free "
                                       "variance-prefiltered pool",
            "chunked_top_variance": "code/18_gate_c.py, imported, the same function stage 21 calls",
            "anova_f": "sklearn f_classif, this programme's multiclass univariate screen, used "
                       "because uni_d is undefined for a five-class label (addendum section C)",
            "protocol_A_partitions": "code/32_protocol_cost.py, reproduced bit-for-bit: "
                                     "default_rng(20261124+s).permutation(n) % 5, s in 0..19",
        },
        "prereg_constants": PRE,
        "deviations_from_the_spec_as_written": [],
    }
    DEV = rep["deviations_from_the_spec_as_written"]
    DEV.append({"spec_names": "results/01_harmonise/mrna_tumor.npy",
                "does_not_exist": True,
                "substitute": "results/03_matrices/expression_tumor.npy in Project 1, read "
                              "read-only through results/01_harmonise/project1_index_map.json "
                              "key expression_tumor, exactly as stages 20, 21 and 32 read it",
                "recorded_in": "addendum section B1"})

    # ---------------- cohort, folds, labels -------------------------------
    imap = json.load(open(os.path.join(H, "project1_index_map.json")))
    cohort = imap["cohort_order"]; n = len(cohort)
    site = np.array([int(r["fold"]) for r in sorted(
        csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t"),
        key=lambda r: cohort.index(r["patient"]))])
    fprim = {r["patient"]: int(r["fold"]) for r in
             csv.DictReader(open(os.path.join(H, "splits_primary.tsv")), delimiter="\t")}
    site = np.array([fprim[p] for p in cohort])
    fsec = {r["patient"]: int(r["fold"]) for r in
            csv.DictReader(open(os.path.join(H, "splits_secondary.tsv")), delimiter="\t")}
    secondary = np.array([fsec[p] for p in cohort])

    PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    pca_md5 = hashlib.md5(open(PCA, "rb").read()).hexdigest()
    if pca_md5 != "b1d07433e6009878ef2d3a14526535cb":
        print(f"refusing: label table md5 {pca_md5} is not the verified one", file=sys.stderr)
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
        print("refusing: the verified table leaves cohort patients unlabelled", file=sys.stderr)
        return 3
    classes = sorted(set(pam))
    y5 = np.array([classes.index(v) for v in pam])
    y1 = np.where(pam == "BRCA_Basal", 1.0, 0.0)
    rep["cohort"] = {"n": n, "label_source": "results/02_acquire/pancan_subtype/"
                     "TCGASubtype.20170308.tsv.gz", "label_md5": pca_md5,
                     "classes": classes,
                     "E1_positives": int(y1.sum()),
                     "E1_prevalence": round(float(y1.mean()), 4),
                     "E5_class_counts": {c: int((pam == c).sum()) for c in classes}}
    print(f"cohort {n}; E1 positives {int(y1.sum())}; classes {classes}")

    # ---------------- expression: full-row mean and variance, then prefilter ----
    ci = np.array(imap["maps"]["expression_tumor"]["cohort_column_indices"])
    rows = [l.strip() for l in open(os.path.join(P1, "expression_tumor.rows.txt"))]
    arr = np.load(os.path.join(P1, "expression_tumor.npy"), mmap_mode="r")
    nR = arr.shape[0]
    if nR != len(rows):
        print(f"refusing: {nR} matrix rows against {len(rows)} row labels", file=sys.stderr)
        return 3
    rmean = np.empty(nR); rvar = np.empty(nR)
    for s in range(0, nR, 40000):
        blk = np.asarray(arr[s:s+40000, :][:, ci], dtype=np.float32)
        rmean[s:s+blk.shape[0]] = np.nanmean(blk, axis=1)
        rvar[s:s+blk.shape[0]] = np.nanvar(blk, axis=1)
    rmean[~np.isfinite(rmean)] = -1e9; rvar[~np.isfinite(rvar)] = -1.0
    K = PRE["variance_prefilter_per_modality"]
    XE, kept = chunked_top_variance(os.path.join(P1, "expression_tumor.npy"), ci, K)
    print(f"expression {XE.shape}; prefiltered from {nR} rows (label-free)")

    # ---------------- ENSG -> symbol ---------------------------------------
    pmp = os.path.join(REF, "gencode.v36.annotation.gtf.gene.probemap")
    pm = {}
    for r in csv.reader(open(pmp), delimiter="\t"):
        if r[0] == "id": continue
        pm[r[0]] = r[1]
    sym_of_row = np.array([pm.get(r, "") for r in rows])
    n_mapped = int((sym_of_row != "").sum())
    from collections import Counter
    cnt = Counter(s for s in sym_of_row if s)
    multi = sum(1 for v in cnt.values() if v > 1)
    # representative row per symbol = the row the variance prefilter would reach
    best_row = {}
    for i, s in enumerate(sym_of_row):
        if not s: continue
        if s not in best_row or rvar[i] > rvar[best_row[s]]:
            best_row[s] = i
    rep["gene_identifier_mapping"] = {
        "source": "reference/gencode.v36.annotation.gtf.gene.probemap (Project 1, read-only)",
        "source_sha256_16": sha16(pmp),
        "expression_rows": nR, "rows_mapped_to_a_symbol": n_mapped,
        "distinct_symbols": len(cnt),
        "symbols_carrying_more_than_one_expression_row": multi,
        "representative_row_rule": "the row with the largest cohort variance, because that is "
                                   "the row the label-free variance prefilter would reach",
        "recorded_in": "addendum section B2"}
    DEV.append({"spec_names": "expression rows keyed so as to join ADMISSION.json directly",
                "reality": "expression rows are version-suffixed ENSG identifiers and "
                           "ADMISSION.json is keyed by HGNC symbol",
                "substitute": "the GENCODE v36 gene probemap named above",
                "recorded_in": "addendum section B2"})

    # ---------------- admission states --------------------------------------
    adm_path = os.path.join(ROOT, "results", "39_admission", "ADMISSION.json")
    ADM = json.load(open(adm_path))
    state = {g: v["state"] for g, v in ADM["genes"].items()}
    DECIDED = {"admitted", "not_admitted"}
    # primary background: a symbol with at least one expression row AND a decided state
    bg_primary = sorted([g for g, st in state.items() if st in DECIDED and g in best_row])
    # declared secondary: restricted to the symbols the prefiltered pool actually reaches
    pool_syms = set(s for s in sym_of_row[kept] if s)
    bg_pool = sorted([g for g in bg_primary if g in pool_syms])
    undecided_with_row = sorted([g for g, st in state.items()
                                 if st not in DECIDED and g in best_row])
    adm_set = set(g for g, st in state.items() if st == "admitted")

    def frac(genes):
        d = [g for g in genes if state.get(g) in DECIDED]
        a = sum(1 for g in d if state[g] == "admitted")
        return a, len(d)

    aP, dP = frac(bg_primary)
    aQ, dQ = frac(bg_pool)
    fP, fPlo, fPhi = boot_frac_ci(aP, dP, rng, PRE["n_bootstrap"])
    fQ, _, _ = boot_frac_ci(aQ, dQ, rng, PRE["n_bootstrap"])
    rep["backgrounds"] = {
        "admission_artifact": "results/39_admission/ADMISSION.json",
        "admission_sha256_16": sha16(adm_path),
        "admission_genes_total": len(state),
        "counts_by_state_in_the_admission_artifact": ADM["counts_by_state"],
        "primary_as_specified": {
            "definition": "every gene with an expression row in this cohort and an admission "
                          "state of admitted or not_admitted",
            "n_decided": dP, "n_admitted": aP, "f_background": round(fP, 6),
            "f_background_ci95": [round(fPlo, 6), round(fPhi, 6)]},
        "declared_secondary_pool_restricted": {
            "definition": "the same, restricted to the symbols the label-free "
                          f"{K}-feature variance prefilter actually reaches, which is the only "
                          "set in-fold selection can draw from",
            "n_decided": dQ, "n_admitted": aQ, "f_background": round(fQ, 6)},
        "excluded_from_numerator_and_denominator": {
            "unresolved_or_insufficient_with_an_expression_row": len(undecided_with_row),
            "note": "the two undecided states are what keep the other two meaningful "
                    "(refusal 23) and are excluded from every fraction in this stage"},
        "why_both": "in-fold selection can only reach the prefiltered pool, so a ratio of a "
                    "pool fraction to a whole-background fraction silently contains the "
                    "variance prefilter's own enrichment; both are reported so a reader can see "
                    "how much of R is the prefilter (addendum section D2)"}
    print(f"background primary: {aP}/{dP} admitted = {fP:.4f}; "
          f"pool-restricted: {aQ}/{dQ} = {fQ:.4f}; undecided-with-row {len(undecided_with_row)}")

    # ---------------- the selector ------------------------------------------
    def select(endpoint, folds, k):
        """returns (per_fold_lists_of_symbols, union_list_of_symbols)"""
        per = []
        for f in sorted(set(folds)):
            tr = folds != f
            if endpoint == "E1":
                sc = uni_d(XE[tr], y1[tr])
            else:
                sc = anova_f(XE[tr], y5[tr])
            idx = np.argsort(-sc)[:min(k, XE.shape[1])]
            syms = sorted(set(s for s in sym_of_row[kept[idx]] if s))
            per.append(syms)
        union = sorted(set().union(*[set(p) for p in per]))
        return per, union

    def cell(genes, label):
        a, d = frac(genes)
        f, lo, hi = boot_frac_ci(a, d, rng, PRE["n_bootstrap"])
        R = f / fP if fP > 0 else float("nan")
        Rlo, Rhi = lo / fP, hi / fP
        aq, dq = frac([g for g in genes if g in pool_syms])
        fq, qlo, qhi = boot_frac_ci(aq, dq, rng, PRE["n_bootstrap"])
        Rq = fq / fQ if fQ > 0 else float("nan")
        verdict = ("supported_at_this_cell" if (np.isfinite(Rhi) and Rhi < 1.0)
                   else ("falsified_at_this_cell_interval_above_1"
                         if (np.isfinite(Rlo) and Rlo > 1.0)
                         else "falsified_at_this_cell_interval_covers_1"))
        return {"set": label, "n_genes": len(genes), "n_decided": d, "n_admitted": a,
                "f_endpoint": round(f, 6), "f_endpoint_ci95": [round(lo, 6), round(hi, 6)],
                "R_primary": round(R, 4) if np.isfinite(R) else None,
                "R_primary_ci95": [round(Rlo, 4), round(Rhi, 4)],
                "R_secondary_pool_restricted": round(Rq, 4) if np.isfinite(Rq) else None,
                "R_secondary_ci95": [round(qlo / fQ, 4), round(qhi / fQ, 4)] if fQ > 0 else None,
                "direction": ("below_1" if R < 1 else "above_1") if np.isfinite(R) else None,
                "cell_verdict_against_the_declared_bar": verdict}

    # ---------------- main grid ---------------------------------------------
    print("\n=== the estimand R, per endpoint, per protocol, per k ===")
    GRID = {}
    for ep in ["E1", "E5"]:
        GRID[ep] = {}
        # protocol B: splits_primary, site-grouped, one partition
        for pname, folds in [("protocol_B_site_grouped", site),
                             ("protocol_A_secondary_partition", secondary)]:
            GRID[ep][pname] = {}
            for k in PRE["k_grid"]:
                per, uni = select(ep, folds, k)
                c = cell(uni, f"{ep} {pname} k={k} union")
                c["per_fold"] = [cell(p, f"fold {i}") for i, p in enumerate(per)]
                c["union_inflates_set_size_from_per_fold_mean"] = round(
                    len(uni) / max(np.mean([len(p) for p in per]), 1), 3)
                if k >= K:
                    c["DEGENERATE"] = ("k equals the variance prefilter, so this set is the "
                                       "entire eligible pool irrespective of the label and R "
                                       "here measures the prefilter, not the endpoint "
                                       "(addendum section D1)")
                c["univariate_statistic"] = "uni_d" if ep == "E1" else "anova_f"
                GRID[ep][pname][f"k_{k}"] = c
                print(f"  {ep} {pname:34s} k={k:<5} n={len(uni):<5} "
                      f"R={c['R_primary']} CI {c['R_primary_ci95']} {c['cell_verdict_against_the_declared_bar']}")
        # protocol A proper: stage 32's twenty random ungrouped partitions
        GRID[ep]["protocol_A_random_ungrouped_20_draws"] = {}
        for k in PRE["k_grid"]:
            draws = []
            pooled = set()
            for s in range(PRE["protocol_A_n_draws"]):
                r = np.random.default_rng(PRE["protocol_A_seed_base"] + s)
                rf = r.permutation(n) % 5
                per, uni = select(ep, rf, k)
                pooled |= set(uni)
                draws.append({"draw": s, **{kk: vv for kk, vv in cell(
                    uni, f"{ep} draw {s} k={k} union").items() if kk != "per_fold"}})
            Rs = [d["R_primary"] for d in draws if d["R_primary"] is not None]
            c = cell(sorted(pooled), f"{ep} protocol A k={k} pooled union over 20 draws")
            c.pop("per_fold", None)
            GRID[ep]["protocol_A_random_ungrouped_20_draws"][f"k_{k}"] = {
                "per_draw": draws,
                "across_draw_R": {"mean": round(float(np.mean(Rs)), 4),
                                  "sd": round(float(np.std(Rs, ddof=1)), 4),
                                  "min": round(float(np.min(Rs)), 4),
                                  "max": round(float(np.max(Rs)), 4)},
                "pooled_union": c,
                "univariate_statistic": "uni_d" if ep == "E1" else "anova_f",
                **({"DEGENERATE": "k equals the variance prefilter (addendum section D1)"}
                   if k >= K else {})}
            print(f"  {ep} protocol_A_random_ungrouped_20_draws k={k:<5} "
                  f"R mean {np.mean(Rs):.4f} sd {np.std(Rs, ddof=1):.4f}  "
                  f"pooled R={c['R_primary']} CI {c['R_primary_ci95']}")
    rep["estimand_R"] = GRID
    DEV.append({"spec_names": "protocol A and protocol B both from splits_primary.tsv and "
                              "splits_secondary.tsv, with 20 draws per cell",
                "reality": "splits_secondary.tsv is a single PAM50-stratified patient-level "
                           "partition, not 20 draws; stage 32 builds protocol A at runtime",
                "substitute": "protocol A is stage 32's twenty random ungrouped partitions, "
                              "reproduced bit-for-bit; splits_secondary.tsv is reported as one "
                              "named partition in addition, so the file the spec names is not "
                              "dropped",
                "recorded_in": "addendum section B3"})

    # ---------------- C54-1 expression-matched null --------------------------
    print("\n=== C54-1  expression-matched null (mean and variance deciles) ===")
    mP = np.array([rmean[best_row[g]] for g in bg_primary])
    vP = np.array([rvar[best_row[g]] for g in bg_primary])
    admP = np.array([1 if state[g] == "admitted" else 0 for g in bg_primary])
    mq = np.quantile(mP, np.linspace(0, 1, 11)[1:-1])
    vq = np.quantile(vP, np.linspace(0, 1, 11)[1:-1])
    cellid = np.digitize(mP, mq) * 10 + np.digitize(vP, vq)
    # per decile-cell admitted fraction of the background pool
    cell_p, cell_nb = {}, {}
    for c_ in np.unique(cellid):
        m_ = cellid == c_
        cell_nb[int(c_)] = int(m_.sum())
        cell_p[int(c_)] = float(admP[m_].mean())
    idx_of = {g: i for i, g in enumerate(bg_primary)}
    C1 = {}
    for ep in ["E1", "E5"]:
        C1[ep] = {}
        for pname, folds in [("protocol_B_site_grouped", site)]:
            _, uni = select(ep, folds, PRE["bar_k"])
            obs = [g for g in uni if g in idx_of]
            ids = cellid[[idx_of[g] for g in obs]]
            need = Counter(int(x) for x in ids)
            # stratified sampling WITH replacement inside each decile cell makes the null
            # exactly a sum of binomials; drawn, not approximated
            tot = sum(need.values())
            draws = np.zeros(PRE["n_matched_null"])
            for c_, q in need.items():
                draws += rng.binomial(q, cell_p[c_], size=PRE["n_matched_null"])
            fnull = draws / tot
            Rnull = fnull / fP
            a_, d_ = frac(obs)
            fobs = a_ / d_
            Robs = fobs / fP
            lo, hi = float(np.percentile(Rnull, 2.5)), float(np.percentile(Rnull, 97.5))
            outside = bool(Robs < lo or Robs > hi)
            C1[ep][pname] = {
                "design": "10,000 gene sets drawn from the primary decidable background, "
                          "matched to the endpoint's k=1000 selected set on cohort mean "
                          "expression and cohort variance by stratified sampling over deciles "
                          "of each, with replacement inside each decile cell",
                "pre_stated_expectation": "the observed R lies outside the central 95% of the "
                                          "matched null",
                "n_matched_genes": tot, "n_decile_cells_used": len(need),
                "observed_R": round(Robs, 4),
                "matched_null_R": {"mean": round(float(Rnull.mean()), 4),
                                   "sd": round(float(Rnull.std(ddof=1)), 4),
                                   "ci95": [round(lo, 4), round(hi, 4)]},
                "observed_outside_central_95pc": outside,
                "C54_1": "PASS" if outside else "FAIL",
                "reading": ("the matched null does not reproduce the observed R, so R is not an "
                            "expression-level artifact at this cell"
                            if outside else
                            "the matched null reproduces the observed R: at this cell R is an "
                            "expression-level artifact, the keystone is not supported, and this "
                            "sentence is the result")}
            print(f"  {ep} observed R {Robs:.4f} against matched null "
                  f"{Rnull.mean():.4f} [{lo:.4f}, {hi:.4f}]  C54-1 {C1[ep][pname]['C54_1']}")
    rep["C54_1_expression_matched_null"] = C1

    # ---------------- C54-2 instrument behaviour -----------------------------
    print("\n=== C54-2  instrument behaviour on CEGv2 and NEGv1 ===")
    gs = os.path.join(ROOT, "results", "02_acquire", "reference_genesets")
    # read_set is stage 39's own reader, imported rather than rewritten: these two files
    # are tab-separated with a GENE/HGNC_ID/ENTREZ_ID header, and the stage 54 run of
    # 2026-11-27 preserved at results/54_endpoint_admissibility_overlap_JOIN_DEFECT_run1/
    # joined zero genes of each because it read whole lines instead.
    spec39 = importlib.util.spec_from_file_location(
        "adm39", os.path.join(ROOT, "code", "39_admission_instrument.py"))
    adm39 = importlib.util.module_from_spec(spec39); spec39.loader.exec_module(adm39)
    CEG = sorted(adm39.read_set(os.path.join(gs, "CEGv2.txt")))
    NEG = sorted(adm39.read_set(os.path.join(gs, "NEGv1.txt")))
    if not CEG or not NEG:
        print("refusing: a Hart control set read empty", file=sys.stderr); return 3
    C2 = {"sets": {}, "pre_stated_expectation": "CEGv2 returns R above 1 and NEGv1 below it",
          "what_this_control_can_and_cannot_fail_at":
              "stage 39 already measured this instrument's direction on these two sets "
              f"(admitted fraction of decided: CEGv2 {ADM['operating_characteristics_at_the_applied_cut'][0]['fraction_admitted_of_decided']}, "
              f"NEGv1 {ADM['operating_characteristics_at_the_applied_cut'][1]['fraction_admitted_of_decided']}), "
              "so C54-2 cannot falsify the instrument. The only thing it can fail at is the "
              "RESTRICTION: whether the direction survives being cut down to this cohort's "
              "expression gene space. That is the single question it asks, and saying so here "
              "is required because a criterion that can only return one answer is this "
              "programme's recurring defect (refusals 27-33). Recorded in addendum section E."}
    for nm, S, direction in [("Hart_CEGv2_core_essential", CEG, "above_1"),
                             ("Hart_NEGv1_non_essential", NEG, "below_1")]:
        inset = [g for g in S if g in best_row]
        c = cell(inset, nm)
        c["n_in_published_set"] = len(S)
        c["n_with_an_expression_row_in_this_cohort"] = len(inset)
        c["expected_direction"] = direction
        c["direction_reproduced"] = (c["direction"] == direction)
        C2["sets"][nm] = c
        print(f"  {nm:34s} n={len(inset):<5} R={c['R_primary']} CI {c['R_primary_ci95']} "
              f"expected {direction} -> {'yes' if c['direction_reproduced'] else 'NO'}")
    both = all(v["direction_reproduced"] for v in C2["sets"].values())
    C2["C54_2"] = "PASS" if both else "FAIL"
    C2["consequence_if_FAIL"] = ("the spec states that if the instrument does not reproduce its "
                                 "own known direction on these sets in this cohort's gene space, "
                                 "the statistic is not interpretable here and the stage returns "
                                 "no verdict")
    rep["C54_2_instrument_behaviour"] = C2

    # ---------------- C54-3 positive control, as written ---------------------
    print("\n=== C54-3  positive control, as the spec writes it ===")
    kk = PRE["bar_k"]
    adm_in_bg = [g for g in bg_primary if state[g] == "admitted"]
    pick = list(rng.choice(np.array(adm_in_bg), size=min(kk, len(adm_in_bg)), replace=False))
    c3 = cell(pick, "drawn entirely from the admitted list")
    c3.pop("per_fold", None)
    c3["C54_3"] = ("PASS" if (c3["R_primary_ci95"][0] > 1.0) else "FAIL")
    c3["pre_stated_expectation"] = "R resolvably above 1"
    c3["THIS_CONTROL_HAS_NO_FALSIFYING_POWER_AS_WRITTEN"] = (
        "a set drawn entirely from the admitted list has f_endpoint identically 1, so "
        f"R is identically 1/f_background = {1.0/fP:.4f} and the exact bootstrap interval of a "
        "0/1 sample whose fraction is 1 has zero width. The control can only return PASS. It is "
        "left in the artifact with its result because the spec pre-registered it, and refusal "
        "23's pattern - a criterion that could only return one answer - is recorded here for "
        "the sixth time in this programme. The correctly specified replacement is C54-3b below, "
        "added as an amendment rather than as an edit to anything.")
    rep["C54_3_positive_control_as_written"] = c3
    print(f"  R={c3['R_primary']} CI {c3['R_primary_ci95']}  C54-3 {c3['C54_3']} "
          f"- and it could not have returned anything else")

    # ---------------- C54-3b amendment: the control that can fail ------------
    print("\n=== C54-3b  AMENDMENT: the positive control given power ===")
    notadm_in_bg = [g for g in bg_primary if state[g] == "not_admitted"]
    C3B = {"amendment": "C54-3b, replacing C54-3's zero-power construction",
           "why": "C54-3 as written can only return PASS (see above). What the spec says it is "
                  "for - whether the statistic has power at these set sizes - needs a set whose "
                  "admitted fraction is tuned, not fixed at 1.",
           "design": f"gene sets of size {kk} in which a fraction phi is drawn from the admitted "
                     "list and 1-phi from the not_admitted list, phi swept upward from "
                     "f_background itself; the smallest phi whose 95% interval excludes 1 above "
                     "is the statistic's resolution at this set size",
           "pre_stated_expectation": "at phi = f_background the interval covers 1; at phi = 1 it "
                                     "lies above 1; the crossing is between",
           "levels": []}
    cross = None
    for phi in PRE["c54_3b_phi_grid"]:
        na = int(round(phi * kk)); nn = kk - na
        g = list(rng.choice(np.array(adm_in_bg), size=min(na, len(adm_in_bg)), replace=False)) + \
            list(rng.choice(np.array(notadm_in_bg), size=min(nn, len(notadm_in_bg)), replace=False))
        c = cell(g, f"phi={phi}")
        c.pop("per_fold", None)
        res = c["R_primary_ci95"][0] > 1.0
        C3B["levels"].append({"phi": phi, "n_admitted_drawn": na,
                              "R_primary": c["R_primary"],
                              "R_primary_ci95": c["R_primary_ci95"],
                              "interval_excludes_1_above": res})
        if res and cross is None: cross = phi
        print(f"  phi={phi:<7} R={c['R_primary']:<8} CI {c['R_primary_ci95']}  "
              f"excludes 1 above: {res}")
    C3B["smallest_phi_resolvably_above_1"] = cross
    C3B["C54_3b"] = "PASS" if cross is not None else "FAIL"
    C3B["reading"] = (f"the statistic resolves an admitted fraction of {cross} from the "
                      f"background's {round(fP,4)} at a set size of {kk}, so a negative result "
                      "at this set size is informative rather than merely quiet"
                      if cross is not None else
                      "the statistic resolved nothing at any phi tested, so no negative result "
                      "at this set size is informative and the keystone cannot be adjudicated")
    rep["C54_3b_positive_control_amended"] = C3B

    # ---------------- the verdict -------------------------------------------
    bar = {}
    for ep in ["E1", "E5"]:
        bar[ep] = {}
        for pname in GRID[ep]:
            cellk = GRID[ep][pname][f"k_{PRE['bar_k']}"]
            c = cellk["pooled_union"] if "pooled_union" in cellk else cellk
            bar[ep][pname] = {"R": c["R_primary"], "ci95": c["R_primary_ci95"],
                              "excludes_1_below": bool(c["R_primary_ci95"][1] < 1.0)}
    protocols_supporting = {ep: [p for p, v in bar[ep].items() if v["excludes_1_below"]]
                            for ep in bar}
    both_eps = all(len(protocols_supporting[ep]) > 0 for ep in bar)
    # direction in every cell computed, degenerate cells marked
    dirs, dirs_nondegen = [], []
    for ep in GRID:
        for pname in GRID[ep]:
            for kkey, c in GRID[ep][pname].items():
                cc = c["pooled_union"] if "pooled_union" in c else c
                deg = ("DEGENERATE" in c) or ("DEGENERATE" in cc)
                dirs.append(cc["direction"])
                if not deg: dirs_nondegen.append(cc["direction"])
    same_all = len(set(dirs)) == 1
    same_nondegen = len(set(dirs_nondegen)) == 1
    c1pass = all(v["protocol_B_site_grouped"]["C54_1"] == "PASS" for v in C1.values())
    verdict = ("NO_VERDICT_instrument_direction_not_reproduced" if C2["C54_2"] == "FAIL"
               else "NO_VERDICT_statistic_without_resolution" if C3B["C54_3b"] == "FAIL"
               else "SUPPORTED" if (both_eps and same_all and c1pass)
               else "PARTIAL" if (both_eps and same_nondegen and c1pass)
               else "FALSIFIED")
    rep["verdict_against_the_declared_bar"] = {
        "bar_cells_k_1000": bar,
        "both_endpoints_resolvably_below_1_under_at_least_one_protocol": both_eps,
        "protocols_supporting_per_endpoint": protocols_supporting,
        "direction_identical_in_every_cell_computed": same_all,
        "direction_identical_in_every_non_degenerate_cell": same_nondegen,
        "directions_seen": sorted(set(dirs)),
        "C54_1": "PASS" if c1pass else "FAIL",
        "C54_2": C2["C54_2"], "C54_3_as_written": c3["C54_3"], "C54_3b": C3B["C54_3b"],
        "VERDICT": verdict,
        "merge_or_split_consequence": (
            "the spec states that if the keystone is falsified its merge recommendation reverts "
            "to a split. That consequence is recorded here as the spec's own stated consequence "
            "and NOT as a ruling on record, because the pre-registration record the spec cites does not "
            "exist in this repository (addendum section A). No document is changed by this "
            "stage.")}
    print(f"\nVERDICT against the declared bar: {verdict}")

    # ---------------- write, scan, copy code --------------------------------
    jpath = os.path.join(OUT, "ENDPOINT_ADMISSIBILITY_OVERLAP.json")
    with open(jpath, "w") as fh:
        json.dump(rep, fh, indent=1)
    blob = open(jpath).read()
    hits = [p for p in FORBIDDEN if re.search(p, blob, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) {hits} in the artifact", file=sys.stderr)
        return 8
    shutil.copy2(SELF, os.path.join(OUT, os.path.basename(SELF)))

    # ---------------- OVERLAP.md -------------------------------------------
    L = []
    L.append("# Stage 54 — the keystone: endpoint expression features against the "
             "RNA-interference-admissible gene set\n")
    L.append(f"Run {rep['generated_utc']}. Code `code/54_endpoint_admissibility_overlap.py`, "
             f"sha256[:16] `{CODE_SHA[:16]}`, copied beside this file. Pre-registered in "
             f"`docs/STAGES_53_54_55_SPEC.md` (`{rep['prereg']['spec_sha256_16']}`) and "
             f"`docs/STAGES_53_54_55_PREREG_ADDENDUM.md` "
             f"(`{rep['prereg']['addendum_sha256_16']}`), both written before this ran.\n")
    L.append("## The declared bar, quoted verbatim\n")
    L.append("> " + rep["declared_bar_verbatim"] + "\n")
    L.append(f"## Verdict: **{verdict}**\n")
    L.append("| endpoint | protocol | R at k=1000 | 95% interval | excludes 1 below |")
    L.append("|---|---|---:|---|---|")
    for ep in bar:
        for p, v in bar[ep].items():
            L.append(f"| {ep} | {p} | {v['R']} | {v['ci95']} | "
                     f"{'yes' if v['excludes_1_below'] else 'no'} |")
    L.append("")
    L.append("## Backgrounds\n")
    b = rep["backgrounds"]
    L.append(f"Primary, as specified: **{b['primary_as_specified']['n_admitted']} of "
             f"{b['primary_as_specified']['n_decided']}** admitted, "
             f"f_background **{b['primary_as_specified']['f_background']}**. "
             f"Pool-restricted secondary: "
             f"{b['declared_secondary_pool_restricted']['n_admitted']} of "
             f"{b['declared_secondary_pool_restricted']['n_decided']}, "
             f"f **{b['declared_secondary_pool_restricted']['f_background']}**. "
             f"Excluded as undecided, with an expression row: "
             f"**{b['excluded_from_numerator_and_denominator']['unresolved_or_insufficient_with_an_expression_row']}**.\n")
    L.append("## Controls\n")
    L.append("| control | outcome | what it establishes |")
    L.append("|---|---|---|")
    L.append(f"| C54-1 expression-matched null | **{'PASS' if c1pass else 'FAIL'}** | "
             "whether R survives matching on cohort mean expression and variance |")
    L.append(f"| C54-2 instrument direction | **{C2['C54_2']}** | only whether the direction "
             "survives the restriction to this cohort's gene space; it cannot falsify the "
             "instrument, which stage 39 settled |")
    L.append(f"| C54-3 as written | **{c3['C54_3']}** | nothing: f_endpoint is identically 1, "
             "so this control could not have returned anything else (refusal 23's pattern) |")
    L.append(f"| C54-3b amendment | **{C3B['C54_3b']}** | the statistic resolves an admitted "
             f"fraction of **{cross}** against the background's "
             f"**{round(fP,4)}** at a set size of {kk} |")
    L.append("")
    L.append("## What this stage does not establish\n")
    for s in rep["what_this_stage_does_NOT_establish"]:
        L.append(f"- {s}")
    L.append("")
    L.append("## Where the spec was unrunnable as written\n")
    for d in DEV:
        L.append(f"- **{d.get('spec_names')}** — {d.get('does_not_exist') and 'does not exist. ' or ''}"
                 f"{d.get('reality','')} Substitute: {d['substitute']} ({d['recorded_in']}).")
    L.append("")
    mdp = os.path.join(OUT, "OVERLAP.md")
    txt = "\n".join(L)
    hits = [p for p in FORBIDDEN if re.search(p, txt, re.I)]
    if hits:
        print(f"refusing to finish: forbidden token(s) {hits} in OVERLAP.md", file=sys.stderr)
        return 8
    open(mdp, "w").write(txt)
    print(f"written: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
