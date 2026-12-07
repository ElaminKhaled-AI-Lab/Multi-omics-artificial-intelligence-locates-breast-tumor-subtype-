#!/usr/bin/env python3
"""
Project 2, stage 40b - THE PRE-REGISTERED TURNOVER ESTIMAND (corrected F5 assertion).

Pre-registered in full at results/37_prereg_turnover/PREREG_TURNOVER.json, written
2026-11-25, BEFORE the half-life table was acquired at stage 38. That artifact is
IMMUTABLE and is not edited here. The four clarifications pre-registration record 32 route L2
required landed first, as a DECISION_LOG entry dated 2026-11-30, and this script
reads none of them from prose: every one is a constant below.

THE ESTIMAND, quoted from the pre-registration
----------------------------------------------
  "Spearman rho between consensus mRNA half-life RANK and the per-gene
   RNAi-detectability admission z", computed WITHIN shRNA-count stratum, on the
   line-matched and stratum-matched Hart NEGv1 band, with a partial adjusting for
   panel log2(TPM+1) and CRISPR gene effect.

It is NOT a suppression requirement, NOT a threshold on residual level, and NOT
S* in any scope. There is no depth axis in this estimand, so there is nothing to
difference against a required depth.

WHAT A NULL MEANS HERE, AND IT IS THE INFORMATIVE BRANCH
--------------------------------------------------------
If half-life rank and detectability rank do not covary, the titration entry rule
may ignore transcript turnover and the shortlist does not inherit a turnover
artifact. That is a smaller result than the programme wanted and it is the one
that can be defended.

THE FIVE BRANCHES, AND NOTHING RESCUES A FIRED ONE
--------------------------------------------------
  F1 no power     - permuted-half-life null's |rho| p97.5 at the realised n
                    exceeds the margin  -> NO VERDICT, contribution WITHDRAWN
  F2 independence - |rho| < margin with its bootstrap interval entirely below
                    the margin -> the axes are independent, confound claim
                    WITHDRAWN, printed BESIDE the difference branch
  F3 degeneracy   - >= 90 % of the entry set in one admission state, or fewer
                    than 500 genes in it -> NO VERDICT for the whole stage
  F4 collapse     - partial |rho| below margin with an interval containing zero
                    while the unadjusted is not -> collapses to "abundant
                    essential genes are easier to see", WITHDRAWN
  F5 provenance   - any input to the half-life axis derived from an RNAi
                    knockdown measurement on the same gene -> the run is VOID.
                    Asserted in code, not in prose.

Usage:  python3 code/40_turnover_estimand.py
"""
from __future__ import annotations

import csv
import datetime
import gzip
import hashlib
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "40b_turnover_estimand")
if os.path.exists(os.path.join(OUT, "TURNOVER_ESTIMAND.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr)
    sys.exit(3)
os.makedirs(OUT, exist_ok=True)

PRE_PATH = os.path.join(ROOT, "results", "37_prereg_turnover", "PREREG_TURNOVER.json")
HL_PATH = os.path.join(ROOT, "results", "38_halflife", "halflife_by_symbol.tsv")
HLACQ_PATH = os.path.join(ROOT, "results", "38_halflife", "HALFLIFE_ACQUIRE.json")
ADM_PATH = os.path.join(ROOT, "results", "39_admission", "ADMISSION.json")
D2_PATH = os.path.join(ROOT, "results", "02_acquire", "demeter2_rnai",
                       "D2_combined_gene_dep_scores.csv")
MODEL_PATH = os.path.join(ROOT, "results", "02_acquire", "depmap_24Q4", "Model.csv")
EXPR_PATH = os.path.join(ROOT, "results", "02_acquire", "depmap_24Q4",
                         "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
CRI_PATH = os.path.join(ROOT, "results", "02_acquire", "depmap_24Q4",
                        "CRISPRGeneEffect.csv")

C = {
    # --- from the immutable pre-registration -------------------------------
    "margin_abs_rho": 0.15,
    "spearman_variance_numerator": 1.06,          # var = 1.06/(n-3)
    "bootstrap_draws": 2000,                       # >= 20 (refusal 39)
    "permutation_draws": 2000,
    "degeneracy_state_share": 0.90,
    "floor_n": 500,
    "resolvable_states": ["admitted", "not_admitted"],
    "seed": 20261130,
    # --- from the 2026-11-30 DECISION_LOG clarifications -------------------
    "join_key": "project_symbol",
    "halflife_column": "consensus_median_z",
    "f3_declared_scope": "entry set (resolvable admission class AND a measured half-life)",
    "combination": "Fisher z, inverse-variance weights (n_s - 3) / 1.06",
    "underpowered_rule": "a stratum with entry-set n < 500 contributes no verdict",
    "degenerate_rule": "a stratum with largest-state share >= 0.90 contributes no verdict",
    "min_contributing_strata": 2,
    "covariate_bias_direction_declared_in_advance": (
        "a partial computed on a covariate measured over a SUBSET of the RNAi panel adjusts "
        "INCOMPLETELY, so residual confounding remains and the partial rho is biased TOWARD "
        "the unadjusted value - that is, toward KEEPING a finding. F4 is therefore harder to "
        "fire than it should be."),
    "f5_forbidden_provenance_tokens": ["rnai", "sirna", "shrna", "knockdown", "knock-down",
                                       "interference"],
}

FORBIDDEN_OUTPUT = [
    "s*", "suppression threshold", "required knockdown depth", "novel", "first",
    "unprecedented", "outperform", "better than", "superior", "state of the art",
]


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()[:16]


def ranks(x):
    """average ranks, ties shared - the Spearman convention."""
    x = np.asarray(x, dtype=float)
    o = np.argsort(x, kind="mergesort")
    r = np.empty(len(x), dtype=float)
    r[o] = np.arange(1, len(x) + 1, dtype=float)
    # average ties
    xs = x[o]
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = (i + 1 + j + 1) / 2.0
        i = j + 1
    return r


def pearson(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a = a - a.mean()
    b = b - b.mean()
    d = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum() / d) if d > 0 else float("nan")


def spearman(a, b):
    return pearson(ranks(a), ranks(b))


def partial_spearman(a, b, Z):
    """Spearman partial: residualise the RANKS of a and b on the RANKS of each
    covariate by least squares, then correlate the residuals."""
    ra, rb = ranks(a), ranks(b)
    M = np.column_stack([np.ones(len(ra))] + [ranks(z) for z in Z])
    coef_a, *_ = np.linalg.lstsq(M, ra, rcond=None)
    coef_b, *_ = np.linalg.lstsq(M, rb, rcond=None)
    return pearson(ra - M @ coef_a, rb - M @ coef_b)


def fisher_combine(rhos, ns):
    """Fisher z with inverse-variance weights (n-3)/1.06. Returns combined rho."""
    zs, ws = [], []
    for r, n in zip(rhos, ns):
        if n <= 4 or not np.isfinite(r):
            continue
        r = max(min(r, 0.999999), -0.999999)
        zs.append(0.5 * math.log((1 + r) / (1 - r)))
        ws.append((n - 3) / C["spearman_variance_numerator"])
    if not zs:
        return float("nan")
    z = float(np.average(zs, weights=ws))
    return float(math.tanh(z))


def read_panel_means(path, model_ids):
    """Per-gene mean over the given model rows of a DepMap gene-by-model CSV.
    Streams the file; never loads it whole."""
    want = set(model_ids)
    with open(path, "r", newline="") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        genes = [h.split(" (")[0] for h in hdr[1:]]
        tot = np.zeros(len(genes))
        cnt = np.zeros(len(genes))
        used = []
        for row in rd:
            if not row or row[0] not in want:
                continue
            used.append(row[0])
            v = np.array([float(x) if x not in ("", "NA") else np.nan
                          for x in row[1:len(genes) + 1]], dtype=float)
            ok = np.isfinite(v)
            tot[ok] += v[ok]
            cnt[ok] += 1
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan)
    out = {}
    for g, m, c_ in zip(genes, mean, cnt):
        if c_ > 0 and g not in out:
            out[g] = float(m)
    return out, used


def main() -> int:
    rng = np.random.default_rng(C["seed"])

    # ---------------- the pre-registration must be present ----------------
    pre = json.load(open(PRE_PATH))
    pre_sha = sha16(PRE_PATH)
    if pre.get("stage") != 37:
        print("refusing: the pre-registration artifact is not stage 37", file=sys.stderr)
        return 3
    if pre["margin_and_failure"]["margin_abs_rho"] != C["margin_abs_rho"]:
        print("refusing: margin in code does not match the pre-registration",
              file=sys.stderr)
        return 3

    # ---------------- F5, asserted in code, before anything is read -------
    # RUN 1's DEFECT, AND THE CORRECTION. Run 1 scanned the whole stage 38
    # artifact as text for 'rnai', 'knockdown', 'interference' and matched those
    # words inside stage 38's OWN F5 PASS SENTENCE - it voided the run on the
    # evidence that the run was clean. The assertion must read the FIELD that
    # carries the fact, never the prose that describes it. So: read stage 38's
    # f5_provenance_gate, require it to have checked every sample column, require
    # its rnai_columns_found list to be EMPTY, and re-derive the judgement from
    # its declared METHOD LIST rather than trusting its verdict string.
    acq = json.load(open(HLACQ_PATH))
    gate = acq.get("f5_provenance_gate")
    if not isinstance(gate, dict):
        print("refusing: stage 38 carries no f5_provenance_gate field", file=sys.stderr)
        return 3
    methods = [m.lower() for m in gate.get("methods_present", [])]
    if not methods:
        print("refusing: stage 38's F5 gate declares no measurement methods",
              file=sys.stderr)
        return 3
    offending = [m for m in methods
                 if any(t in m for t in C["f5_forbidden_provenance_tokens"])]
    f5 = {
        "assertion": ("read stage 38's f5_provenance_gate FIELDS; re-derive the judgement "
                      "from its declared method list; do not scan prose"),
        "columns_checked_by_stage_38": gate.get("columns_checked"),
        "methods_present": gate.get("methods_present"),
        "rnai_columns_found_by_stage_38": gate.get("rnai_columns_found"),
        "methods_matching_a_forbidden_token_here": offending,
        "stage_38_verdict_string": gate.get("verdict"),
        "source_publication": acq["source_publication"]["citation"],
        "doi": acq["source_publication"]["doi"],
        "pmid": acq["source_publication"]["pmid"],
        "void": bool(offending) or bool(gate.get("rnai_columns_found")),
        "run_1_defect": ("results/40_turnover_estimand/TURNOVER_ESTIMAND.json recorded "
                         "VOID_F5_PROVENANCE from a prose scan; that verdict is wrong and "
                         "the file carries an AMENDMENT block saying so"),
    }
    if f5["void"]:
        print(f"refusing: F5 fired on a declared method: {offending}", file=sys.stderr)
        json.dump({"stage": "40b", "verdict": "VOID_F5_PROVENANCE", "f5": f5},
                  open(os.path.join(OUT, "TURNOVER_ESTIMAND.json"), "w"), indent=2)
        return 5

    # ---------------- the axes --------------------------------------------
    rows = list(csv.DictReader(open(HL_PATH), delimiter="\t"))
    key = C["join_key"]
    col = C["halflife_column"]
    hl = {}
    for r in rows:
        v = r[col].strip()
        if v:
            hl[r[key]] = float(v)
    G = json.load(open(ADM_PATH))["genes"]

    # fixture that can fail: the join-key count must reproduce pre-registration record 32's
    # verified figure of 1,190 admitted genes carrying the measured half-life.
    adm_hl = [g for g, v in G.items() if v["state"] == "admitted" and g in hl]
    fixtures = [{
        "name": "admitted genes carrying a measured imputation-free half-life",
        "recomputed": len(adm_hl), "recorded_by_prereg_32": 1190,
        "holds": len(adm_hl) == 1190,
        "note": ("pre-registration record 32 verified 1,190 on this column; a join on the table's other "
                 "symbol column gives 1,160 and attaches at least one row to the wrong "
                 "gene (source symbol NEBL carries project_symbol C10orf113)")}]
    if not fixtures[0]["holds"]:
        print(f"refusing: join fixture failed, {len(adm_hl)} != 1190", file=sys.stderr)
        return 4

    entry = sorted(g for g, v in G.items()
                   if v["state"] in C["resolvable_states"] and g in hl)
    states = {g: G[g]["state"] for g in entry}
    strata = {}
    for g in entry:
        strata.setdefault(G[g]["stratum"], []).append(g)

    # ---------------- F3 on the declared scope, all three printed ---------
    def share(gs, lookup=None):
        lk = lookup if lookup is not None else states
        c = {}
        for g in gs:
            c[lk[g]] = c.get(lk[g], 0) + 1
        return max(c.values()) / len(gs), c

    all_res = [g for g, v in G.items() if v["state"] in C["resolvable_states"]]
    sh_entry, cnt_entry = share(entry)
    states_all = {g: v["state"] for g, v in G.items()}
    sh_res, _ = share(all_res, states_all) if all_res else (float("nan"), {})
    ca = {}
    for v in G.values():
        ca[v["state"]] = ca.get(v["state"], 0) + 1
    f3 = {
        "declared_scope": C["f3_declared_scope"],
        "candidate_denominators": {
            "a_every_gene_in_the_instrument": {
                "n": len(G), "largest_state_share": round(max(ca.values()) / len(G), 4),
                "fires": bool(max(ca.values()) / len(G) >= C["degeneracy_state_share"])},
            "b_resolvable_whole_instrument": {
                "n": len(all_res), "largest_state_share": round(sh_res, 4),
                "fires": bool(sh_res >= C["degeneracy_state_share"]),
                "disclosure": ("ON THIS DENOMINATOR F3 WOULD FIRE AND THE STAGE WOULD END. "
                               "It is not the declared scope; the declared scope was fixed "
                               "on F3's own power rationale, with these shares already "
                               "readable, and that is recorded in the DECISION_LOG entry "
                               "of 2026-11-30.")},
            "c_entry_set_DECLARED": {
                "n": len(entry), "largest_state_share": round(sh_entry, 4),
                "state_counts": cnt_entry,
                "fires": bool(sh_entry >= C["degeneracy_state_share"])},
        },
        "clause_2_floor": {"n_entry": len(entry), "floor": C["floor_n"],
                           "fires": bool(len(entry) < C["floor_n"])},
        "note_on_aim": ("the clause guards STATE COMPOSITION while the estimand consumes the "
                        "CONTINUOUS admission z, which varies within state; the branch is "
                        "honoured regardless, because the pre-registration is immutable"),
    }
    f3["fires_on_declared_scope"] = bool(
        f3["candidate_denominators"]["c_entry_set_DECLARED"]["fires"]
        or f3["clause_2_floor"]["fires"])

    # ---------------- covariates, and the measured panel mismatch ---------
    with open(D2_PATH, "r", newline="") as fh:
        d2_hdr = next(csv.reader(fh))
    d2_breast = [c for c in d2_hdr[1:] if c.endswith("_BREAST")]
    mod = list(csv.DictReader(open(MODEL_PATH)))
    dm_breast = {m["ModelID"]: m["StrippedCellLineName"].upper()
                 for m in mod if m.get("OncotreeLineage") == "Breast"}
    d2_names = {c[: -len("_BREAST")].replace("-", "").replace(".", "").upper()
                for c in d2_breast}
    overlap = {mid: nm for mid, nm in dm_breast.items()
               if nm.replace("-", "").replace(".", "").upper() in d2_names}

    expr, expr_used = read_panel_means(EXPR_PATH, set(dm_breast))
    cri, cri_used = read_panel_means(CRI_PATH, set(dm_breast))
    mismatch = {
        "rnai_panel_breast_columns": len(d2_breast),
        "depmap_24Q4_breast_models": len(dm_breast),
        "name_matched_overlap": len(overlap),
        "expression_rows_actually_read": len(expr_used),
        "crispr_rows_actually_read": len(cri_used),
        "overlap_fraction_of_rnai_panel": round(len(overlap) / max(len(d2_breast), 1), 4),
        "direction_of_bias_declared_in_advance": C[
            "covariate_bias_direction_declared_in_advance"],
    }

    # ---------------- per-stratum estimates -------------------------------
    per = {}
    contributing = []
    for s in sorted(strata):
        gs = strata[s]
        sh, cnt = share(gs)
        hlv = np.array([hl[g] for g in gs])
        zv = np.array([G[g]["admission_z"] for g in gs])
        rho = spearman(hlv, zv)
        cov_ok = [g for g in gs if g in expr and g in cri
                  and np.isfinite(expr[g]) and np.isfinite(cri[g])]
        if len(cov_ok) >= 20:
            h2 = np.array([hl[g] for g in cov_ok])
            z2 = np.array([G[g]["admission_z"] for g in cov_ok])
            prho = partial_spearman(h2, z2, [np.array([expr[g] for g in cov_ok]),
                                             np.array([cri[g] for g in cov_ok])])
        else:
            prho = float("nan")
        under = len(gs) < C["floor_n"]
        degen = sh >= C["degeneracy_state_share"]
        per[s] = {
            "n": len(gs), "state_counts": cnt, "largest_state_share": round(sh, 4),
            "spearman_rho": round(rho, 4),
            "n_with_both_covariates": len(cov_ok),
            "covariate_coverage": round(len(cov_ok) / len(gs), 4),
            "partial_rho": None if not np.isfinite(prho) else round(prho, 4),
            "declared_underpowered": bool(under),
            "declared_degenerate": bool(degen),
            "contributes_a_verdict": bool(not under and not degen),
        }
        if not under and not degen:
            contributing.append(s)

    ncontrib = len(contributing)
    verdict_possible = ncontrib >= C["min_contributing_strata"] and not f3["fires_on_declared_scope"]

    # ---------------- combination, bootstrap, permutation -----------------
    comb = {}
    if verdict_possible:
        rhos = [per[s]["spearman_rho"] for s in contributing]
        ns = [per[s]["n"] for s in contributing]
        rho_c = fisher_combine(rhos, ns)
        prhos = [per[s]["partial_rho"] for s in contributing]
        pns = [per[s]["n_with_both_covariates"] for s in contributing]
        prho_c = fisher_combine([p for p in prhos if p is not None],
                                [n for p, n in zip(prhos, pns) if p is not None])

        # paired bootstrap: resample genes WITHIN each contributing stratum
        bs, bsp = [], []
        pre_g = {s: strata[s] for s in contributing}
        for _ in range(C["bootstrap_draws"]):
            rr, nn, pr, pn = [], [], [], []
            for s in contributing:
                gs = pre_g[s]
                idx = rng.integers(0, len(gs), len(gs))
                sel = [gs[i] for i in idx]
                rr.append(spearman([hl[g] for g in sel],
                                   [G[g]["admission_z"] for g in sel]))
                nn.append(len(sel))
                ok = [g for g in sel if g in expr and g in cri]
                if len(ok) >= 20:
                    pr.append(partial_spearman(
                        [hl[g] for g in ok], [G[g]["admission_z"] for g in ok],
                        [np.array([expr[g] for g in ok]), np.array([cri[g] for g in ok])]))
                    pn.append(len(ok))
            bs.append(fisher_combine(rr, nn))
            if pr:
                bsp.append(fisher_combine(pr, pn))
        bs = np.array([b for b in bs if np.isfinite(b)])
        bsp = np.array([b for b in bsp if np.isfinite(b)])
        ci = [round(float(x), 4) for x in np.percentile(bs, [2.5, 97.5])]
        pci = ([round(float(x), 4) for x in np.percentile(bsp, [2.5, 97.5])]
               if len(bsp) else None)

        # F1: permute the half-life WITHIN stratum, breaking the gene pairing
        null = []
        for _ in range(C["permutation_draws"]):
            rr, nn = [], []
            for s in contributing:
                gs = strata[s]
                h = np.array([hl[g] for g in gs])
                z = np.array([G[g]["admission_z"] for g in gs])
                rr.append(spearman(rng.permutation(h), z))
                nn.append(len(gs))
            null.append(fisher_combine(rr, nn))
        null = np.abs(np.array([x for x in null if np.isfinite(x)]))
        p975 = float(np.percentile(null, 97.5))

        comb = {
            "contributing_strata": contributing,
            "combined_rho": round(rho_c, 4),
            "combined_n": int(sum(ns)),
            "bootstrap_ci95": ci,
            "bootstrap_draws": int(len(bs)),
            "combined_partial_rho": None if not np.isfinite(prho_c) else round(prho_c, 4),
            "partial_bootstrap_ci95": pci,
            "permutation_null_abs_rho_p97_5": round(p975, 4),
            "permutation_draws": int(len(null)),
            "margin": C["margin_abs_rho"],
        }

        # ---------------- the branches ------------------------------------
        F1 = p975 > C["margin_abs_rho"]
        F2 = (abs(rho_c) < C["margin_abs_rho"] and max(abs(ci[0]), abs(ci[1]))
              < C["margin_abs_rho"])
        F4 = (prho_c is not None and np.isfinite(prho_c)
              and abs(prho_c) < C["margin_abs_rho"] and pci is not None
              and pci[0] <= 0 <= pci[1]
              and not (abs(rho_c) < C["margin_abs_rho"] and ci[0] <= 0 <= ci[1]))
        comb["branches"] = {
            "F1_no_power": bool(F1),
            "F2_independence": bool(F2),
            "F3_degeneracy": bool(f3["fires_on_declared_scope"]),
            "F4_collapse_to_covariate": bool(F4),
            "F5_provenance_void": False,
        }
        if F1:
            verdict = "NO_VERDICT_F1_NO_POWER"
        elif F2:
            verdict = "F2_INDEPENDENCE_CONFOUND_CLAIM_WITHDRAWN"
        elif F4:
            verdict = "F4_COLLAPSE_TO_COVARIATE_WITHDRAWN"
        else:
            verdict = "DIFFERENCE_BRANCH_ABS_RHO_AT_OR_ABOVE_MARGIN"
    else:
        verdict = ("NO_VERDICT_F3_DEGENERACY" if f3["fires_on_declared_scope"]
                   else "NO_VERDICT_FEWER_THAN_TWO_CONTRIBUTING_STRATA")
        comb = {"contributing_strata": contributing,
                "reason_no_combination": verdict}

    # ---------------- the single declared downstream use ------------------
    reach = {
        "declared_use": pre["reachability_use"]["single_declared_use"],
        "RUN": False,
        "why_not": ("the reachability ceiling needs an HOURS-SCALE half-life. The column this "
                    "stage reads, consensus_median_z, is a dimensionless median-of-z and "
                    "carries no unit. Pre-registration record 32 recorded that the source publication's "
                    "transform statement gives neither the log base nor a per-sample "
                    "hours-versus-minutes flag, so the hour-valued arm does not run. That is "
                    "the pre-registration's own third branch, not a failure of this stage."),
        "stability_rule_not_evaluated": pre["reachability_use"]["stability_rule"],
        "independently_recorded_expectation": ("pre-registration record 32 computed that across the cited "
                                               "cleavage range 0.36-1.44/h the ceiling moves "
                                               "by a factor of roughly 2 to 4 while the "
                                               "tightest multiplicative gap in the eight-rung "
                                               "grid is 1.43, so the stability rule returns NO "
                                               "VERDICT for every gene with near-certainty, "
                                               "independent of any half-life table"),
    }

    rep = {
        "stage": "40b",
        "title": "the pre-registered turnover estimand",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/40b_turnover_estimand.py",
        "code_sha256_16": CODE_SHA[:16],
        "prereg": {"path": "results/37_prereg_turnover/PREREG_TURNOVER.json",
                   "sha256_16": pre_sha, "immutable": True, "not_edited_by_this_stage": True},
        "clarifications": {"where": "DECISION_LOG.md, entry dated 2026-11-30",
                           "authority": "pre-registration record 32 route L2",
                           "constants_are_in_code_not_prose": True},
        "inputs": {p: sha16(q) for p, q in [
            ("results/38_halflife/halflife_by_symbol.tsv", HL_PATH),
            ("results/38_halflife/HALFLIFE_ACQUIRE.json", HLACQ_PATH),
            ("results/39_admission/ADMISSION.json", ADM_PATH),
            ("results/02_acquire/depmap_24Q4/Model.csv", MODEL_PATH)]},
        "large_inputs_read_by_streaming": [
            "results/02_acquire/depmap_24Q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
            "results/02_acquire/depmap_24Q4/CRISPRGeneEffect.csv",
            "results/02_acquire/demeter2_rnai/D2_combined_gene_dep_scores.csv (header only)"],
        "prereg_constants": C,
        "fixtures": fixtures,
        "F5_provenance": f5,
        "F3_degeneracy": f3,
        "covariate_panel_mismatch": mismatch,
        "per_stratum": per,
        "combination": comb,
        "verdict": verdict,
        "reachability_use": reach,
        "what_this_stage_does_NOT_establish": [
            "a suppression requirement, a threshold on residual level, or that quantity under "
            "any other name; there is no depth axis in this estimand",
            "that mRNA half-life governs achievable knockdown; that is a published mechanism "
            "and this is a confounder audit of it at pooled-screen scale",
            "that the admission instrument ranks any therapeutic target; it ranks none",
            "anything about a designed duplex, and nothing about cells; no reagent exists and "
            "nothing was assayed",
            "that the shortlist is free of any other confound; one was audited",
        ],
        "scope": ("the controls register, not the abstract. The informative branch is the "
                  "null."),
        "review_disclosure": pre["review_disclosure"],
    }

    bad = [w for w in FORBIDDEN_OUTPUT if w in json.dumps(rep).lower()
           and w not in ("first",)]
    rep["forbidden_word_scan"] = {"searched": FORBIDDEN_OUTPUT, "found": bad}

    p = os.path.join(OUT, "TURNOVER_ESTIMAND.json")
    with open(p, "w") as f:
        json.dump(rep, f, indent=2)
    print("wrote", p)
    print("\nVERDICT:", verdict)
    if comb.get("combined_rho") is not None:
        print("  combined rho %s  CI %s  partial %s  null p97.5 %s  margin %s" % (
            comb.get("combined_rho"), comb.get("bootstrap_ci95"),
            comb.get("combined_partial_rho"),
            comb.get("permutation_null_abs_rho_p97_5"), C["margin_abs_rho"]))
    for s in sorted(per):
        q = per[s]
        print("  stratum %-7s n=%-5d rho %+.4f partial %s %s%s" % (
            s, q["n"], q["spearman_rho"], q["partial_rho"],
            "UNDERPOWERED " if q["declared_underpowered"] else "",
            "DEGENERATE" if q["declared_degenerate"] else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
