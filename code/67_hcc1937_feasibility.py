#!/usr/bin/env python3
"""
Stage 67 - MODEL-SIDE FEASIBILITY OF THE ADMITTED SET IN HCC1937.

Authority: pre-registration record 32, section 3.5, route B2 "model-side feasibility of
the admitted set in HCC1937" (amended and renamed), at
  preregistration/record-32.md
plus the stage-67 assignment. Serves OBJECTIVE 5 ONLY. The Objective 6
traceability claim that route B2 first made is STRUCK by the pre-registration record's own
amendment and is not made here.

WHAT THIS STAGE DOES
  Looks up each of the admitted genes of results/39_admission/ADMISSION.json in
  HCC1937 (ACH-000223) and counts four things under PRE-FIXED criteria:
    (a) carries an HCC1937 expression value,
    (b) carries an HCC1937 Chronos CRISPR gene effect,
    (c) clears the pre-fixed expression floor log2(TPM+1) >= 1.0,
    (d) passes the conventional essentiality cut gene effect <= -1.0.
  The looser -0.5 cut is computed and LABELLED POST HOC everywhere it appears.

TWO CONTROLS, BOTH OF WHICH RUN HERE
  C1  The cross-assay reproducibility of the line's selectivity percentile
      within the breast panel - the falsifier that already fired in review.
      Re-measured from DEMETER2 RNAi (_BREAST columns) against DepMap CRISPR
      (breast lines from Model.csv): r squared, Spearman rho, bottom-decile
      concordance against its chance expectation.
  C2  A leave-HCC1937-out admission z. HCC1937 is one of the 82 DEMETER2
      _BREAST columns that BUILT the admission z, so this is the circularity
      that is actually present. The rule is re-implemented from
      results/39_admission/39_admission_instrument.py and validated against
      that artifact's own numbers before the column is dropped.

FIXTURES THAT CAN FAIL (a silently broken loader must not survive this stage)
  F1  HCC1937 log2(TPM+1) for RPL9, RPS14, ALDOA must equal
      results/03_cellline/cellline_m11.json to 1e-9.
  F2  HCC1937 CRISPR gene effect for the same three must equal it to 1e-9.
  F3  The breast-panel percentile and panel n for the same three must equal it
      (60.4 / 69.8 / 67.9 and 48 / 53 / 53).
  F4  Model.csv must give 96 breast models, and 53 breast models must carry a
      CRISPR row.
  F5  The re-implemented admission rule, run on all 82 _BREAST columns, must
      reproduce ADMISSION.json's five stratum bands and the per-gene z and
      state for every one of the 17,309 genes it records.
  F6  ADMISSION.json must report 1,345 admitted and 82 panel columns.
  Any failure exits non-zero and writes nothing.

EXIT CODES
  0 success
  2 PROJECT2_ROOT absent, or a required input absent
  3 the output artifact already exists (outputs are immutable)
  4 HCC1937 / ACH-000223 not verified in Model.csv
  5 a fixture failed
  6 the absent-target control ANKRD60 reached a candidate list
  7 a forbidden word reached the artifact
"""

import csv
import hashlib
import json
import os
import re
import shutil
import statistics
import sys
from datetime import datetime, timezone

import numpy as np

STAGE = "67_hcc1937_feasibility"

# ---------------------------------------------------------------------------
# PRE-REGISTERED CONSTANTS
# ---------------------------------------------------------------------------
TARGET_MODEL_ID = "ACH-000223"          # HCC1937, verified against Model.csv
TARGET_LINE_NAME = "HCC1937"
D2_TARGET_COLUMN = "HCC1937_BREAST"     # the DEMETER2 column for the same line

EXPR_FLOOR_LOG2_TPM1 = 1.0              # pre-fixed in stage 03, not here
ESSENTIAL_CUT = -1.0                    # the conventional cut, pre-fixed
POST_HOC_CUT = -0.5                     # LABELLED POST HOC wherever it appears

# C1, the cross-assay reproducibility control.
BOTTOM_DECILE_Q = 0.10
# The consequence was pre-registered by the pre-registration record BEFORE this run; the
# measured figures, however, were already reported in that review, so the bar
# below is NOT blind and the artifact says so in those words.
C1_RESCUE_R2 = 0.25                     # percentile stays only if r2 >= this
C1_RESCUE_DECILE_FACTOR = 2.0           # and concordance >= this x chance

# C2, the leave-one-out admission z: the rule of stage 39, re-implemented.
PANEL_SUFFIX = "_BREAST"
MIN_PANEL_LINES = 20
MIN_NEG_PER_STRATUM = 15
Z_CUT = -2.0
CI_Z = 1.96
SHRNA_BINS = [(1, 4), (5, 5), (6, 9), (10, 20), (21, 10 ** 6)]

ABSENT_TARGET_CONTROL = "ANKRD60"       # stage 48; never a candidate

FORBIDDEN = [
    "first", "novel", "unprecedented", "for the first time", "unoccupied",
    "state of the art", "outperform", "better than", "superior",
]
FIXTURE_GENES = ["RPL9", "RPS14", "ALDOA"]


def die(code, msg):
    sys.stderr.write(f"REFUSED (exit {code}): {msg}\n")
    sys.exit(code)


def sha16(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def gene_of(rowname):
    """DEMETER2 row names are 'SYMBOL (ENTREZ)'."""
    return rowname.split(" (")[0].strip().strip('"')


def read_set(path):
    out = set()
    with open(path) as fh:
        for i, line in enumerate(fh):
            t = line.strip().split("\t")[0].strip()
            if not t:
                continue
            if i == 0 and t.upper() in ("GENE", "GENE_SYMBOL", "SYMBOL"):
                continue
            out.add(t)
    return out


def stratum_of(n):
    for lo, hi in SHRNA_BINS:
        if lo <= n <= hi:
            return f"{lo}-{hi if hi < 10 ** 6 else 'max'}"
    return None


def spearman(a, b):
    # average ranks, ties shared
    ra = _avg_rank(a)
    rb = _avg_rank(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def _avg_rank(x):
    x = np.asarray(x, dtype=float)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=float)
    sx = x[order]
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and sx[j + 1] == sx[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return ranks


def pct_below(values, mine):
    """Stage 03's definition, reused verbatim: the percent of panel values
    strictly below this line's value, the panel including this line."""
    if mine is None or not values:
        return None
    return sum(1 for v in values if v < mine) / len(values) * 100.0


def admission_from_means(stats, shrna, NEG):
    """Stage 39's rule, re-implemented. `stats` maps gene -> dict with n, mean,
    sd, median (or just n when fewer than two values). Returns (bands, genes)."""
    per_stratum_neg = {}
    for g in NEG:
        rec = stats.get(g)
        if not rec or rec["n"] < MIN_PANEL_LINES or "mean" not in rec:
            continue
        s = stratum_of(shrna.get(g, 0))
        if s is None:
            continue
        per_stratum_neg.setdefault(s, []).append(rec["mean"])
    bands = {}
    for s, vals in per_stratum_neg.items():
        if len(vals) < MIN_NEG_PER_STRATUM:
            bands[s] = {"usable": False, "n_neg": len(vals)}
            continue
        c, sd = statistics.fmean(vals), statistics.stdev(vals)
        if not (sd > 0):
            die(5, f"stratum {s}: band spread {sd} is not usable")
        bands[s] = {"usable": True, "n_neg": len(vals),
                    "center": round(c, 6), "spread": round(sd, 6)}
    out = {}
    for g, rec in stats.items():
        s = stratum_of(shrna.get(g, 0))
        if (rec["n"] < MIN_PANEL_LINES or "mean" not in rec or s is None
                or not bands.get(s, {}).get("usable")):
            out[g] = {"state": "information_insufficient", "stratum": s,
                      "panel_lines": rec["n"]}
            continue
        b = bands[s]
        z = (rec["mean"] - b["center"]) / b["spread"]
        se = (rec["sd"] / (rec["n"] ** 0.5)) / b["spread"]
        lo, hi = z - CI_Z * se, z + CI_Z * se
        if hi < Z_CUT:
            state = "admitted"
        elif lo > Z_CUT:
            state = "not_admitted"
        else:
            state = "not_resolved_at_this_reagent_depth"
        out[g] = {"state": state, "stratum": s, "panel_lines": rec["n"],
                  "admission_z": round(z, 4),
                  "admission_z_ci95": [round(lo, 4), round(hi, 4)]}
    return bands, out


def main():
    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT is unset or not a directory")
    if not os.path.isfile(os.path.join(root, "PROJECT2_ROOT")):
        die(2, f"{root}/PROJECT2_ROOT is absent")
    me = os.path.abspath(__file__)
    code_digest = sha16(me)

    dm = os.path.join(root, "results/02_acquire/depmap_24Q4")
    d2d = os.path.join(root, "results/02_acquire/demeter2_rnai")
    gsd = os.path.join(root, "results/02_acquire/reference_genesets")
    P = {
        "admission": os.path.join(root, "results/39_admission/ADMISSION.json"),
        "cellline03": os.path.join(root, "results/03_cellline/cellline_m11.json"),
        "model": os.path.join(dm, "Model.csv"),
        "expr": os.path.join(dm, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"),
        "crispr": os.path.join(dm, "CRISPRGeneEffect.csv"),
        "d2": os.path.join(d2d, "D2_combined_gene_dep_scores.csv"),
        "shrna": os.path.join(d2d, "shRNA-mapping.csv"),
        "negv1": os.path.join(gsd, "NEGv1.txt"),
        "cegv2": os.path.join(gsd, "CEGv2.txt"),
    }
    for k, p in P.items():
        if not os.path.isfile(p):
            die(2, f"required input absent: {k} -> {p}")

    outdir = os.path.join(root, "results", STAGE)
    outjson = os.path.join(outdir, "HCC1937_FEASIBILITY.json")
    if os.path.exists(outjson):
        die(3, f"{outjson} exists; outputs are immutable, a correction is a "
               "new run under a new stage letter")

    fixtures = []

    def fixture(name, ok, detail):
        fixtures.append({"fixture": name, "held": bool(ok), "detail": detail})
        if not ok:
            die(5, f"FIXTURE FAILED: {name}: {detail}")

    # ---------------- 0. admission artifact -----------------------------
    with open(P["admission"]) as fh:
        adm = json.load(fh)
    counts39 = adm["counts_by_state"]
    fixture("F6_admission_counts",
            counts39["admitted"] == 1345
            and adm["prereg_constants"]["panel_columns"] == 82,
            f"ADMISSION.json admitted={counts39['admitted']} "
            f"panel_columns={adm['prereg_constants']['panel_columns']}; "
            "expected 1345 and 82")
    admitted = sorted(g for g, r in adm["genes"].items()
                      if r["state"] == "admitted")
    if len(admitted) != 1345:
        die(5, f"admitted symbols recount {len(admitted)} != 1345")
    if ABSENT_TARGET_CONTROL in admitted:
        die(6, f"{ABSENT_TARGET_CONTROL} is the absent-target control and must "
               "not enter any candidate set")

    with open(P["cellline03"]) as fh:
        c03 = json.load(fh)

    # ---------------- 1. Model.csv, identity ----------------------------
    breast_ids, ident = set(), None
    with open(P["model"], newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("OncotreeLineage") == "Breast":
                breast_ids.add(row["ModelID"])
            if row["ModelID"] == TARGET_MODEL_ID:
                ident = row
    if ident is None:
        die(4, f"{TARGET_MODEL_ID} is not in Model.csv")
    if ident.get("StrippedCellLineName") != TARGET_LINE_NAME:
        die(4, f"{TARGET_MODEL_ID} is "
               f"{ident.get('StrippedCellLineName')!r}, not {TARGET_LINE_NAME}")
    if TARGET_MODEL_ID not in breast_ids:
        die(4, f"{TARGET_MODEL_ID} is not in the Breast lineage")
    fixture("F4a_breast_models_96", len(breast_ids) == 96,
            f"Model.csv Breast lineage models = {len(breast_ids)}; stage 03 "
            "recorded 96")

    # ---------------- 2. expression, HCC1937 row only -------------------
    sys.stderr.write("reading the expression header ...\n")
    with open(P["expr"], encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        expr_col, expr_dup = {}, set()
        for j, c in enumerate(hdr):
            if j == 0:
                continue
            s = c.split(" (")[0].strip().strip('"')
            if s in expr_col:
                expr_dup.add(s)
            else:
                expr_col[s] = j
        expr_row = None
        for line in fh:
            if line.startswith(TARGET_MODEL_ID + ","):
                expr_row = line.rstrip("\n").split(",")
                break
    if expr_row is None:
        die(2, f"{TARGET_MODEL_ID} has no row in the expression matrix")

    def expr_of(g):
        j = expr_col.get(g)
        if j is None or j >= len(expr_row):
            return None
        v = expr_row[j].strip()
        if v == "" or v.upper() == "NA":
            return None
        try:
            return float(v)
        except ValueError:
            return None

    f1 = {g: expr_of(g) for g in FIXTURE_GENES}
    f1_ref = {g: c03["expression"]["per_gene"][g]["hcc1937_log2_tpm1"]
              for g in FIXTURE_GENES}
    fixture("F1_expression_three_genes",
            all(f1[g] is not None and abs(f1[g] - f1_ref[g]) < 1e-9
                for g in FIXTURE_GENES),
            f"measured {f1} against results/03_cellline/cellline_m11.json "
            f"{f1_ref}")

    # ---------------- 3. CRISPR, the breast rows ------------------------
    sys.stderr.write("reading the CRISPR matrix (breast rows only) ...\n")
    with open(P["crispr"], encoding="utf-8") as fh:
        chdr = fh.readline().rstrip("\n").split(",")
        cr_col, cr_dup = {}, set()
        for j, c in enumerate(chdr):
            if j == 0:
                continue
            s = c.split(" (")[0].strip().strip('"')
            if s in cr_col:
                cr_dup.add(s)
            else:
                cr_col[s] = j
        cr_rows = {}
        for line in fh:
            mid = line[:line.find(",")]
            if mid in breast_ids:
                cr_rows[mid] = line.rstrip("\n").split(",")
    if TARGET_MODEL_ID not in cr_rows:
        die(2, f"{TARGET_MODEL_ID} has no CRISPR row")
    fixture("F4b_breast_models_with_crispr_53", len(cr_rows) == 53,
            f"breast models with a CRISPR row = {len(cr_rows)}; stage 03 "
            "recorded 53")

    def fnum(f, j):
        if j is None or j >= len(f):
            return None
        v = f[j].strip()
        if v == "" or v.upper() == "NA":
            return None
        try:
            return float(v)
        except ValueError:
            return None

    tgt_row = cr_rows[TARGET_MODEL_ID]

    def crispr_panel(g):
        """(hcc1937 value, sorted panel values) for one gene."""
        j = cr_col.get(g)
        if j is None:
            return None, []
        vals = []
        for f in cr_rows.values():
            v = fnum(f, j)
            if v is not None:
                vals.append(v)
        return fnum(tgt_row, j), sorted(vals)

    f2, f3 = {}, {}
    for g in FIXTURE_GENES:
        mine, vals = crispr_panel(g)
        f2[g] = mine
        f3[g] = {"n": len(vals),
                 "pct": round(pct_below(vals, mine), 1) if vals else None}
    f2_ref = {g: c03["dependency"]["per_gene"][g]["hcc1937_gene_effect"]
              for g in FIXTURE_GENES}
    f3_ref = {g: {"n": c03["dependency"]["per_gene"][g]["breast_panel_n"],
                  "pct": c03["dependency"]["per_gene"][g]
                  ["hcc1937_percentile_among_breast"]}
              for g in FIXTURE_GENES}
    fixture("F2_crispr_effect_three_genes",
            all(f2[g] is not None and abs(f2[g] - f2_ref[g]) < 1e-9
                for g in FIXTURE_GENES),
            f"measured {f2} against stage 03 {f2_ref}")
    fixture("F3_breast_percentile_three_genes", f3 == f3_ref,
            f"measured {f3} against stage 03 {f3_ref}")

    # ---------------- 4. the four counts over the admitted set ----------
    per_gene = {}
    n_expr = n_crispr = n_floor = n_ess = n_posthoc = 0
    n_both = n_floor_and_ess = 0
    for g in admitted:
        e = expr_of(g)
        d = fnum(tgt_row, cr_col.get(g))
        rec = {"expression_log2_tpm1": e, "crispr_gene_effect": d}
        if e is not None:
            n_expr += 1
            rec["clears_expression_floor"] = bool(e >= EXPR_FLOOR_LOG2_TPM1)
            if rec["clears_expression_floor"]:
                n_floor += 1
        else:
            rec["clears_expression_floor"] = None
        if d is not None:
            n_crispr += 1
            rec["passes_conventional_essentiality_cut"] = bool(d <= ESSENTIAL_CUT)
            rec["passes_POST_HOC_minus_0_5_cut"] = bool(d <= POST_HOC_CUT)
            if rec["passes_conventional_essentiality_cut"]:
                n_ess += 1
            if rec["passes_POST_HOC_minus_0_5_cut"]:
                n_posthoc += 1
        else:
            rec["passes_conventional_essentiality_cut"] = None
            rec["passes_POST_HOC_minus_0_5_cut"] = None
        if e is not None and d is not None:
            n_both += 1
        if rec["clears_expression_floor"] and \
                rec["passes_conventional_essentiality_cut"]:
            n_floor_and_ess += 1
        per_gene[g] = rec

    # ---------------- 5. DEMETER2: full panel, leave-out, percentile ----
    sys.stderr.write("counting shRNAs per gene ...\n")
    shrna = {}
    with open(P["shrna"]) as fh:
        r = csv.reader(fh)
        next(r)
        for row in r:
            sym = row[1]
            if sym.startswith("NO_CURRENT"):
                continue
            for g in sym.split(","):
                g = g.strip()
                if g:
                    shrna[g] = shrna.get(g, 0) + 1

    NEG = read_set(P["negv1"])
    CEG = read_set(P["cegv2"])
    if NEG & CEG:
        die(2, "the control sets intersect; stage 39's gate 6 would have fired")

    sys.stderr.write("streaming the DEMETER2 matrix ...\n")
    with open(P["d2"]) as fh:
        dh = next(fh).rstrip("\n").split(",")
    panel_idx = [i for i, h in enumerate(dh)
                 if h.strip('"').endswith(PANEL_SUFFIX)]
    panel_names = [dh[i].strip('"') for i in panel_idx]
    if len(panel_idx) != 82:
        die(5, f"{len(panel_idx)} {PANEL_SUFFIX} columns, not the 82 "
               "ADMISSION.json records")
    if D2_TARGET_COLUMN not in panel_names:
        die(4, f"{D2_TARGET_COLUMN} is not among the {PANEL_SUFFIX} columns")
    tgt_pos = panel_names.index(D2_TARGET_COLUMN)

    stats_full, stats_lo, rnai_pct = {}, {}, {}
    with open(P["d2"]) as fh:
        next(fh)
        for line in fh:
            parts = line.rstrip("\n").split(",")
            g = gene_of(parts[0])
            vals, mine = [], None
            for k, i in enumerate(panel_idx):
                v = parts[i].strip()
                if v and v != "NA":
                    try:
                        fv = float(v)
                    except ValueError:
                        continue
                    vals.append(fv)
                    if k == tgt_pos:
                        mine = fv
            lo_vals = [v for v in vals]
            if mine is not None:
                lo_vals.remove(mine)
            if mine is not None and vals:
                rnai_pct[g] = pct_below(sorted(vals), mine)
            for store, vv in ((stats_full, vals), (stats_lo, lo_vals)):
                if len(vv) < 2:
                    store[g] = {"n": len(vv)}
                else:
                    store[g] = {"n": len(vv), "mean": statistics.fmean(vv),
                                "sd": statistics.stdev(vv),
                                "median": statistics.median(vv)}

    # F5: the re-implemented rule must reproduce stage 39 exactly.
    bands_full, genes_full = admission_from_means(stats_full, shrna, NEG)
    band_mismatch = []
    for s, b in adm["bands_by_stratum"].items():
        mine_b = bands_full.get(s)
        if mine_b is None or mine_b.get("usable") != b.get("usable") or \
                mine_b.get("n_neg") != b.get("n_neg") or \
                mine_b.get("center") != b.get("center") or \
                mine_b.get("spread") != b.get("spread"):
            band_mismatch.append({"stratum": s, "stage39": b, "here": mine_b})
    state_mismatch, z_mismatch = 0, 0
    for g, r39 in adm["genes"].items():
        mine_g = genes_full.get(g)
        if mine_g is None or mine_g["state"] != r39["state"]:
            state_mismatch += 1
            continue
        if "admission_z" in r39 and \
                abs(mine_g.get("admission_z", 0) - r39["admission_z"]) > 1e-4:
            z_mismatch += 1
    fixture("F5_rule_reimplementation_matches_stage39",
            not band_mismatch and state_mismatch == 0 and z_mismatch == 0,
            f"{len(band_mismatch)} band mismatches, {state_mismatch} state "
            f"mismatches and {z_mismatch} z mismatches over "
            f"{len(adm['genes'])} genes recorded by stage 39"
            + (f"; {band_mismatch[:2]}" if band_mismatch else ""))

    # ---------------- 6. CONTROL 1, cross-assay percentile --------------
    def c1(gene_list, label):
        xs, ys = [], []
        for g in gene_list:
            rp = rnai_pct.get(g)
            if rp is None:
                continue
            mine, vals = crispr_panel(g)
            if mine is None or not vals:
                continue
            xs.append(pct_below(vals, mine))
            ys.append(rp)
        if len(xs) < 20:
            return {"set": label, "n": len(xs),
                    "verdict": "too few paired genes to measure"}
        a, b = np.array(xs), np.array(ys)
        r = float(np.corrcoef(a, b)[0, 1])
        rho = spearman(a, b)
        qa = float(np.quantile(a, BOTTOM_DECILE_Q))
        qb = float(np.quantile(b, BOTTOM_DECILE_Q))
        ia, ib = a <= qa, b <= qb
        n_a = int(ia.sum())
        both = int((ia & ib).sum())
        conc = both / n_a if n_a else None
        chance = float(ib.mean())
        return {
            "set": label, "n_paired_genes": len(xs),
            "crispr_percentile_vs_rnai_percentile_pearson_r": round(r, 4),
            "r_squared": round(r * r, 4),
            "spearman_rho": round(rho, 4),
            "bottom_decile_cut_crispr_percentile": round(qa, 4),
            "bottom_decile_cut_rnai_percentile": round(qb, 4),
            "n_in_crispr_bottom_decile": n_a,
            "n_in_both_bottom_deciles": both,
            "bottom_decile_concordance": round(conc, 4) if conc is not None else None,
            "chance_expectation": round(chance, 4),
            "concordance_over_chance": round(conc / chance, 4)
            if conc and chance else None,
        }

    c1_admitted = c1(admitted, "the 1,345 admitted genes")
    c1_all = c1(sorted(set(rnai_pct) & set(cr_col)),
                "every gene with a percentile in both assays")

    def rescued(block):
        return bool(block.get("r_squared", 0) >= C1_RESCUE_R2
                    and (block.get("concordance_over_chance") or 0)
                    >= C1_RESCUE_DECILE_FACTOR)

    c1_verdict = {
        "pre_registered_rescue_condition":
            f"the percentile is reported only if r^2 >= {C1_RESCUE_R2} AND "
            f"bottom-decile concordance >= {C1_RESCUE_DECILE_FACTOR} x chance, "
            "on the admitted set",
        "the_bar_is_not_blind":
            "pre-registration record 32 already reported r^2 about 0.03 and "
            "bottom-decile concordance at chance for this control, so the "
            "numbers were seen before this bar was written down. The bar is "
            "recorded as NOT BLIND. What this run adds is the re-measurement "
            "from the files, with the gene sets and the chance expectation "
            "stated, not an independent test of the same hypothesis.",
        "both_answers_were_reachable":
            "yes, in the arithmetic: r^2 is unbounded above within [0,1] and "
            "the two percentiles are computed from two separate screens with "
            "no shared values, so a reproducible percentile would have "
            "returned a high r^2 and a concordance far above 0.1. The "
            "condition is not decidable before the data are read.",
        "rescued_on_admitted_set": rescued(c1_admitted),
        "consequence":
            "the line's selectivity percentile within the breast panel is "
            "WITHDRAWN as a reported quantity of this programme"
            if not rescued(c1_admitted) else
            "the rescue condition was met on the admitted set; the percentile "
            "may be reported, with this control cited beside it",
    }

    # ---------------- 7. CONTROL 2, leave-HCC1937-out admission ---------
    bands_lo, genes_lo = admission_from_means(stats_lo, shrna, NEG)
    changed, transitions = [], {}
    n_lost_a_line = 0
    for g in admitted:
        a = adm["genes"][g]
        b = genes_lo.get(g)
        if b is None:
            transitions["admitted -> absent from the leave-out run"] = \
                transitions.get("admitted -> absent from the leave-out run", 0) + 1
            changed.append({"gene": g, "to": "absent"})
            continue
        if b["panel_lines"] < a["panel_lines"]:
            n_lost_a_line += 1
        if b["state"] != "admitted":
            key = f"admitted -> {b['state']}"
            transitions[key] = transitions.get(key, 0) + 1
            changed.append({
                "gene": g, "to": b["state"],
                "z_full": a.get("admission_z"),
                "z_leave_out": b.get("admission_z"),
                "ci95_leave_out": b.get("admission_z_ci95"),
            })
    dz = [genes_lo[g]["admission_z"] - adm["genes"][g]["admission_z"]
          for g in admitted
          if g in genes_lo and "admission_z" in genes_lo[g]
          and "admission_z" in adm["genes"][g]]
    dz = np.array(dz)

    # the frozen-band variant: drop the column but keep stage 39's own bands
    frozen_changed = 0
    for g in admitted:
        rec = stats_lo.get(g)
        if not rec or "mean" not in rec:
            frozen_changed += 1
            continue
        s = stratum_of(shrna.get(g, 0))
        b39 = adm["bands_by_stratum"].get(s or "", {})
        if not b39.get("usable") or rec["n"] < MIN_PANEL_LINES:
            frozen_changed += 1
            continue
        z = (rec["mean"] - b39["center"]) / b39["spread"]
        se = (rec["sd"] / (rec["n"] ** 0.5)) / b39["spread"]
        if not (z + CI_Z * se < Z_CUT):
            frozen_changed += 1

    c2 = {
        "what_is_dropped":
            f"the single DEMETER2 column {D2_TARGET_COLUMN}, one of the "
            f"{len(panel_idx)} {PANEL_SUFFIX} columns that built the "
            "admission z",
        "rule_source": "results/39_admission/39_admission_instrument.py, "
                       "re-implemented and validated by fixture F5",
        "primary_variant":
            "bands RECOMPUTED from the 81-line panel means, because the NEGv1"
            " band is itself a function of the panel",
        "panel_columns_full": len(panel_idx),
        "panel_columns_leave_out": len(panel_idx) - 1,
        "admitted_genes_tested": len(admitted),
        "admitted_genes_that_lost_a_panel_line": n_lost_a_line,
        "n_changed_state": len(changed),
        "fraction_changed_state": round(len(changed) / len(admitted), 6),
        "transitions": transitions,
        "genes_that_changed_state": changed,
        "delta_admission_z_leave_out_minus_full": {
            "n": int(dz.size),
            "mean": round(float(dz.mean()), 6) if dz.size else None,
            "sd": round(float(dz.std(ddof=1)), 6) if dz.size > 1 else None,
            "min": round(float(dz.min()), 6) if dz.size else None,
            "max": round(float(dz.max()), 6) if dz.size else None,
            "max_abs": round(float(np.abs(dz).max()), 6) if dz.size else None,
            "note": "leave-out z minus stage 39 z, over admitted genes that "
                    "carry a z in both runs",
        },
        "secondary_variant_bands_frozen_at_stage_39": {
            "n_of_1345_no_longer_admitted": frozen_changed,
            "why_it_is_secondary":
                "freezing the band holds a quantity fixed that the dropped "
                "column helped compute, so it answers a narrower question "
                "than the primary variant",
        },
        "both_answers_were_reachable":
            "yes. A single line out of 82 can move a gene's interval across "
            "the cut whenever the interval lies near it, and stage 39 records "
            "1,181 genes whose interval already spans the cut, so a non-zero "
            "count was available. The measured count is reported as it came "
            "out; no bar was set on it.",
        "interpretation":
            "this measures how much of the admitted set depends on the line "
            "it is being applied to. It does not make the instrument "
            "independent of the panel, and it does not license applying a "
            "panel-level quantity to a single line.",
    }

    # ---------------- 8. assemble ---------------------------------------
    not_expr = [g for g in admitted if per_gene[g]["expression_log2_tpm1"] is None]
    not_crispr = [g for g in admitted
                  if per_gene[g]["crispr_gene_effect"] is None]

    out = {
        "stage": "67",
        "stage_dir": STAGE,
        "title": "Model-side feasibility of the admitted set in HCC1937",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "code_file": me,
        "code_sha256_16": code_digest,
        "authority": {
            "licensed_by":
                "pre-registration record 32, section 3.5, route B2 "
                "'model-side feasibility of the admitted set in HCC1937' "
                "(amended and renamed), plus the stage-67 assignment",
            "pre_registration_record":
                "preregistration/record-32.md",
            "objective_served": "Objective 5 only",
            "objective_6_claim": "STRUCK by the pre-registration record's own amendment to "
                                 "route B2 and not made here",
        },
        "line_identity": {
            "model_id": TARGET_MODEL_ID,
            "verified_against": P["model"],
            "stripped_cell_line_name": ident.get("StrippedCellLineName"),
            "oncotree_lineage": ident.get("OncotreeLineage"),
            "oncotree_subtype": ident.get("OncotreeSubtype"),
            "rrid": ident.get("RRID"),
            "demeter2_column": D2_TARGET_COLUMN,
            "breast_lineage_models_in_release": len(breast_ids),
            "breast_models_with_a_crispr_row": len(cr_rows),
            "caveat": "this is DepMap's record of the line, not an "
                      "authentication of any vial. Nothing was assayed.",
        },
        "inputs": {k: {"path": p, "sha256_16": sha16(p)} for k, p in P.items()},
        "prereg_constants": {
            "expression_floor_log2_tpm1": EXPR_FLOOR_LOG2_TPM1,
            "expression_floor_source":
                "fixed in results/03_cellline/cellline_m11.json "
                "(gate_E.expression_log2_tpm1_min), before this stage existed",
            "conventional_essentiality_cut": ESSENTIAL_CUT,
            "post_hoc_cut": POST_HOC_CUT,
            "post_hoc_cut_label": "POST HOC. Reported for completeness only "
                                  "and load-bearing on nothing.",
            "bottom_decile_quantile": BOTTOM_DECILE_Q,
            "c1_rescue_r_squared": C1_RESCUE_R2,
            "c1_rescue_decile_factor": C1_RESCUE_DECILE_FACTOR,
            "admission_rule": {
                "panel_suffix": PANEL_SUFFIX, "min_panel_lines": MIN_PANEL_LINES,
                "min_negv1_per_stratum": MIN_NEG_PER_STRATUM, "z_cut": Z_CUT,
                "ci_z": CI_Z, "shrna_bins": [list(b) for b in SHRNA_BINS],
                "source": "results/39_admission/39_admission_instrument.py, "
                          "read and re-implemented, not reinvented",
            },
            "percentile_definition":
                "the percent of breast-panel values strictly below this "
                "line's value, the panel including this line - stage 03's "
                "definition, reused unchanged",
        },
        "admitted_set": {
            "n": len(admitted),
            "source": "results/39_admission/ADMISSION.json, state 'admitted'",
            "stage_39_counts_by_state": counts39,
        },
        "measurement_a_to_d": {
            "a_carry_an_hcc1937_expression_value": n_expr,
            "b_carry_an_hcc1937_chronos_gene_effect": n_crispr,
            "c_clear_the_prefixed_expression_floor": n_floor,
            "d_pass_the_conventional_essentiality_cut": n_ess,
            "carry_both_an_expression_value_and_a_gene_effect": n_both,
            "clear_the_floor_and_pass_the_conventional_cut": n_floor_and_ess,
            "POST_HOC_pass_the_looser_minus_0_5_cut": n_posthoc,
            "no_expression_column_in_this_matrix": len(not_expr),
            "no_crispr_column_in_this_matrix": len(not_crispr),
            "denominators":
                "every count is out of the 1,345 admitted genes. A missing "
                "value is a missing column in a protein-coding-only matrix "
                "under a DEMETER2-era symbol, not a measurement of zero.",
            "duplicate_symbols_in_the_expression_header": sorted(expr_dup)[:20],
            "n_duplicate_symbols_expression": len(expr_dup),
            "n_duplicate_symbols_crispr": len(cr_dup),
            "duplicate_symbol_handling":
                "the leftmost column wins and the duplicates are listed. "
                "Refusal 62: no binding constraint is inferred from a "
                "duplicate annotation.",
        },
        "control_1_cross_assay_percentile_reproducibility": {
            "what_it_tests":
                "whether the line's selectivity percentile within the breast "
                "panel reproduces between two screens of the same lineage - "
                "DepMap CRISPR (Chronos) against DEMETER2 RNAi",
            "this_falsifier_already_fired_in_review": True,
            "primary": c1_admitted,
            "secondary_all_genes": c1_all,
            "verdict": c1_verdict,
        },
        "control_2_leave_hcc1937_out_admission_z": c2,
        "fixtures": fixtures,
        "hard_scope": [
            "The admission instrument's inputs are four cell-line and "
            "reference-geneset files with ZERO rows from the 528-patient "
            "cohort, so this stage contains no patient-derived quantity.",
            "The arrow this stage closes runs from a cell-line panel to a "
            "member of that panel. It serves Objective 5 only; the Objective 6 "
            "traceability claim is STRUCK.",
            "Nothing here was assayed. No computation in this stage "
            "demonstrates cellular uptake, gene silencing or cell death, and "
            "no bench experiment was performed.",
            "This cohort's label is PAM50 basal-like. HCC1937 is recorded by "
            "DepMap as Breast Invasive Ductal Carcinoma; it is not called TNBC "
            "anywhere in this artifact.",
            "A CRISPR gene effect is near-complete knockout. It is not a "
            "suppression requirement and says nothing about how much "
            "knockdown would be needed.",
        ],
        "carried_from_the_admission_artifact": {
            "verbatim_lines_of_ADMISSION_json_what_this_is_not":
                adm["what_this_is_not"],
            "attribution_erratum":
                "the stage-67 assignment and pre-registration record 32 section 3.5 both "
                "attribute to ADMISSION.json the line that the instrument "
                "'ranks no therapeutic target'. That exact phrase is NOT in "
                "results/39_admission/ADMISSION.json or ADMISSION.md; the "
                "words 'rank' and 'therapeutic' do not occur in either file. "
                "The three lines above are what the artifact actually says, "
                "and they are carried verbatim in their place. The intent is "
                "unchanged and stronger: the instrument nominates nothing.",
            "consequence":
                "this table ranks nothing and may not be reformatted into a "
                "shortlist of targets. It is an availability lookup.",
            "the_third_line_cuts_against_this_stage_and_is_recorded_so":
                "ADMISSION.json says it is 'not a statement about any single "
                "cell line'. This stage looks a panel-level admitted set up "
                "in one line using two OTHER files (DepMap expression and "
                "CRISPR), and it makes no single-line claim from the "
                "admission z itself. Control 2 measures the single line's "
                "contribution to that panel-level quantity rather than "
                "re-reading the z as a line-level number.",
        },
        "absent_target_control": {
            "gene": ABSENT_TARGET_CONTROL,
            "stage_39_state": adm["genes"].get(ABSENT_TARGET_CONTROL, {})
                                 .get("state"),
            "asserted_in_code":
                "the run refuses with exit 6 if this symbol is in the "
                "admitted set or in any emitted gene list",
        },
        "what_this_stage_does_NOT_establish": [
            "that any admitted gene is a target, a candidate or a priority: "
            "nothing here ranks and nothing here nominates",
            "that HCC1937 is selectively dependent on anything: control 1 "
            "withdrew the percentile that would have said so",
            "that the admission instrument is independent of HCC1937: "
            "control 2 measures the dependence rather than removing it",
            "any patient-derived quantity whatsoever: no row of the "
            "528-patient cohort was read",
            "any suppression requirement, depth, dose or concentration",
            "cellular uptake, gene silencing, cell death or any phenotype",
            "that the vial of this line in any laboratory is this line: "
            "short-tandem-repeat authentication is a separate, unperformed step",
            "that a gene below the expression floor is absent from HCC1937: "
            "a missing column is missing data",
        ],
    }

    # forbidden-word and absent-target gate over the finished record
    body = json.dumps(out, indent=2)
    low = body.lower()
    hits = [w for w in FORBIDDEN
            if re.search(r"(?<![a-z])" + re.escape(w) + r"(?![a-z])", low)]
    if hits:
        die(7, f"forbidden wording reached the artifact: {hits}")
    lists_text = json.dumps([out["measurement_a_to_d"],
                             out["control_1_cross_assay_percentile_reproducibility"],
                             c2["genes_that_changed_state"]])
    if ABSENT_TARGET_CONTROL in lists_text:
        die(6, f"{ABSENT_TARGET_CONTROL} reached a candidate list")

    os.makedirs(outdir, exist_ok=True)
    shutil.copy2(me, os.path.join(outdir, os.path.basename(me)))
    with open(outjson, "w") as fh:
        fh.write(body + "\n")
    with open(os.path.join(outdir, "per_gene_hcc1937.tsv"), "w") as fh:
        fh.write("symbol\texpression_log2_tpm1\tclears_floor_1.0\t"
                 "crispr_gene_effect\tpasses_cut_-1.0\tPOST_HOC_cut_-0.5\t"
                 "stage39_admission_z\tleave_out_admission_z\t"
                 "leave_out_state\n")
        for g in admitted:
            r = per_gene[g]
            b = genes_lo.get(g, {})
            fh.write("\t".join(str(x) for x in [
                g,
                "" if r["expression_log2_tpm1"] is None
                else round(r["expression_log2_tpm1"], 6),
                "" if r["clears_expression_floor"] is None
                else r["clears_expression_floor"],
                "" if r["crispr_gene_effect"] is None
                else round(r["crispr_gene_effect"], 6),
                "" if r["passes_conventional_essentiality_cut"] is None
                else r["passes_conventional_essentiality_cut"],
                "" if r["passes_POST_HOC_minus_0_5_cut"] is None
                else r["passes_POST_HOC_minus_0_5_cut"],
                adm["genes"][g].get("admission_z", ""),
                b.get("admission_z", ""),
                b.get("state", ""),
            ]) + "\n")

    digest = hashlib.sha256(body.encode()).hexdigest()[:16]
    L = [f"# Stage 67 — model-side feasibility of the admitted set in "
         f"{TARGET_LINE_NAME}", "",
         f"Artifact digest `{digest}`, code `{code_digest}` (copy beside it).",
         "", f"Licensed by pre-registration record 32 §3.5 route B2 (amended and "
         f"renamed). **Objective 5 only** — the Objective 6 traceability claim "
         f"is struck.", "",
         f"{TARGET_LINE_NAME} = `{TARGET_MODEL_ID}`, verified against "
         f"`Model.csv`: {ident.get('OncotreeLineage')} / "
         f"{ident.get('OncotreeSubtype')}, RRID {ident.get('RRID')}.", "",
         "## The four pre-fixed counts, out of 1,345 admitted genes", "",
         "| what was counted | genes |", "|---|---:|",
         f"| (a) carry an {TARGET_LINE_NAME} expression value | {n_expr} |",
         f"| (b) carry an {TARGET_LINE_NAME} Chronos gene effect | {n_crispr} |",
         f"| (c) clear the pre-fixed floor log2(TPM+1) ≥ {EXPR_FLOOR_LOG2_TPM1} "
         f"| {n_floor} |",
         f"| (d) pass the conventional cut gene effect ≤ {ESSENTIAL_CUT} "
         f"| {n_ess} |",
         f"| both a value and a gene effect | {n_both} |",
         f"| clear the floor **and** pass the conventional cut | "
         f"{n_floor_and_ess} |",
         f"| pass the looser {POST_HOC_CUT} cut — **POST HOC** | {n_posthoc} |",
         "", "## Control 1 — the cross-assay percentile, the falsifier that "
         "already fired", "",
         "| set | paired genes | r² | Spearman ρ | bottom-decile concordance | "
         "chance |", "|---|---:|---:|---:|---:|---:|"]
    for c in (c1_admitted, c1_all):
        L.append(f"| {c['set']} | {c.get('n_paired_genes', c.get('n'))} | "
                 f"{c.get('r_squared')} | {c.get('spearman_rho')} | "
                 f"{c.get('bottom_decile_concordance')} | "
                 f"{c.get('chance_expectation')} |")
    L += ["", c1_verdict["consequence"] + ".", "",
          "The bar is recorded as **not blind**: " +
          c1_verdict["the_bar_is_not_blind"], "",
          "## Control 2 — leave-HCC1937-out admission z", "",
          f"- {len(admitted)} admitted genes tested; "
          f"{n_lost_a_line} lost a panel line when the column was dropped.",
          f"- **{len(changed)}** changed state "
          f"({c2['fraction_changed_state']} of the set) with the bands "
          f"recomputed over 81 lines.",
          f"- transitions: {transitions or 'none'}",
          f"- leave-out z minus stage-39 z: mean "
          f"{c2['delta_admission_z_leave_out_minus_full']['mean']}, max |Δ| "
          f"{c2['delta_admission_z_leave_out_minus_full']['max_abs']}.",
          f"- bands frozen at stage 39 instead (secondary): "
          f"{frozen_changed} of 1,345 no longer admitted.", "",
          "## Fixtures", "", "| fixture | held | detail |", "|---|---|---|"]
    for f in fixtures:
        L.append(f"| {f['fixture']} | {'yes' if f['held'] else 'NO'} | "
                 f"{f['detail'][:160]} |")
    L += ["", "## Hard scope"] + [f"- {x}" for x in out["hard_scope"]]
    L += ["", "## What this stage does NOT establish"] + \
         [f"- {x}" for x in out["what_this_stage_does_NOT_establish"]]
    L += ["", "## Carried from the admission artifact, verbatim"] + \
         [f"- {x}" for x in adm["what_this_is_not"]] + \
         ["", out["carried_from_the_admission_artifact"]
          ["attribution_erratum"], ""]
    with open(os.path.join(outdir, "HCC1937_FEASIBILITY.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")

    print(json.dumps({
        "artifact": outjson, "sha256_16": digest,
        "counts": out["measurement_a_to_d"],
        "control_1_admitted": c1_admitted,
        "control_1_rescued": c1_verdict["rescued_on_admitted_set"],
        "control_2_changed_state": len(changed),
        "control_2_transitions": transitions,
        "fixtures": [(f["fixture"], f["held"]) for f in fixtures],
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
