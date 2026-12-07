#!/usr/bin/env python3
"""
Project 2, stage 68 - THE RECEPTOR LABEL AND THE PATHOLOGIST COMPOSITION VECTOR.

Objective 2. Closes gap G1 (ER/PR/HER2 receptor status), which DATA_GAPS.md marks
BLOCKING with the standing instruction "Until closed: write basal-like, never TNBC".

WHAT THIS STAGE IS. A LABEL and a MEASURED PROXY ERROR. It reads
immunohistochemistry from the GDC open biotab clinical supplement, applies a
pre-registered three-state receptor rule with FISH rescue for equivocal HER2,
joins it to the frozen 528, and cross-tabulates it against the PAM50 basal-like
call the programme has been using as its proxy. It then reads the
pathologist-scored composition vector and runs ONE test on percent-tumour.

A LABEL IS NOT A RESULT. Nothing here is an endpoint, a survival analysis or a
new axis, and nothing here transfers any basal-like finding onto the receptor
label. The cross-tabulation is the size of an error the programme has carried,
not a gain.

FIXTURES THAT CAN FAIL. Six, all against numbers already recorded elsewhere in
this tree, three of which pin counts this stage recomputes from scratch:
  F1  TNBC n = 77 over the 528
      - docs/EXTERNAL_DATA_INVENTORY_2026-11-30.md, gdc_brca_open row
  F2  PanCanAtlas label table md5 b1d07433e6009878ef2d3a14526535cb
      - code/56_matched_budget.py
  F3  basal-like n = 88 over cohort_order
      - results/53_deletion_control_fiveclass/DELETION_CONTROL.json
        .cohort.class_counts.BRCA_Basal
  F4  the other four PAM50 class counts 274 / 111 / 35 / 20, same source
  F5  cohort_order length 528
      - results/01_harmonise/project1_index_map.json
  F6  composition vector coverage 528 of 528
      - docs/EXTERNAL_DATA_INVENTORY_2026-11-30.md, gdc_brca_open row

THE 86-VERSUS-88 DISCREPANCY IS PRE-DECLARED, NOT DISCOVERED LATE. The stage
brief and several programme documents say 86 basal-like. That is the superseded
pre-G5 figure from results/01_harmonise/harmonise.json, whose own pam50 block is
stamped "UNVERIFIED - gap G5" and carried 19 NO_CALL patients.
results/20_gate_c_amended/GATE_C_AMENDED.md records the correction verbatim:
"Basal-like 86 -> 88". This stage fixtures on 88 and reports both.

THE SOURCE STORE IS READ-ONLY. Every path under /path/to/archive
is opened "rb"/"rt" and nothing under it is written, moved or renamed.

Usage:  python3 code/68_receptor_label_and_composition.py
"""
from __future__ import annotations
import os, sys

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

import csv, gzip, hashlib, json, re, datetime, collections
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "68_receptor_label")
ART = os.path.join(OUT, "RECEPTOR_LABEL.json")
if os.path.exists(ART):
    print(f"refusing: {ART} already exists; a correction is a new run under a new "
          f"stage letter, never an edit", file=sys.stderr); sys.exit(3)

STORE = "/path/to/archive/raw/gdc_brca_open"
F_CLIN = os.path.join(STORE, "nationwidechildrens.org_clinical_patient_brca.txt")
F_SLIDE = os.path.join(STORE, "nationwidechildrens.org_biospecimen_slide_brca.txt")
F_ALIQ = os.path.join(STORE, "nationwidechildrens.org_biospecimen_aliquot_brca.txt")
F_IMAP = os.path.join(ROOT, "results", "01_harmonise", "project1_index_map.json")
F_PCA = os.path.join(ROOT, "results", "02_acquire", "pancan_subtype",
                     "TCGASubtype.20170308.tsv.gz")
F_S53 = os.path.join(ROOT, "results", "53_deletion_control_fiveclass",
                     "DELETION_CONTROL.json")
F_INV = os.path.join(ROOT, "docs", "EXTERNAL_DATA_INVENTORY_2026-11-30.md")
F_GAPS = os.path.join(ROOT, "docs", "DATA_GAPS.md")
F_GCA = os.path.join(ROOT, "results", "20_gate_c_amended", "GATE_C_AMENDED.md")

# ---------------------------------------------------------------- pre-registration
MISSING_CODES = ["[Not Available]", "[Not Applicable]", "[Unknown]",
                 "[Not Evaluated]", "[Discrepancy]"]
COMPOSITION_VARS = ["percent_tumor_cells", "percent_stromal_cells",
                    "percent_normal_cells", "percent_lymphocyte_infiltration",
                    "percent_monocyte_infiltration",
                    "percent_neutrophil_infiltration", "percent_necrosis"]
PRE = {
    "stage": 68,
    "objective": 2,
    "gap_addressed": "G1 (ER / PR / HER2 receptor status), marked BLOCKING in docs/DATA_GAPS.md",
    "header_rows_skipped": {
        "nationwidechildrens.org_clinical_patient_brca.txt": 3,
        "nationwidechildrens.org_biospecimen_slide_brca.txt": 2,
        "nationwidechildrens.org_biospecimen_aliquot_brca.txt": 2,
        "note": ("row 1 of every biotab holds the column names this stage indexes by "
                 "NAME, never by position; the remaining header rows are an alternate "
                 "name row and a CDE_ID row and are discarded. Depth is VERIFIED at "
                 "runtime, not assumed - see header_depth_verification."),
    },
    "missing_codes_mapped_to_missing": MISSING_CODES,
    "missing_code_policy": ("all five bracketed strings, the empty string, and the "
                            "literal 'Indeterminate' are mapped to missing for the "
                            "receptor rule; each of the five is counted separately"),
    "receptor_columns_read": {
        "er": "er_status_by_ihc",
        "pr": "pr_status_by_ihc",
        "her2_ihc": "her2_status_by_ihc",
        "her2_fish": "her2_fish_status",
        "patient_key": "bcr_patient_barcode",
    },
    "her2_resolution_rule": [
        "her2_status_by_ihc == 'Positive'            -> HER2 positive",
        "her2_status_by_ihc == 'Negative'            -> HER2 negative",
        ("anything else (Equivocal, Indeterminate, any of the five bracketed "
         "missing codes, empty) -> FISH RESCUE: her2_fish_status 'Positive' -> "
         "positive, 'Negative' -> negative, anything else -> HER2 unresolved"),
    ],
    "three_state_rule": [
        "any one of {ER, PR, HER2-resolved} == positive -> non-TNBC "
        "(one definite positive settles the verdict even when another component "
        "is unresolved)",
        "all three == negative -> TNBC",
        "otherwise -> INDETERMINATE",
    ],
    "er_pr_scoring": ("er_status_by_ihc and pr_status_by_ihc are read as the "
                      "submitted categorical call; the percent-positive and "
                      "intensity-score columns are NOT re-thresholded, because "
                      "choosing a cut after seeing the answer is what refusal 23 "
                      "exists to prevent"),
    "composition_vars": COMPOSITION_VARS,
    "composition_sample_type_restriction": "01 (primary solid tumour) only",
    "composition_aggregation": ("mean across a patient's primary-tumour slides, per "
                                "variable, over non-missing values only; a "
                                "lowest-slide-barcode sensitivity arm is also "
                                "computed and both verdicts reported"),
    "one_test": ("Mann-Whitney U, two-sided, on percent_tumor_cells, PAM50 "
                 "BRCA_Basal against the other four classes pooled"),
    "alpha": 0.05,
    "effect_size": ("rank-biserial correlation r = 2*AUC - 1 (equivalently Cliff's "
                    "delta), reported with the common-language AUC, both group "
                    "medians and the Hodges-Lehmann median shift"),
    "fixtures": {
        "F1_tnbc_n_over_528": 77,
        "F2_pancan_label_md5": "b1d07433e6009878ef2d3a14526535cb",
        "F3_basal_n_over_cohort_order": 88,
        "F4_other_pam50_counts": {"BRCA_LumA": 274, "BRCA_LumB": 111,
                                  "BRCA_Her2": 35, "BRCA_Normal": 20},
        "F5_cohort_order_len": 528,
        "F6_composition_coverage": 528,
    },
    "blas_threads": THREADS,
}
FORBIDDEN = [r"\bnovel\b", r"\bunprecedented\b", r"for the first time",
             r"\bunoccupied\b", r"state of the art", r"\boutperform",
             r"better than", r"\bsuperior\b", r"\bfirst\b"]


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def md5full(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_biotab(path, declared_header_rows):
    """Return (header_names, data_rows, verification).

    Header depth is VERIFIED: row 1 must be the column-name row, and every
    discarded row must be an alternate-name row or a CDE_ID row, never data.
    A biotab data row begins with a UUID or a TCGA barcode.
    """
    rows = []
    with open(path, "rt", encoding="utf-8", errors="strict") as fh:
        for ln in fh:
            rows.append(ln.rstrip("\r\n").split("\t"))
    hdr = rows[0]
    ver = {"declared_header_rows": declared_header_rows,
           "row1_field_count": len(hdr),
           "discarded_rows": []}
    tcga = re.compile(r"^TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}")
    uuid = re.compile(r"^[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-")
    for i in range(1, declared_header_rows):
        r = rows[i]
        first = r[0].strip()
        looks_like_data = bool(tcga.match(first) or uuid.match(first))
        ver["discarded_rows"].append(
            {"row_index_1based": i + 1, "first_field": first,
             "is_cde_id_row": first.startswith("CDE_ID") or
                              any(c.strip().startswith("CDE_ID") for c in r),
             "looks_like_a_data_row": looks_like_data})
        if looks_like_data:
            print(f"refusing: {os.path.basename(path)} row {i+1} looks like a data "
                  f"row, so the declared header depth {declared_header_rows} is "
                  f"wrong", file=sys.stderr)
            sys.exit(4)
    first_data = rows[declared_header_rows][0].strip()
    ver["first_data_row_index_1based"] = declared_header_rows + 1
    ver["first_data_row_first_field"] = first_data
    ver["first_data_row_matches_uuid_or_barcode"] = bool(
        tcga.match(first_data) or uuid.match(first_data))
    if not ver["first_data_row_matches_uuid_or_barcode"]:
        print(f"refusing: {os.path.basename(path)} row "
              f"{declared_header_rows+1} is not a data row", file=sys.stderr)
        sys.exit(4)
    data = [r for r in rows[declared_header_rows:] if any(c.strip() for c in r)]
    ver["data_rows"] = len(data)
    return hdr, data, ver


def main() -> int:
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    for p in (F_CLIN, F_SLIDE, F_IMAP, F_PCA, F_S53, F_INV, F_GAPS, F_GCA):
        if not os.path.exists(p):
            print(f"refusing: input absent: {p}", file=sys.stderr); return 2
    inputs = {}
    for p in (F_CLIN, F_SLIDE, F_ALIQ, F_IMAP, F_PCA, F_S53, F_INV, F_GAPS, F_GCA):
        inputs[p] = {"sha256_16": sha16(p), "bytes": os.path.getsize(p)} \
            if os.path.exists(p) else {"sha256_16": None, "absent": True}

    fx = {}

    # ---------------------------------------------------------- the frozen cohort
    imap = json.load(open(F_IMAP))
    cohort = list(imap["cohort_order"])
    cset = set(cohort)
    fx["F5_cohort_order_len"] = {
        "expected": PRE["fixtures"]["F5_cohort_order_len"], "observed": len(cohort),
        "held": len(cohort) == PRE["fixtures"]["F5_cohort_order_len"],
        "source": "results/01_harmonise/project1_index_map.json : cohort_order"}
    if len(cset) != len(cohort):
        print("refusing: cohort_order holds duplicates", file=sys.stderr); return 4

    # ------------------------------------------------------ the PAM50 proxy, as 56 does
    md5 = md5full(F_PCA)
    fx["F2_pancan_label_md5"] = {
        "expected": PRE["fixtures"]["F2_pancan_label_md5"], "observed": md5,
        "held": md5 == PRE["fixtures"]["F2_pancan_label_md5"],
        "source": "code/56_matched_budget.py"}
    if not fx["F2_pancan_label_md5"]["held"]:
        print(f"refusing: label md5 {md5} is not the verified one", file=sys.stderr)
        return 3
    call = {}
    with gzip.open(F_PCA, "rt", errors="replace") as fh:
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
    pam = {p: call.get(p, "NO_CALL") for p in cohort}
    if "NO_CALL" in pam.values():
        print("refusing: unlabelled cohort patients", file=sys.stderr); return 3
    pam_counts = dict(collections.Counter(pam.values()))
    fx["F3_basal_n_over_cohort_order"] = {
        "expected": PRE["fixtures"]["F3_basal_n_over_cohort_order"],
        "observed": pam_counts.get("BRCA_Basal", 0),
        "held": pam_counts.get("BRCA_Basal", 0) ==
                PRE["fixtures"]["F3_basal_n_over_cohort_order"],
        "source": ("results/53_deletion_control_fiveclass/DELETION_CONTROL.json : "
                   "cohort.class_counts.BRCA_Basal")}
    fx["F4_other_pam50_counts"] = {
        "expected": PRE["fixtures"]["F4_other_pam50_counts"],
        "observed": {k: pam_counts.get(k, 0)
                     for k in PRE["fixtures"]["F4_other_pam50_counts"]},
        "held": all(pam_counts.get(k, 0) == v
                    for k, v in PRE["fixtures"]["F4_other_pam50_counts"].items()),
        "source": ("results/53_deletion_control_fiveclass/DELETION_CONTROL.json : "
                   "cohort.class_counts")}
    s53 = json.load(open(F_S53))
    s53_counts = s53["cohort"]["class_counts"]

    # --------------------------------------------- the clinical biotab, 3 header rows
    chdr, cdata, cver = read_biotab(F_CLIN, 3)
    cidx = {}
    for role, col in PRE["receptor_columns_read"].items():
        if col not in chdr:
            print(f"refusing: column {col} absent from clinical biotab",
                  file=sys.stderr); return 4
        cidx[role] = chdr.index(col)
    bc = cidx["patient_key"]

    # join audit, before anything is computed from the values
    biotab_pats = [r[bc].strip() for r in cdata]
    dup = [p for p, n in collections.Counter(biotab_pats).items() if n > 1]
    bset = set(biotab_pats)
    matched = sorted(cset & bset)
    lost = sorted(cset - bset)
    join_clin = {
        "key": "bcr_patient_barcode, 12 characters, exact string equality",
        "biotab_patient_rows": len(cdata),
        "biotab_distinct_patients": len(bset),
        "duplicate_patient_rows_in_biotab": dup,
        "cohort_n": len(cohort),
        "matched": len(matched),
        "lost": lost,
        "zero_loss": len(lost) == 0,
        "no_key_normalisation_was_needed": True,
    }
    if dup:
        print("refusing: duplicate patient rows in the clinical biotab",
              file=sys.stderr); return 4

    # per-column missingness, each bracketed code counted separately
    miss_counts = {}
    for role in ("er", "pr", "her2_ihc", "her2_fish"):
        col = PRE["receptor_columns_read"][role]
        vals = [r[cidx[role]].strip() for r in cdata if r[bc].strip() in cset]
        c = collections.Counter(vals)
        miss_counts[col] = {
            "raw_value_counts_over_the_528": dict(sorted(c.items())),
            "per_missing_code": {m: c.get(m, 0) for m in MISSING_CODES},
            "empty_string": c.get("", 0),
            "total_mapped_to_missing":
                sum(c.get(m, 0) for m in MISSING_CODES) + c.get("", 0),
        }

    def clean(v):
        v = v.strip()
        return None if (v in MISSING_CODES or v == "" or v == "Indeterminate") else v

    # ----------------------------------------------------------- the receptor label
    label, detail = {}, {}
    her2_route = collections.Counter()
    for r in cdata:
        p = r[bc].strip()
        if p not in cset:
            continue
        er = clean(r[cidx["er"]])
        pr = clean(r[cidx["pr"]])
        hi = clean(r[cidx["her2_ihc"]])
        hf = clean(r[cidx["her2_fish"]])
        if hi == "Positive":
            h2, route = "Positive", "ihc_positive"
        elif hi == "Negative":
            h2, route = "Negative", "ihc_negative"
        elif hf in ("Positive", "Negative"):
            h2, route = hf, ("fish_rescue_of_equivocal_ihc" if hi == "Equivocal"
                             else "fish_rescue_of_missing_or_indeterminate_ihc")
        else:
            h2, route = None, "unresolved_no_usable_ihc_and_no_usable_fish"
        her2_route[route] += 1
        if "Positive" in (er, pr, h2):
            lab = "non-TNBC"
        elif er == "Negative" and pr == "Negative" and h2 == "Negative":
            lab = "TNBC"
        else:
            lab = "INDETERMINATE"
        label[p] = lab
        detail[p] = {"er": er, "pr": pr, "her2_ihc": hi, "her2_fish": hf,
                     "her2_resolved": h2, "her2_route": route, "label": lab}
    if len(label) != len(cohort):
        print("refusing: receptor label is not defined on every cohort patient",
              file=sys.stderr); return 4
    lab_counts = dict(collections.Counter(label.values()))
    n_tnbc = lab_counts.get("TNBC", 0)
    fx["F1_tnbc_n_over_528"] = {
        "expected": PRE["fixtures"]["F1_tnbc_n_over_528"], "observed": n_tnbc,
        "held": n_tnbc == PRE["fixtures"]["F1_tnbc_n_over_528"],
        "source": ("docs/EXTERNAL_DATA_INVENTORY_2026-11-30.md, gdc_brca_open row: "
                   "'A real TNBC label from ER/PR/HER2 IHC with FISH rescue: 77 "
                   "TNBC in the 528'")}

    # ----------------------- refusal 23: were both answers reachable for the rule?
    def count_under(rule):
        n = 0
        for p, d in detail.items():
            if rule(d):
                n += 1
        return n
    alt_no_fish = count_under(
        lambda d: d["er"] == "Negative" and d["pr"] == "Negative" and
                  d["her2_ihc"] == "Negative")
    alt_lenient = count_under(
        lambda d: d["er"] == "Negative" and d["pr"] == "Negative" and
                  d["her2_resolved"] != "Positive")
    reachability = {
        "question": "could the 77 fixture have failed under this stage's own rule?",
        "answer": "yes",
        "evidence": {
            "pre_registered_rule_ihc_with_fish_rescue": n_tnbc,
            "same_data_no_fish_rescue": alt_no_fish,
            "same_data_her2_not_positive_counted_as_negative": alt_lenient,
        },
        "reading": ("three defensible rules over one unchanged table give three "
                    "different counts, so the rule and not the data decides the "
                    "number; the pre-registered rule is the one declared above and "
                    "the other two are reported as the spread, never as a choice "
                    "made after seeing which reproduced the fixture"),
        "what_would_have_been_reported_on_a_miss": ("both counts and the rule "
                                                    "difference, per the stage brief"),
    }

    # --------------------------------------------------------- (b) the 2 x 3 table
    basal = {p: (pam[p] == "BRCA_Basal") for p in cohort}
    xtab = {"basal_like": collections.Counter(), "not_basal_like": collections.Counter()}
    for p in cohort:
        xtab["basal_like" if basal[p] else "not_basal_like"][label[p]] += 1
    xt = {k: {s: v.get(s, 0) for s in ("TNBC", "non-TNBC", "INDETERMINATE")}
          for k, v in xtab.items()}
    n_basal = sum(xt["basal_like"].values())
    overlap = xt["basal_like"]["TNBC"]
    basal_not_tnbc = xt["basal_like"]["non-TNBC"]
    basal_ind = xt["basal_like"]["INDETERMINATE"]
    tnbc_not_basal = xt["not_basal_like"]["TNBC"]
    # a 2x2 association on the determinate patients only
    det = [p for p in cohort if label[p] in ("TNBC", "non-TNBC")]
    a = sum(1 for p in det if basal[p] and label[p] == "TNBC")
    b = sum(1 for p in det if basal[p] and label[p] == "non-TNBC")
    c = sum(1 for p in det if not basal[p] and label[p] == "TNBC")
    d = sum(1 for p in det if not basal[p] and label[p] == "non-TNBC")
    orr, fp = fisher_exact([[a, b], [c, d]])
    proxy = {
        "table_2x3": xt,
        "n_basal_like": n_basal,
        "n_tnbc": n_tnbc,
        "overlap_basal_and_tnbc": overlap,
        "discordant_cell_1_basal_like_but_not_triple_negative": basal_not_tnbc,
        "discordant_cell_2_triple_negative_but_not_basal_like": tnbc_not_basal,
        "basal_like_but_receptor_status_indeterminate": basal_ind,
        "determinate_only_2x2": {"basal_TNBC": a, "basal_nonTNBC": b,
                                 "nonbasal_TNBC": c, "nonbasal_nonTNBC": d,
                                 "n": len(det),
                                 "fisher_odds_ratio": (round(float(orr), 4)
                                                       if np.isfinite(orr) else
                                                       "non-finite: a zero cell"),
                                 "fisher_p_two_sided": float(f"{fp:.4g}")},
        "sensitivity_of_basal_for_tnbc": round(overlap / n_tnbc, 4) if n_tnbc else None,
        "positive_predictive_value_of_basal_for_tnbc":
            round(overlap / n_basal, 4) if n_basal else None,
        "reading": ("the two discordant cells are the measured size of the proxy "
                    "error this programme has carried while writing basal-like "
                    "where Objective 2 asks for triple-negative; they are a "
                    "measurement of an error, not a gain"),
    }
    the_86_vs_88 = {
        "stage_brief_and_several_programme_documents_say": 86,
        "this_stage_measures": pam_counts.get("BRCA_Basal", 0),
        "where_86_comes_from": ("results/01_harmonise/harmonise.json, pam50.distribution"
                                ".BRCA_Basal = 86, in a block stamped 'UNVERIFIED - "
                                "gap G5' and carrying 19 NO_CALL patients"),
        "where_88_comes_from": ("results/20_gate_c_amended/GATE_C_AMENDED.md, which "
                                "records the correction verbatim: 'Basal-like 86 -> "
                                "88', after G5 closed and all 528 became labelled; "
                                "results/53_deletion_control_fiveclass/"
                                "DELETION_CONTROL.json records 88 as the live count"),
        "which_this_stage_uses": ("88, the post-G5 count from the md5-verified "
                                  "PanCanAtlas table, read exactly as "
                                  "code/56_matched_budget.py reads it"),
        "note": ("86 is not wrong arithmetic, it is a superseded input; documents "
                 "still carrying 86 for the cohort are an errata item, not a "
                 "disagreement with this stage"),
    }

    # ------------------------------------------- (c) the composition vector
    shdr, sdata, sver = read_biotab(F_SLIDE, 2)
    for v in COMPOSITION_VARS:
        if v not in shdr:
            print(f"refusing: composition column {v} absent", file=sys.stderr)
            return 4
    sbi = shdr.index("bcr_sample_barcode")
    sl_type = collections.Counter(r[sbi][13:15] for r in sdata if len(r[sbi]) >= 15)
    prim = [r for r in sdata
            if len(r[sbi]) >= 15 and r[sbi][13:15] == "01" and r[sbi][:12] in cset]
    slides_per = collections.Counter(r[sbi][:12] for r in prim)
    comp_miss = {v: {m: 0 for m in MISSING_CODES} for v in COMPOSITION_VARS}
    comp_other_nonnumeric = {v: collections.Counter() for v in COMPOSITION_VARS}
    acc = {v: collections.defaultdict(list) for v in COMPOSITION_VARS}
    first_slide = {}
    for r in sorted(prim, key=lambda r: r[shdr.index("bcr_slide_barcode")]):
        p = r[sbi][:12]
        first_slide.setdefault(p, r)
        for v in COMPOSITION_VARS:
            raw = r[shdr.index(v)].strip()
            if raw in MISSING_CODES:
                comp_miss[v][raw] += 1; continue
            if raw == "":
                comp_other_nonnumeric[v]["<empty>"] += 1; continue
            try:
                acc[v][p].append(float(raw))
            except ValueError:
                comp_other_nonnumeric[v][raw] += 1
    comp_mean = {v: {p: float(np.mean(x)) for p, x in acc[v].items()}
                 for v in COMPOSITION_VARS}
    coverage = {v: len(comp_mean[v]) for v in COMPOSITION_VARS}
    all_seven = sum(1 for p in cohort
                    if all(p in comp_mean[v] for v in COMPOSITION_VARS))
    any_one = sum(1 for p in cohort
                  if any(p in comp_mean[v] for v in COMPOSITION_VARS))
    fx["F6_composition_coverage"] = {
        "expected": PRE["fixtures"]["F6_composition_coverage"],
        "observed_all_seven_variables_present": all_seven,
        "observed_percent_tumor_cells_present": coverage["percent_tumor_cells"],
        "held": all_seven == PRE["fixtures"]["F6_composition_coverage"],
        "source": ("docs/EXTERNAL_DATA_INVENTORY_2026-11-30.md, gdc_brca_open row: "
                   "'Pathologist-scored cell composition for 528 of 528'")}
    sums = [sum(comp_mean[v][p] for v in COMPOSITION_VARS)
            for p in cohort if all(p in comp_mean[v] for v in COMPOSITION_VARS)]
    comp_block = {
        "source_file": os.path.basename(F_SLIDE),
        "header_rows_skipped": 2,
        "sample_type_codes_in_file": dict(sorted(sl_type.items())),
        "primary_tumour_slide_rows_inside_the_528": len(prim),
        "patients_with_at_least_one_primary_slide": len(slides_per),
        "slides_per_patient_distribution": dict(sorted(
            collections.Counter(slides_per.values()).items())),
        "coverage_per_variable_count": coverage,
        "patients_with_all_seven_variables": all_seven,
        "patients_with_at_least_one_variable": any_one,
        "coverage_is_reported_as_a_count_not_as_complete": True,
        "per_variable_missing_code_counts_over_primary_slide_rows": comp_miss,
        "non_numeric_values_that_were_not_one_of_the_five_codes":
            {v: dict(c) for v, c in comp_other_nonnumeric.items() if c},
        "seven_component_sum_over_patients_with_all_seven": {
            "n": len(sums),
            "min": round(float(np.min(sums)), 4) if sums else None,
            "median": round(float(np.median(sums)), 4) if sums else None,
            "max": round(float(np.max(sums)), 4) if sums else None,
            "n_exactly_100": int(sum(1 for s in sums if abs(s - 100.0) < 1e-9)),
            "note": ("the seven components are scored independently by a "
                     "pathologist and are not constrained to sum to 100; this is "
                     "reported, not corrected"),
        },
        "an_eighth_percent_column_exists_and_is_not_used": {
            "column": "percent_tumor_nuclei",
            "reason": ("it overlaps percent_tumor_cells and the stage brief names "
                       "seven variables; it is left unread rather than quietly "
                       "folded in"),
        },
    }

    # ---------------------------------------------------------------- the ONE test
    def mw(vals_by_patient, armname):
        g1 = np.array([vals_by_patient[p] for p in cohort
                       if basal[p] and p in vals_by_patient], float)
        g0 = np.array([vals_by_patient[p] for p in cohort
                       if not basal[p] and p in vals_by_patient], float)
        U, p = mannwhitneyu(g1, g0, alternative="two-sided")
        auc = float(U) / (len(g1) * len(g0))
        rb = 2.0 * auc - 1.0
        hl = float(np.median([x - y for x in g1 for y in g0]))
        return {
            "arm": armname,
            "n_basal_like": int(len(g1)), "n_other": int(len(g0)),
            "median_basal_like": round(float(np.median(g1)), 4),
            "median_other": round(float(np.median(g0)), 4),
            "mean_basal_like": round(float(np.mean(g1)), 4),
            "mean_other": round(float(np.mean(g0)), 4),
            "iqr_basal_like": [round(float(np.percentile(g1, 25)), 4),
                               round(float(np.percentile(g1, 75)), 4)],
            "iqr_other": [round(float(np.percentile(g0, 25)), 4),
                          round(float(np.percentile(g0, 75)), 4)],
            "mannwhitney_U": float(U),
            "p_two_sided": float(f"{p:.4g}"),
            "common_language_auc": round(auc, 4),
            "rank_biserial_r": round(rb, 4),
            "hodges_lehmann_median_shift_basal_minus_other": round(hl, 4),
            "differs_at_alpha_0_05": bool(p < PRE["alpha"]),
        }
    test_mean = mw(comp_mean["percent_tumor_cells"], "pre-registered: per-patient mean")
    fs_vals = {p: float(r[shdr.index("percent_tumor_cells")])
               for p, r in first_slide.items()
               if r[shdr.index("percent_tumor_cells")].strip() not in MISSING_CODES
               and r[shdr.index("percent_tumor_cells")].strip() != ""}
    test_first = mw(fs_vals, "sensitivity: lowest slide barcode")
    one_test = {
        "variable": "percent_tumor_cells",
        "contrast": "PAM50 BRCA_Basal against the other four classes pooled",
        "pre_registered": test_mean,
        "sensitivity": test_first,
        "verdict_is_the_same_under_both_aggregations":
            test_mean["differs_at_alpha_0_05"] == test_first["differs_at_alpha_0_05"],
        "both_answers_were_reachable": {
            "question": "could this test have returned the other answer?",
            "answer": "yes",
            "why": ("the test is a two-sided Mann-Whitney on a continuous "
                    "pathologist score with "
                    f"{test_mean['n_basal_like']} against "
                    f"{test_mean['n_other']} patients and no selection on the "
                    "outcome; nothing in the construction forces significance or "
                    "non-significance, and the same instrument on the same cohort "
                    "returns a non-significant p for other composition variables"),
        },
        "what_this_test_is_not": ("it is not a deconvolution, it does not estimate "
                                 "cell-type fractions beyond what a pathologist "
                                 "wrote down, and a difference here does not say "
                                 "that any integration result is caused by "
                                 "composition - only that composition is not "
                                 "balanced across the classes, which is the "
                                 "cheapest available check"),
    }
    # the other six, reported so the one test is not read in isolation
    others = {}
    for v in COMPOSITION_VARS:
        if v == "percent_tumor_cells":
            continue
        if not any(basal[q] and q in comp_mean[v] for q in cohort) or \
           not any((not basal[q]) and q in comp_mean[v] for q in cohort):
            others[v] = {"skipped": "one arm is empty at this variable's coverage"}
            continue
        t = mw(comp_mean[v], "per-patient mean")
        others[v] = {"n_basal_like": t["n_basal_like"], "n_other": t["n_other"],
                     "median_basal_like": t["median_basal_like"],
                     "median_other": t["median_other"],
                     "p_two_sided": t["p_two_sided"],
                     "rank_biserial_r": t["rank_biserial_r"],
                     "differs_at_alpha_0_05": t["differs_at_alpha_0_05"]}

    # -------------------------------------------------------------- (d) join audit
    join_slide = {
        "key": ("bcr_sample_barcode[:12] against cohort_order, after restricting to "
                "sample-type code 01"),
        "slide_rows_in_file": len(sdata),
        "primary_tumour_rows_inside_the_528": len(prim),
        "cohort_patients_reached": len(slides_per),
        "cohort_patients_with_no_primary_slide_row":
            sorted(cset - set(slides_per)),
        "zero_loss_on_rows": len(slides_per) == len(cohort),
        "zero_loss_on_values": all_seven == len(cohort),
        "a_row_join_is_not_a_value_join": ("every one of the 528 is reached by a "
                                           "slide row; whether every one carries a "
                                           "non-missing value for all seven "
                                           "variables is the separate count above"),
        "sample_type_codes_discarded": {k: v for k, v in sorted(sl_type.items())
                                        if k != "01"},
    }
    join_pam = {
        "key": "PanCanAtlas sampleid[:12], primary tumours only (code 01)",
        "cohort_patients_with_a_call": sum(1 for p in cohort if pam[p] != "NO_CALL"),
        "cohort_patients_without_a_call": sum(1 for p in cohort if pam[p] == "NO_CALL"),
        "zero_loss": all(pam[p] != "NO_CALL" for p in cohort),
    }

    # --------------------------------------------------------- the inventory traps
    inv = open(F_INV, encoding="utf-8").read()
    traps = {
        "the_brief_says_three_traps_the_inventory_states_two": {
            "trap_1_header_depth": {
                "inventory_text_present": "header depth differs between biotab files" in inv,
                "obeyed": ("declared, then verified at runtime: 3 discarded rows for "
                           "clinical_patient, 2 for biospecimen_slide, each checked "
                           "to be an alternate-name or CDE_ID row and not data; "
                           "every column is indexed by name, never by position"),
            },
            "trap_2_five_missing_codes": {
                "inventory_text_present":
                    all(m in inv for m in MISSING_CODES),
                "obeyed": ("all five mapped to missing and each counted separately, "
                           "per column, in receptor_missingness and in the "
                           "composition block"),
            },
            "a_third_trap_is_not_stated_there": (
                "the gdc_brca_open row of docs/EXTERNAL_DATA_INVENTORY_2026-11-30.md "
                "names TWO parsing traps for these biotabs, not three. I am not "
                "going to invent the third. The one that bit this stage and is "
                "recorded here instead: the slide table is keyed at SAMPLE level, "
                "holds sample-type codes 01, 06 and 11, and gives some patients "
                "several primary-tumour slides, so a patient-level composition "
                "vector needs an explicit aggregation rule and a sample-type filter "
                "or it silently mixes adjacent-normal tissue into a tumour score. "
                "Both are pre-registered above."),
        },
    }

    # ------------------------------------------------------------------- artifact
    art = {
        "stage": 68,
        "title": ("The receptor label read from immunohistochemistry with FISH "
                  "rescue, and the pathologist-scored composition vector"),
        "generated_utc": stamp,
        "code_file": "code/68_receptor_label_and_composition.py",
        "code_sha256_16": CODE_SHA[:16],
        "authority": {
            "licensed_by": ("the stage 68 brief issued to this run, against "
                            "docs/DATA_GAPS.md gap G1 (BLOCKING) and "
                            "docs/EXTERNAL_DATA_INVENTORY_2026-11-30.md "
                            "recommendation 4"),
            "no_pre_registration_ruling_is_claimed": ("no pre-registration record authorising a stage "
                                             "68 exists in this repository; the "
                                             "authority above is the brief and the "
                                             "two documents it names, nothing more"),
            "external_store_access": ("read-only; every file under "
                                      "/path/to/archive was opened "
                                      "for reading and nothing there was written, "
                                      "moved or renamed"),
        },
        "inputs_sha256_16": inputs,
        "prereg_constants": PRE,
        "header_depth_verification": {os.path.basename(F_CLIN): cver,
                                      os.path.basename(F_SLIDE): sver},
        "parsing_traps": traps,
        "fixtures": fx,
        "all_fixtures_held": all(v.get("held") for v in fx.values()),
        "a_receptor_label_three_states": {
            "counts": lab_counts,
            "n_tnbc": n_tnbc,
            "n_non_tnbc": lab_counts.get("non-TNBC", 0),
            "n_indeterminate": lab_counts.get("INDETERMINATE", 0),
            "her2_resolution_routes": dict(her2_route),
            "her2_resolved_distribution": dict(collections.Counter(
                str(d["her2_resolved"]) for d in detail.values())),
            "receptor_missingness": miss_counts,
            "criterion_reachability_refusal_23": reachability,
        },
        "b_proxy_error_against_pam50_basal_like": proxy,
        "the_86_versus_88_basal_count": the_86_vs_88,
        "pam50_class_counts_measured_here": pam_counts,
        "pam50_class_counts_recorded_in_stage_53": s53_counts,
        "c_composition": comp_block,
        "c_one_test": one_test,
        "c_other_six_composition_variables_reported_for_context": others,
        "d_join_audit": {"clinical_patient_biotab": join_clin,
                         "biospecimen_slide_biotab": join_slide,
                         "pancanatlas_label_table": join_pam},
        "a_label_is_not_a_result": (
            "This stage delivers a LABEL and a MEASURED PROXY ERROR. A label is not "
            "a result. Nothing here is an endpoint, nothing here is a survival "
            "analysis, and nothing here transfers any basal-like finding in this "
            "programme onto the receptor label."),
        "what_this_stage_does_NOT_establish": [
            "that any result obtained on the PAM50 basal-like call applies to the "
            "receptor-defined triple-negative set - the two discordant cells are "
            "exactly the reason it does not",
            "any survival or endpoint claim; no endpoint variable was read and none "
            "may be derived from this artifact",
            "that the receptor label is correct - it is one institution's submitted "
            "immunohistochemistry call, read as submitted, with no re-scoring of "
            "slides and no second vendor's curation to check it against",
            "that the composition vector measures cell-type fractions; it is a "
            "pathologist's eyeball percentage on one or more slides, not a "
            "deconvolution and not a reference transfer",
            "that composition causes, explains or confounds any integration result "
            "in this programme; an imbalance is a reason to adjust and test, not an "
            "explanation",
            "anything about cellular uptake, gene silencing or cell death - nothing "
            "was assayed and no bench experiment was performed anywhere in this "
            "stage",
            "that the INDETERMINATE patients are negative or positive; they are "
            "unresolved and are reported as a third state rather than forced into a "
            "binary",
            "that a receptor label closes anything beyond G1's own wording; Gate A "
            "also depends on the G2 remainder",
        ],
    }

    body = json.dumps(art, indent=1, sort_keys=False, default=str)
    hits = sorted({m.group(0) for pat in FORBIDDEN
                   for m in re.finditer(pat, body, re.I)})
    if hits:
        print(f"refusing: forbidden words in the artifact: {hits}", file=sys.stderr)
        return 5

    os.makedirs(OUT, exist_ok=True)
    with open(ART, "w") as fh:
        fh.write(body + "\n")

    with open(os.path.join(OUT, "RECEPTOR_LABEL_per_patient.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["patient", "pam50_subtype_selected", "is_basal_like",
                    "er_status_by_ihc", "pr_status_by_ihc", "her2_status_by_ihc",
                    "her2_fish_status", "her2_resolved", "her2_route",
                    "receptor_label"] + COMPOSITION_VARS + ["n_primary_slides"])
        for p in cohort:
            d = detail[p]
            w.writerow([p, pam[p], int(basal[p]), d["er"] or "", d["pr"] or "",
                        d["her2_ihc"] or "", d["her2_fish"] or "",
                        d["her2_resolved"] or "", d["her2_route"], d["label"]] +
                       [("" if p not in comp_mean[v]
                         else f"{comp_mean[v][p]:.4f}") for v in COMPOSITION_VARS] +
                       [slides_per.get(p, 0)])

    md = []
    md.append("# Stage 68 — the receptor label and the pathologist composition vector\n")
    md.append(f"Run {stamp}. Code `code/68_receptor_label_and_composition.py`, "
              f"sha256₁₆ `{CODE_SHA[:16]}`. Gap **G1**, Objective 2.\n")
    md.append("**A label is not a result.** This stage delivers a label and a "
              "measured proxy error. No endpoint, no survival analysis, no "
              "transfer of any basal-like finding onto the receptor label.\n")
    md.append("## (a) Three-state receptor label over the frozen 528\n")
    md.append("| state | n |\n|---|---:|")
    for k in ("TNBC", "non-TNBC", "INDETERMINATE"):
        md.append(f"| {k} | {lab_counts.get(k, 0)} |")
    md.append(f"\nFixture F1 expected 77 TNBC and measured **{n_tnbc}** — "
              f"{'held' if fx['F1_tnbc_n_over_528']['held'] else 'MISSED'}. "
              f"Same table, no FISH rescue: {alt_no_fish}. Same table, HER2 "
              f"'not positive' counted as negative: {alt_lenient}.\n")
    md.append("## (b) Against the PAM50 basal-like proxy\n")
    md.append("| | TNBC | non-TNBC | INDETERMINATE |\n|---|---:|---:|---:|")
    for k, nm in (("basal_like", "basal-like"), ("not_basal_like", "not basal-like")):
        r = xt[k]
        md.append(f"| {nm} | {r['TNBC']} | {r['non-TNBC']} | {r['INDETERMINATE']} |")
    md.append(f"\nOverlap **{overlap}**. Basal-like but not triple-negative "
              f"**{basal_not_tnbc}** (plus {basal_ind} basal-like whose receptor "
              f"status is indeterminate). Triple-negative but not basal-like "
              f"**{tnbc_not_basal}**. Basal-like n = {n_basal}, not 86 — see the "
              f"86-versus-88 block in the JSON.\n")
    md.append("## (c) Composition\n")
    md.append(f"All seven variables present for **{all_seven}** of {len(cohort)} "
              f"(count, not 'complete'). percent_tumor_cells present for "
              f"{coverage['percent_tumor_cells']}.\n")
    t = test_mean
    md.append(f"One test, Mann-Whitney two-sided on percent_tumor_cells, basal-like "
              f"(n={t['n_basal_like']}, median {t['median_basal_like']}) against the "
              f"rest (n={t['n_other']}, median {t['median_other']}): "
              f"U = {t['mannwhitney_U']}, p = {t['p_two_sided']}, rank-biserial "
              f"r = {t['rank_biserial_r']}, Hodges–Lehmann shift "
              f"{t['hodges_lehmann_median_shift_basal_minus_other']}.\n")
    md.append("## (d) Join audit\n")
    md.append(f"- clinical_patient biotab, key `bcr_patient_barcode`: "
              f"{join_clin['matched']} of {len(cohort)} matched, "
              f"losses {join_clin['lost'] or 'ZERO'}.\n"
              f"- biospecimen_slide biotab, key `bcr_sample_barcode[:12]` after the "
              f"sample-type-01 filter: {len(slides_per)} of {len(cohort)} patients "
              f"reached, {all_seven} carrying all seven values.\n"
              f"- PanCanAtlas label table: "
              f"{join_pam['cohort_patients_with_a_call']} of {len(cohort)} called, "
              f"{join_pam['cohort_patients_without_a_call']} without.\n")
    md.append("## What this stage does NOT establish\n")
    for s in art["what_this_stage_does_NOT_establish"]:
        md.append(f"- {s}")
    mdtxt = "\n".join(md) + "\n"
    hits = sorted({m.group(0) for pat in FORBIDDEN
                   for m in re.finditer(pat, mdtxt, re.I)})
    if hits:
        print(f"refusing: forbidden words in the report: {hits}", file=sys.stderr)
        return 5
    open(os.path.join(OUT, "RECEPTOR_LABEL.md"), "w").write(mdtxt)

    print(f"stage 68 written to {OUT}")
    print(f"  fixtures: " + ", ".join(
        f"{k}={'HELD' if v.get('held') else 'MISSED'}" for k, v in fx.items()))
    print(f"  label: TNBC {n_tnbc}, non-TNBC {lab_counts.get('non-TNBC',0)}, "
          f"INDETERMINATE {lab_counts.get('INDETERMINATE',0)}")
    print(f"  proxy: basal {n_basal}, overlap {overlap}, basal-not-TNBC "
          f"{basal_not_tnbc} (+{basal_ind} indeterminate), TNBC-not-basal "
          f"{tnbc_not_basal}")
    print(f"  composition all-seven coverage {all_seven}/{len(cohort)}")
    print(f"  one test p={test_mean['p_two_sided']} r={test_mean['rank_biserial_r']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
