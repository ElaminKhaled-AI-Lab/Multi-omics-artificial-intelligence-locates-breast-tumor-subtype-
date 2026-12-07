#!/usr/bin/env python3
"""
Project 2, stage 03 - CELL-LINE TRANSLATION (module M11, Gate E).

Answers, from DepMap 24Q4 and nothing else:
  1  Is HCC1937 the line we think it is?        (identity and provenance)
  2  Is it a reasonable breast / basal model?   (lineage and subtype context)
  3  Are the G8 Arm 0 calibration genes expressed and depended upon in it?
  4  Where does HCC1937 sit among breast lines for those genes?

Gate E criterion, fixed before the run: a gene proceeds in a line only if it is
expressed above a stated threshold in that line. The threshold is declared in
GATE_E below and is not chosen after seeing the numbers.

Arm 0 genes are RPL9, RPS14 and ALDOA - three of the 25 in GSE132080 - chosen so
that a measurement in HCC1937 can be compared against a published measurement in
K562, which is the only available test of cell-type transfer.

Usage:  python3 code/03_cellline_m11.py
"""
from __future__ import annotations
import csv, json, os, statistics, sys, datetime

GATE_E = {"expression_log2_tpm1_min": 1.0,
          "rationale": "log2(TPM+1) >= 1.0, i.e. about TPM >= 1, the conventional "
                       "floor for calling a transcript present in bulk RNA-seq"}
ARM0 = ["RPL9", "RPS14", "ALDOA"]
TARGET_LINE = "HCC1937"

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    D = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    out = os.path.join(root, "results", "03_cellline")
    os.makedirs(out, exist_ok=True)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "depmap_release": "24Q4 Public (figshare 27993248, DOI 10.25452/figshare.plus.27993248.v1)",
           "gate_E": GATE_E, "arm0_genes": ARM0}

    # ---- 1. identity ------------------------------------------------
    models = list(csv.DictReader(open(os.path.join(D, "Model.csv"), encoding="utf-8")))
    hit = [m for m in models if m.get("CellLineName", "").replace("-", "").upper() == TARGET_LINE
           or m.get("StrippedCellLineName", "").upper() == TARGET_LINE]
    if not hit:
        sys.exit(f"{TARGET_LINE} not found in Model.csv")
    if len(hit) > 1:
        print(f"WARNING: {len(hit)} records match {TARGET_LINE}")
    m = hit[0]
    keep = ["ModelID", "CellLineName", "StrippedCellLineName", "OncotreeLineage",
            "OncotreePrimaryDisease", "OncotreeSubtype", "OncotreeCode", "Sex",
            "Age", "PatientID", "SourceType", "GrowthPattern", "PrimaryOrMetastasis",
            "SampleCollectionSite", "DepmapModelType", "RRID", "LegacyMolecularSubtype"]
    ident = {k: m.get(k, "") for k in keep if k in m}
    rep["identity"] = ident
    mid = m["ModelID"]
    print(f"{TARGET_LINE} -> {mid}")
    for k, v in ident.items():
        if v:
            print(f"  {k:24s} {v}")

    breast = [x for x in models if x.get("OncotreeLineage") == "Breast"]
    breast_ids = {x["ModelID"] for x in breast}
    rep["breast_panel"] = {"n_models": len(breast)}
    from collections import Counter
    rep["breast_panel"]["subtypes"] = dict(Counter(x.get("OncotreeSubtype", "?") for x in breast).most_common())
    print(f"\nbreast models in release: {len(breast)}")

    # ---- 2. dependency ---------------------------------------------
    dep_path = os.path.join(D, "CRISPRGeneEffect.csv")
    dep = {"status": "absent"}
    if os.path.exists(dep_path) and os.path.getsize(dep_path) > 400_000_000:
        with open(dep_path, encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split(",")
            # gene columns look like "SYMBOL (ENTREZ)"
            sym = {c.split(" (")[0]: j for j, c in enumerate(hdr)}
            cols = {g: sym[g] for g in ARM0 if g in sym}
            rows = {}
            for line in fh:
                f = line.rstrip("\n").split(",")
                if not f or f[0] not in breast_ids:
                    continue
                rows[f[0]] = f
        def val(f, j):
            try:
                return float(f[j])
            except (ValueError, IndexError):
                return None
        dep = {"status": "ok", "genes_found": list(cols), "genes_missing": [g for g in ARM0 if g not in cols],
               "breast_models_with_crispr": len(rows), "per_gene": {}}
        for g, j in cols.items():
            vals = {mi: val(f, j) for mi, f in rows.items()}
            vals = {k: v for k, v in vals.items() if v is not None}
            mine = vals.get(mid)
            others = sorted(vals.values())
            pct = (sum(1 for v in others if v < mine) / len(others) * 100) if mine is not None and others else None
            dep["per_gene"][g] = {
                "hcc1937_gene_effect": mine,
                "breast_panel_n": len(others),
                "breast_panel_median": statistics.median(others) if others else None,
                "breast_panel_min": others[0] if others else None,
                "breast_panel_max": others[-1] if others else None,
                "hcc1937_percentile_among_breast": round(pct, 1) if pct is not None else None,
                "interpretation": ("strong dependency (<= -1.0, the conventional essentiality cut)"
                                   if mine is not None and mine <= -1.0 else
                                   "dependency present but below the conventional cut"
                                   if mine is not None and mine <= -0.5 else
                                   "not a dependency in this line" if mine is not None else "no value"),
            }
    rep["dependency"] = dep

    # ---- 3. expression ---------------------------------------------
    exp_path = os.path.join(D, "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    expected = 506628654
    expr = {"status": "absent"}
    if os.path.exists(exp_path) and os.path.getsize(exp_path) >= expected:
        with open(exp_path, encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split(",")
            sym = {c.split(" (")[0]: j for j, c in enumerate(hdr)}
            cols = {g: sym[g] for g in ARM0 if g in sym}
            myrow = None
            for line in fh:
                if line.startswith(mid + ","):
                    myrow = line.rstrip("\n").split(",")
                    break
        expr = {"status": "ok", "per_gene": {}}
        for g, j in cols.items():
            try:
                v = float(myrow[j])
            except (TypeError, ValueError, IndexError):
                v = None
            expr["per_gene"][g] = {
                "hcc1937_log2_tpm1": v,
                "gate_E": ("PASS" if v is not None and v >= GATE_E["expression_log2_tpm1_min"]
                           else "FAIL" if v is not None else "NO VALUE"),
            }
    elif os.path.exists(exp_path):
        expr = {"status": "incomplete_download",
                "bytes_present": os.path.getsize(exp_path), "bytes_expected": expected}
    rep["expression"] = expr

    # ---- Gate E verdict --------------------------------------------
    verdict = {}
    for g in ARM0:
        e = rep["expression"].get("per_gene", {}).get(g, {}).get("gate_E", "PENDING")
        d = rep["dependency"].get("per_gene", {}).get(g, {}).get("hcc1937_gene_effect")
        verdict[g] = {"expression_gate": e, "crispr_gene_effect": d,
                      "proceeds_in_HCC1937": (e == "PASS")}
    rep["gate_E_verdict"] = verdict
    json.dump(rep, open(os.path.join(out, "cellline_m11.json"), "w"), indent=2)

    # ---- report ----------------------------------------------------
    w = open(os.path.join(out, "CELLLINE_M11.md"), "w").write
    w("# Project 2, stage 03 - HCC1937 and the Arm 0 calibration genes (module M11)\n\n")
    w(f"Generated: {rep['generated']}\n\nSource: DepMap {rep['depmap_release']}\n\n")
    w("## Identity and provenance\n\n| Field | Value |\n|---|---|\n")
    for k, v in ident.items():
        if v:
            w(f"| {k} | {v} |\n")
    w(f"\nBreast models in this release: **{len(breast)}**.\n")
    if dep["status"] == "ok":
        w("\n## CRISPR dependency, HCC1937 against the breast panel\n\n")
        w("| Gene | HCC1937 gene effect | Breast median | Breast range | HCC1937 percentile | Reading |\n|---|---:|---:|---|---:|---|\n")
        for g, d in dep["per_gene"].items():
            w(f"| {g} | {d['hcc1937_gene_effect']:.3f} | {d['breast_panel_median']:.3f} | "
              f"{d['breast_panel_min']:.3f} to {d['breast_panel_max']:.3f} | "
              f"{d['hcc1937_percentile_among_breast']} | {d['interpretation']} |\n")
        w(f"\nBreast models with CRISPR data: {dep['breast_models_with_crispr']}.\n")
    if expr["status"] == "ok":
        w("\n## Expression and Gate E\n\n| Gene | HCC1937 log2(TPM+1) | Gate E |\n|---|---:|---|\n")
        for g, e in expr["per_gene"].items():
            w(f"| {g} | {e['hcc1937_log2_tpm1']:.3f} | **{e['gate_E']}** |\n")
        w(f"\nCriterion, fixed before the run: {GATE_E['rationale']}.\n")
    else:
        w(f"\n## Expression\n\n**Not evaluated: {expr['status']}.** "
          "Gate E is PENDING for all Arm 0 genes until the expression table is complete.\n")
    w("\n## What this does not establish\n\n")
    w("- Dependency in DepMap is CRISPR knockout, that is near-complete loss. It says "
      "nothing about how much suppression is required, which is the whole point of S\\*.\n")
    w("- These three genes are pan-essential by construction. Their behaviour in HCC1937 "
      "calibrates the assay; it does not indicate anything about druggable targets.\n")
    w("- Identity here is DepMap's record of the line, not an authentication of the vial "
      "in this laboratory. Short-tandem-repeat profiling of the working stock is a separate, "
      "necessary step before any wet-lab result stands.\n")
    print("\nGate E verdict:", json.dumps(verdict, indent=2))
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
