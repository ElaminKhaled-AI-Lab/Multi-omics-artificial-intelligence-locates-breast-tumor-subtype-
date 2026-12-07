#!/usr/bin/env python3
"""
Project 2, stage 06 - GATE D, second run: DEMETER2 against DepMap CRISPR.

Criteria fixed by pre-registration record 6 BEFORE the data were examined:
  1  identifier mapping  >= 80 % of DEMETER2 cell lines map to DepMap ModelIDs
  2  overlap             >= 200 genes that are a dependency in at least one
                         modality across >= 20 shared cell lines
  3  breast overlap      counted and reported separately, however small

Dependency threshold, pre-stated: gene effect <= -0.5 in either modality.

The era gap is declared, not buried: DEMETER2 is a 2020 RNAi release and
DepMap CRISPR here is 24Q4 (2024). Any comparison is cross-pipeline and
cross-era, which is the caution Lu et al. raise about their own phase-1
replication.

Usage:  python3 code/06_gate_d2.py
"""
from __future__ import annotations
import csv, json, os, sys, datetime
import numpy as np

MIN_MAP_FRACTION = 0.80
MIN_GENES = 200
MIN_SHARED_LINES = 20
DEP_THRESHOLD = -0.5

def norm_gene(g: str) -> str:
    """'A1BG (1)' -> 'A1BG'. Both sources use symbol (entrez)."""
    return g.strip().strip('"').split(" (")[0]

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    D2 = os.path.join(root, "results", "02_acquire", "demeter2_rnai")
    out = os.path.join(root, "results", "06_gate_d2")
    os.makedirs(out, exist_ok=True)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "criteria_fixed_by": "pre-registration record 6, before the data were examined",
           "criteria": {"min_map_fraction": MIN_MAP_FRACTION, "min_genes": MIN_GENES,
                        "min_shared_lines": MIN_SHARED_LINES,
                        "dependency_threshold": DEP_THRESHOLD},
           "era_gap": "DEMETER2 RNAi release 2020 (figshare 6025238 v6) against DepMap "
                      "CRISPR 24Q4 (2024). Cross-pipeline and cross-era."}

    # ---- 1. identifier mapping -------------------------------------
    models = list(csv.DictReader(open(os.path.join(DM, "Model.csv"), encoding="utf-8")))
    ccle_to_model = {m["CCLEName"]: m["ModelID"] for m in models if m.get("CCLEName")}
    lineage = {m["ModelID"]: m.get("OncotreeLineage", "") for m in models}

    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        d2_cols = [c.strip().strip('"') for c in fh.readline().rstrip("\n").split(",")][1:]
    mapped = {c: ccle_to_model[c] for c in d2_cols if c in ccle_to_model}
    frac = len(mapped) / len(d2_cols) if d2_cols else 0.0
    rep["mapping"] = {"d2_cell_lines": len(d2_cols), "mapped_to_ModelID": len(mapped),
                      "fraction": round(frac, 4),
                      "unmapped_examples": [c for c in d2_cols if c not in ccle_to_model][:10],
                      "verdict": "PASS" if frac >= MIN_MAP_FRACTION else "FAIL"}
    print(f"identifier mapping: {len(mapped)}/{len(d2_cols)} = {frac:.1%}  "
          f"-> {rep['mapping']['verdict']}")

    # ---- 2. shared lines -------------------------------------------
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        cr_hdr = fh.readline().rstrip("\n").split(",")
        cr_models = []
        for line in fh:
            cr_models.append(line.split(",", 1)[0])
    cr_model_set = set(cr_models)
    shared = {c: m for c, m in mapped.items() if m in cr_model_set}
    shared_breast = {c: m for c, m in shared.items() if lineage.get(m) == "Breast"}
    rep["shared_lines"] = {"n": len(shared), "n_breast": len(shared_breast),
                           "breast_ModelIDs": sorted(shared_breast.values())}
    print(f"shared cell lines: {len(shared)} ({len(shared_breast)} breast)")
    if len(shared) < MIN_SHARED_LINES:
        rep["gate_D2"] = {"verdict": "FAIL", "reason": "too few shared cell lines"}
        json.dump(rep, open(os.path.join(out, "GATE_D2_VERDICT.json"), "w"), indent=2)
        print("GATE D2: FAIL (shared lines)"); return 0

    # ---- 3. gene overlap and dependency counts ---------------------
    # CRISPR: rows = models, cols = genes. Keep shared models only.
    cr_gene_idx = {norm_gene(g): j for j, g in enumerate(cr_hdr) if j > 0}
    want_models = set(shared.values())
    cr_rows = {}
    with open(os.path.join(DM, "CRISPRGeneEffect.csv"), encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            mid = line.split(",", 1)[0]
            if mid in want_models:
                cr_rows[mid] = line.rstrip("\n").split(",")
    print(f"CRISPR rows loaded for shared models: {len(cr_rows)}")

    # D2: rows = genes, cols = cell lines. Keep shared columns only.
    col_pos = {c: i + 1 for i, c in enumerate(d2_cols)}   # +1 for the rowname column
    shared_ccle = sorted(shared)
    keep_pos = [col_pos[c] for c in shared_ccle]
    model_order = [shared[c] for c in shared_ccle]

    genes_pass, genes_seen, n_both = 0, 0, 0
    detail = []
    with open(os.path.join(D2, "D2_combined_gene_dep_scores.csv"), encoding="utf-8") as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split(",")
            g = norm_gene(f[0])
            genes_seen += 1
            j = cr_gene_idx.get(g)
            if j is None:
                continue
            n_both += 1
            n_dep = 0
            for pos, mid in zip(keep_pos, model_order):
                try:
                    rv = float(f[pos])
                except (ValueError, IndexError):
                    rv = None
                row = cr_rows.get(mid)
                try:
                    cv = float(row[j]) if row else None
                except (ValueError, IndexError):
                    cv = None
                if (rv is not None and rv <= DEP_THRESHOLD) or (cv is not None and cv <= DEP_THRESHOLD):
                    n_dep += 1
            if n_dep >= MIN_SHARED_LINES:
                genes_pass += 1
                if len(detail) < 25:
                    detail.append({"gene": g, "lines_with_dependency": n_dep})
    rep["genes"] = {"d2_genes": genes_seen, "genes_in_both_sources": n_both,
                    "genes_dependency_in_>=%d_shared_lines" % MIN_SHARED_LINES: genes_pass,
                    "examples": detail,
                    "verdict": "PASS" if genes_pass >= MIN_GENES else "FAIL"}
    print(f"genes in both sources: {n_both}")
    print(f"genes with a dependency in >= {MIN_SHARED_LINES} shared lines: {genes_pass} "
          f"-> {rep['genes']['verdict']}")

    all_pass = (rep["mapping"]["verdict"] == "PASS" and rep["genes"]["verdict"] == "PASS")
    rep["gate_D2"] = {
        "verdict": "PASS" if all_pass else "FAIL",
        "meaning": ("The screen-contrast proxy inventory is constructible: enough genes and "
                    "lines are shared between the RNAi and CRISPR modalities. This does NOT "
                    "make the contrast a valid label - that is Gate X' - it only makes the "
                    "inventory buildable, and it must be reported as cross-era."
                    if all_pass else
                    "The proxy inventory is not constructible under the pre-specified criteria."),
        "breast_caveat": (f"Only {len(shared_breast)} shared lines are breast. A pan-cancer "
                          "overlap says nothing about the programme's application."),
    }
    json.dump(rep, open(os.path.join(out, "GATE_D2_VERDICT.json"), "w"), indent=2)

    w = open(os.path.join(out, "GATE_D2.md"), "w").write
    w("# Gate D, second run - DEMETER2 RNAi against DepMap CRISPR 24Q4\n\n")
    w(f"Run {rep['generated']}. Criteria fixed by pre-registration record 6 **before** the data "
      "were examined.\n\n")
    w(f"> **Era gap, declared:** {rep['era_gap']}\n\n")
    w("| Criterion | Threshold | Observed | Verdict |\n|---|---|---|---|\n")
    w(f"| identifier mapping | >= {MIN_MAP_FRACTION:.0%} | {frac:.1%} "
      f"({len(mapped)}/{len(d2_cols)}) | **{rep['mapping']['verdict']}** |\n")
    w(f"| genes with dependency in >= {MIN_SHARED_LINES} shared lines | >= {MIN_GENES} | "
      f"{genes_pass} | **{rep['genes']['verdict']}** |\n")
    w(f"\nShared cell lines: **{len(shared)}**, of which **{len(shared_breast)} breast**.\n")
    w(f"Genes present in both sources: **{n_both}**.\n")
    w(f"\n## Overall: **{rep['gate_D2']['verdict']}**\n\n{rep['gate_D2']['meaning']}\n\n")
    w(f"{rep['gate_D2']['breast_caveat']}\n\n")
    w("## What this does not establish\n\n"
      "- Constructible is not valid. Whether the contrast *means* anything is Gate X', "
      "and the adjacent-domain audit at DOI 10.21203/rs.3.rs-11302876/v1 found the "
      "equivalent quantity to be a function of precision alone.\n"
      "- The RNAi and CRISPR screens were run years apart on differently processed line "
      "panels. Every output must say so.\n")
    print("\nGATE D2:", rep["gate_D2"]["verdict"])
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
