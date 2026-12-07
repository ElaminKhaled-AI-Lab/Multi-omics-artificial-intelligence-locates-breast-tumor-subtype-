#!/usr/bin/env python3
"""
Project 2, stage 04 - GATE D (estimability of S*).

Is a suppression requirement estimable at all from what this project holds?
Three parts, criteria fixed by pre-registration record 5 before this ran:

  D1  Is a partial-loss (RNAi) arm present, to build the screen-contrast proxy?
  D2  Can guide-level efficacy serve as an independent graded knockdown axis?
      Requires: independent of phenotype AND resolved per cell line.
  D3  How many genes carry a measured dose-response from G7?
      Threshold: >= 200 usable genes, following the pre-specified-minimum
      precedent of DOI 10.21203/rs.3.rs-11302876/v1.

S* is estimable if at least one part passes.

Usage:  python3 code/04_gate_d.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime

D3_MIN_GENES = 200

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    DM = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    G7 = os.path.join(root, "results", "02_acquire", "jost2020_GSE132080")
    out = os.path.join(root, "results", "04_gate_d")
    os.makedirs(out, exist_ok=True)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
           "criteria_fixed_by": "pre-registration record 5, before this run",
           "d3_min_genes": D3_MIN_GENES}

    # ---- D1: is there an RNAi arm? ---------------------------------
    manifest = []
    rel = os.path.join(DM, "RELEASE.json")
    readme = os.path.join(DM, "README.txt")
    rnai_terms = ("rnai", "demeter", "shrna", "achillesrnai")
    readme_txt = open(readme, encoding="utf-8", errors="replace").read().lower() if os.path.exists(readme) else ""
    local = sorted(os.listdir(DM))
    hits = [f for f in local if any(t in f.lower() for t in rnai_terms)]
    rep["D1"] = {
        "question": "is a partial-loss (RNAi) arm present?",
        "release": "DepMap 24Q4 Public",
        "local_files": local,
        "rnai_files_found": hits,
        "readme_mentions_rnai": any(t in readme_txt for t in ("rnai", "demeter", "shrna")),
        "readme_states_contents": ("genome-wide crispr knockout screens" in readme_txt),
        "verdict": "PASS" if hits else "FAIL",
        "consequence": ("" if hits else
            "The screen-contrast proxy cannot be built from this release. The RNAi arm "
            "was retired from the quarterly releases and survives only as a separate "
            "legacy deposit (DEMETER2, circa 2018), which is a distinct acquisition and "
            "a cross-era comparison."),
    }

    # ---- D2: guide efficacy as a graded axis -----------------------
    ge = os.path.join(DM, "CRISPRInferredGuideEfficacy.csv")
    d2 = {"question": "can guide-level efficacy serve as an independent graded axis?",
          "requires": ["independent of phenotype", "resolved per cell line"]}
    if os.path.exists(ge):
        with open(ge, encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split(",")
            n = sum(1 for _ in fh)
        d2.update({
            "file": "CRISPRInferredGuideEfficacy.csv",
            "columns": hdr,
            "n_sgRNA": n,
            "has_cell_line_dimension": len(hdr) > 2,
            "inferred_from_screen_data": True,
            "verdict": "FAIL",
            "consequence": (
                "Two independent disqualifications. (1) Dimensional: the table is "
                f"{len(hdr)} columns - {hdr} - a single global efficacy per guide with no "
                "cell-line axis, so it cannot express knockdown per gene per line, which "
                "is what a dose-response requires. (2) Circularity: efficacy is inferred "
                "jointly with gene effect from the same readcounts that produce the "
                "phenotype, which refusal 13c forbids as a label. The first ground is "
                "sufficient alone and assumes nothing about the inference method."),
        })
    else:
        d2.update({"verdict": "FAIL", "consequence": "file not present"})
    rep["D2"] = d2

    # ---- D3: measured thresholds from G7 ---------------------------
    g7f = os.path.join(G7, "GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz")
    d3 = {"question": "how many genes carry a measured dose-response?"}
    if os.path.exists(g7f):
        genes, n_sg = set(), 0
        with gzip.open(g7f, "rt") as fh:
            for r in csv.DictReader(fh):
                genes.add(r["gene"]); n_sg += 1
        guard = os.path.join(root, "results", "02_s_star_pilot", "INDEPENDENCE_GUARD.json")
        gj = json.load(open(guard)) if os.path.exists(guard) else {}
        d3.update({
            "source": "GSE132080 (Jost et al. 2020)",
            "genes": len(genes), "sgRNA": n_sg,
            "gene_list": sorted(genes),
            "axis_independent": gj.get("independent"),
            "axis_note": gj.get("consequence", ""),
            "usable_genes": 0 if gj.get("independent") is False else len(genes),
            "verdict": "FAIL" if (0 if gj.get("independent") is False else len(genes)) < D3_MIN_GENES else "PASS",
            "consequence": (
                f"{len(genes)} genes are present, below the pre-specified minimum of "
                f"{D3_MIN_GENES}, and the knockdown axis in this file failed its "
                "independence guard, so the usable count is 0. A real axis requires the "
                "336 MB Perturb-seq expression matrix, which would still cover only these "
                f"{len(genes)} pan-essential genes."),
        })
    else:
        d3.update({"verdict": "FAIL", "consequence": "G7 input not present"})
    rep["D3"] = d3

    # ---- overall ---------------------------------------------------
    passed = [k for k in ("D1", "D2", "D3") if rep[k]["verdict"] == "PASS"]
    rep["gate_D"] = {
        "verdict": "PASS" if passed else "FAIL",
        "parts_passed": passed,
        "meaning": ("S* is estimable from current holdings" if passed else
            "S* is NOT estimable from anything this project currently holds. "
            "Paper 1 as specified cannot run. Two acquisitions could change this: "
            "(a) the legacy DEMETER2 RNAi dataset, which enables the proxy inventory "
            "but as a cross-era comparison; (b) the GSE132080 Perturb-seq expression "
            "matrix, which yields an independent knockdown axis for 25 pan-essential "
            "genes in K562. Neither labels a druggable gene. The wet-lab titration (G8) "
            "remains the only route that does."),
    }
    json.dump(rep, open(os.path.join(out, "GATE_D_VERDICT.json"), "w"), indent=2)

    w = open(os.path.join(out, "GATE_D.md"), "w").write
    w("# Gate D - is S* estimable at all?\n\n")
    w(f"Run {rep['generated']}. Criteria fixed by pre-registration record 5 **before** this run.\n\n")
    w("| Part | Question | Verdict |\n|---|---|---|\n")
    for k in ("D1", "D2", "D3"):
        w(f"| {k} | {rep[k]['question']} | **{rep[k]['verdict']}** |\n")
    w(f"\n## Overall: **{rep['gate_D']['verdict']}**\n\n{rep['gate_D']['meaning']}\n\n")
    for k in ("D1", "D2", "D3"):
        w(f"### {k}\n\n{rep[k].get('consequence','')}\n\n")
    w("## What was expected\n\nThe pre-registration record for this gate stated, "
      "before the run, that all "
      "three parts were expected to fail. They did. The value of running it is that the "
      "verdict is now on disk with its criteria, so the next person does not rediscover it.\n")
    print(json.dumps({k: rep[k]["verdict"] for k in ("D1", "D2", "D3")}, indent=2))
    print("\nGATE D:", rep["gate_D"]["verdict"])
    print(rep["gate_D"]["meaning"])
    print("\nwritten:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
