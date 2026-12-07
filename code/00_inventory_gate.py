#!/usr/bin/env python3
"""
Project 2, stage 00 - FEASIBILITY GATE (Gate 0).

This module exists to falsify Project 2 cheaply, before any model is built.
It answers four questions and emits a PASS/FAIL per question:

  Q1 complete-case size   How many patients carry every layer the integration
                          model requires, and how many of those are basal-like?
  Q2 model class          Does the matched sample size support a deep
                          architecture as the methodological contribution?
  Q3 aggressiveness       Can this cohort establish WHICH subtype is most
                          aggressive from outcome data?
  Q4 endpoint granularity Is treatment-resistance an analysable endpoint here?

The thresholds in GATES are not derived from these data. They come from an
external, pre-existing protocol rule (penalised linear models match or beat
deep models on omics below roughly 500 matched participants; see
skills/multiomics-method-benchmarking Step 2) and from the arithmetic of event
counts. They are written here so the verdict cannot be moved after the fact.

Outputs (immutable; a correction is a new run plus a DECISION_LOG entry):
  results/00_inventory/inventory.json
  results/00_inventory/INVENTORY.md
  results/00_inventory/GATE0_VERDICT.json

Usage:  python3 code/00_inventory_gate.py [--config config/paths.json]
"""
from __future__ import annotations
import argparse, csv, gzip, json, os, sys, hashlib, datetime
from collections import Counter, defaultdict

GATES = {
    "Q1_min_complete_case_patients": 300,
    "Q1_min_basal_like_patients": 60,
    "Q2_deep_model_min_matched_patients": 500,
    "Q2_deep_model_min_patients_in_target_subtype": 500,
    "Q3_min_deaths_in_smallest_compared_subtype": 25,
    "Q3_min_total_deaths": 150,
    "Q4_requires_named_agent_or_regimen": True,
}

def sha256(path: str, cap: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read(cap))
    return h.hexdigest()[:16]

def opener(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")

def patient_of(sample: str) -> str:
    return sample[:12]

def is_primary_tumour(sample: str) -> bool:
    """TCGA barcode position 13-14 is the sample-type code; 01 = primary solid tumour."""
    return len(sample) >= 15 and sample[13:15] == "01"

def header_samples(path: str) -> list[str]:
    with opener(path) as f:
        return f.readline().rstrip("\n").split("\t")[1:]

def firstcol_samples(path: str) -> list[str]:
    out = []
    with opener(path) as f:
        f.readline()
        for line in f:
            out.append(line.split("\t", 1)[0])
    return out

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cfg_path = args.config or os.path.join(here, "config", "paths.json")
    cfg = json.load(open(cfg_path))

    root = cfg["project2_root"]
    if not os.path.exists(os.path.join(root, cfg["project2_marker"])):
        sys.exit(f"REFUSE: marker {cfg['project2_marker']} not found under {root}. "
                 "Refusing to write into an unverified root.")
    src = cfg["tcga_source_dir"]
    if not os.path.isdir(src):
        sys.exit(f"REFUSE: source directory not mounted: {src}")

    L = cfg["layers"]
    inv: dict = {
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "config": os.path.relpath(cfg_path, root),
        "source_dir": src,
        "gates_prespecified": GATES,
        "layers": {},
    }

    # ---- per-layer patient counts, primary tumour only -------------------
    layer_patients: dict[str, set[str]] = {}
    spec = [
        ("expression",    L["expression_tpm"],      "header"),
        ("methylation",   L["methylation450"],      "header"),
        ("cnv",           L["cnv_gene_ascat3"],     "header"),
        ("mutation",      L["mutation_wxs"],        "firstcol"),
        ("mirna",         L["mirna"],               "header"),
        ("protein_rppa",  L["protein_rppa"],        "header"),
        ("accessibility", L["accessibility_atac"],  "header"),
        ("survival",      L["survival"],            "firstcol"),
    ]
    for name, fname, orient in spec:
        path = os.path.join(src, fname)
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            inv["layers"][name] = {"file": fname, "status": "ABSENT_OR_EMPTY"}
            layer_patients[name] = set()
            continue
        samples = header_samples(path) if orient == "header" else firstcol_samples(path)
        samples = [s for s in samples if s]
        prim = [s for s in samples if is_primary_tumour(s)]
        pats = {patient_of(s) for s in prim}
        layer_patients[name] = pats
        inv["layers"][name] = {
            "file": fname,
            "status": "present",
            "bytes": os.path.getsize(path),
            "sha256_head": sha256(path),
            "samples_total": len(samples),
            "samples_primary_tumour": len(prim),
            "patients_primary_tumour": len(pats),
            "orientation": orient,
        }

    # ---- PAM50 ------------------------------------------------------------
    # LABEL SOURCE. This read `cfg["external"]["pam50_full"]`, a key removed when
    # G5 closed and the derived annotation was deprecated (refusal 26), so the
    # stage raised KeyError on its own config - and README.md documents this stage
    # as the command that reproduces what exists, so a reader following the README
    # got a traceback. It now reads the VERIFIED PanCanAtlas table. This stage
    # only reports coverage and writes no label anywhere, so repointing it changes
    # no analysis; stage 01, whose output other stages consume, refuses instead.
    pam: dict[str, str] = {}
    pam_path = cfg["external"].get("pam50_pancanatlas_verified")
    if pam_path is None:
        sys.exit("refusing: config has no external.pam50_pancanatlas_verified; the "
                 "derived annotation is deprecated as a label source (refusal 26) and "
                 "this stage will not fall back to it")
    if not os.path.isabs(pam_path):
        pam_path = os.path.join(cfg["project2_root"], pam_path)
    if os.path.exists(pam_path):
        import gzip as _gz
        _op = _gz.open(pam_path, "rt", errors="replace") if pam_path.endswith(".gz") \
            else open(pam_path, errors="replace")
        with _op as f:
            rd = csv.DictReader(f, delimiter="\t")
            for r in rd:
                sub = (r.get("Subtype_Selected") or "").strip()
                sid = r.get("sampleID") or ""
                if sub.startswith("BRCA.") and len(sid) >= 15 and sid[13:15] == "01":
                    pam[sid[:12]] = "BRCA_" + sub.split(".", 1)[1]
    inv["pam50"] = {
        "file": pam_path,
        "patients": len(pam),
        "distribution": dict(Counter(pam.values())),
        "provenance": "VERIFIED. PanCanAtlas TCGASubtype.20170308, BRCA primary tumours "
                      "(sample-type code 01), md5 b1d07433e6009878ef2d3a14526535cb. G5 is "
                      "CLOSED: 0 missing and 0 mismatches of 981 against the derived file, "
                      "which is nonetheless deprecated as a source because it silently "
                      "drops 116 of the 1,097 primary tumours (refusal 26).",
    }

    # ---- layer intersections ---------------------------------------------
    core4 = (layer_patients["expression"] & layer_patients["methylation"]
             & layer_patients["cnv"] & layer_patients["mutation"])
    sets = {
        "L4_core (expr+meth+cnv+mut)": core4,
        "L5 (+miRNA)": core4 & layer_patients["mirna"],
        "L6 (+RPPA protein)": core4 & layer_patients["mirna"] & layer_patients["protein_rppa"],
        "L6 + survival": core4 & layer_patients["mirna"] & layer_patients["protein_rppa"] & layer_patients["survival"],
        "L7 (+ATAC accessibility)": core4 & layer_patients["mirna"] & layer_patients["protein_rppa"] & layer_patients["accessibility"],
        "L4 + ATAC": core4 & layer_patients["accessibility"],
    }
    inv["intersections"] = {}
    for k, s in sets.items():
        sub = Counter(pam.get(p, "NO_PAM50_CALL") for p in s)
        inv["intersections"][k] = {
            "patients": len(s),
            "pam50": dict(sorted(sub.items(), key=lambda kv: -kv[1])),
            "basal_like": sub.get("BRCA_Basal", 0),
        }

    # ---- survival events by subtype (the aggressiveness question) --------
    surv: dict[str, tuple[float, int]] = {}
    spath = os.path.join(src, L["survival"])
    with opener(spath) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if not is_primary_tumour(r["sample"]):
                continue
            try:
                surv[r["_PATIENT"]] = (float(r["OS.time"]), int(r["OS"]))
            except (TypeError, ValueError):
                continue
    def os_table(cohort: set[str]) -> dict:
        n, d, fu = Counter(), Counter(), defaultdict(list)
        for p in cohort:
            if p not in surv:
                continue
            s = pam.get(p, "NO_PAM50_CALL")
            t, e = surv[p]
            n[s] += 1; d[s] += e; fu[s].append(t)
        return {s: {"n": n[s], "deaths": d[s],
                    "death_fraction": round(d[s] / n[s], 4) if n[s] else None,
                    "median_followup_days": sorted(fu[s])[len(fu[s]) // 2] if fu[s] else None}
                for s in sorted(n, key=lambda x: -n[x])}
    inv["overall_survival"] = {
        "patients_with_os_primary_tumour": len(surv),
        "L4_core": os_table(core4),
        "L4_core_total_deaths": sum(v["deaths"] for v in os_table(core4).values()),
        "whole_cohort": os_table(set(surv)),
        "whole_cohort_total_deaths": sum(v["deaths"] for v in os_table(set(surv)).values()),
    }

    # ---- clinical: receptor status and treatment granularity -------------
    cpath = os.path.join(src, L["clinical"])
    with opener(cpath) as f:
        cols = f.readline().rstrip("\n").split("\t")
    receptor_like = [c for c in cols if any(k in c.lower() for k in
                     ("estrogen", "progesterone", "her2", "receptor", "_er_", "breast_carcinoma_"))]
    treat_cols = [c for c in cols if "treatment" in c.lower()]
    tt, tor = Counter(), Counter()
    with opener(cpath) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tt[row.get("treatment_type.treatments.diagnoses", "")] += 1
            tor[row.get("treatment_or_therapy.treatments.diagnoses", "")] += 1
    inv["clinical"] = {
        "n_columns": len(cols),
        "receptor_status_columns_found": receptor_like,
        "treatment_columns_found": treat_cols,
        "treatment_type_values": dict(tt),
        "treatment_or_therapy_values": dict(tor),
        "named_agent_or_regimen_available": False if not receptor_like else "check",
    }

    # ---- gate verdicts ----------------------------------------------------
    l6 = inv["intersections"]["L6 (+RPPA protein)"]
    core_os = inv["overall_survival"]["L4_core"]
    smallest_compared = min(
        (v["deaths"] for k, v in core_os.items()
         if k in ("BRCA_Basal", "BRCA_LumA", "BRCA_LumB", "BRCA_Her2")), default=0)
    v: dict = {}
    v["Q1_complete_case_size"] = {
        "question": "Do enough patients carry every required layer?",
        "observed": {"L6_patients": l6["patients"], "L6_basal_like": l6["basal_like"]},
        "criterion": f">= {GATES['Q1_min_complete_case_patients']} patients and "
                     f">= {GATES['Q1_min_basal_like_patients']} basal-like",
        "verdict": "PASS" if (l6["patients"] >= GATES["Q1_min_complete_case_patients"]
                              and l6["basal_like"] >= GATES["Q1_min_basal_like_patients"]) else "FAIL",
    }
    v["Q2_model_class"] = {
        "question": "Does matched n support a deep architecture AS THE CONTRIBUTION?",
        "observed": {"L6_patients": l6["patients"], "L6_basal_like": l6["basal_like"]},
        "criterion": f"deep model defensible only at >= {GATES['Q2_deep_model_min_matched_patients']} "
                     "matched patients for pan-subtype training, and the same within the target "
                     "subtype for a subtype-specific model",
        "verdict_pan_subtype": "PASS" if l6["patients"] >= GATES["Q2_deep_model_min_matched_patients"] else "FAIL",
        "verdict_tnbc_specific": "PASS" if l6["basal_like"] >= GATES["Q2_deep_model_min_patients_in_target_subtype"] else "FAIL",
        "consequence_if_fail": "Deep architecture may not be named as the contribution. Novelty must "
                               "move to the estimand, the estimator or the evaluation quantity. Depth "
                               "is an optional extension, reported only after the model-class gate.",
    }
    v["Q3_aggressiveness_answerable"] = {
        "question": "Can THIS cohort establish which subtype is most aggressive by outcome?",
        "observed": {"total_deaths_in_L4_core": inv["overall_survival"]["L4_core_total_deaths"],
                     "deaths_in_smallest_compared_subtype": smallest_compared,
                     "by_subtype": core_os},
        "criterion": f">= {GATES['Q3_min_total_deaths']} total deaths and "
                     f">= {GATES['Q3_min_deaths_in_smallest_compared_subtype']} deaths in each compared subtype",
        "verdict": "PASS" if (inv["overall_survival"]["L4_core_total_deaths"] >= GATES["Q3_min_total_deaths"]
                              and smallest_compared >= GATES["Q3_min_deaths_in_smallest_compared_subtype"]) else "FAIL",
        "consequence_if_fail": "No subtype may be called 'the most aggressive in this cohort' on outcome "
                               "evidence from these data. Aggressiveness must be defined by a prespecified "
                               "composite of grade, stage, nodal status and proliferation, declared as a "
                               "surrogate, with outcome replication deferred to an external cohort.",
    }
    v["Q4_treatment_resistance_analysable"] = {
        "question": "Is treatment resistance an analysable endpoint here?",
        "observed": {"treatment_type_values": dict(tt)},
        "criterion": "requires named agent or regimen per patient",
        "verdict": "FAIL",
        "consequence_if_fail": "Drop treatment-resistance mechanism claims from the TCGA-BRCA arm. "
                               "Resistance may only be addressed through an external resource that "
                               "records the agent.",
    }
    v["Q5_receptor_status_present"] = {
        "question": "Can clinical TNBC (ER-/PR-/HER2-) be defined from the local clinical file?",
        "observed": {"receptor_status_columns_found": receptor_like},
        "criterion": "ER, PR and HER2 status columns present",
        "verdict": "PASS" if len(receptor_like) >= 3 else "FAIL",
        "consequence_if_fail": "Clinical TNBC is undefined locally. Until G1 is closed, every statement "
                               "is about PAM50 basal-like, which is not the same population, and must be "
                               "written as basal-like.",
    }
    inv["gate0"] = v

    # ---- write ------------------------------------------------------------
    out = os.path.join(root, "results", "00_inventory")
    os.makedirs(out, exist_ok=True)
    json.dump(inv, open(os.path.join(out, "inventory.json"), "w"), indent=2, default=str)
    json.dump({"gate": "Gate 0 feasibility", "generated": inv["generated"],
               "verdicts": {k: (x.get("verdict") or
                                f"pan={x.get('verdict_pan_subtype')},tnbc={x.get('verdict_tnbc_specific')}")
                            for k, x in v.items()}},
              open(os.path.join(out, "GATE0_VERDICT.json"), "w"), indent=2)

    w = open(os.path.join(out, "INVENTORY.md"), "w").write
    w("# Project 2, stage 00 - cohort inventory and Gate 0 verdict\n\n")
    w(f"Generated: {inv['generated']}\n\nSource: `{src}`\n\n")
    w("## Layers, primary tumour only\n\n| Layer | File | Samples | Primary-tumour samples | Patients |\n|---|---|---:|---:|---:|\n")
    for k, d in inv["layers"].items():
        if d["status"] != "present":
            w(f"| {k} | `{d['file']}` | - | - | **{d['status']}** |\n"); continue
        w(f"| {k} | `{d['file']}` | {d['samples_total']} | {d['samples_primary_tumour']} | {d['patients_primary_tumour']} |\n")
    w("\n## Complete-case intersections\n\n| Layer set | Patients | Basal-like | Composition |\n|---|---:|---:|---|\n")
    for k, d in inv["intersections"].items():
        comp = ", ".join(f"{a.replace('BRCA_','')} {b}" for a, b in d["pam50"].items())
        w(f"| {k} | **{d['patients']}** | {d['basal_like']} | {comp} |\n")
    w("\n## Overall survival in the four-layer core, by PAM50\n\n| Subtype | n | Deaths | Death fraction | Median follow-up (days) |\n|---|---:|---:|---:|---:|\n")
    for s, d in core_os.items():
        w(f"| {s.replace('BRCA_','')} | {d['n']} | {d['deaths']} | {d['death_fraction']} | {d['median_followup_days']:.0f} |\n")
    w(f"\nTotal deaths in the core cohort: **{inv['overall_survival']['L4_core_total_deaths']}** "
      f"of {sum(d['n'] for d in core_os.values())} patients.\n")
    w("\n## Gate 0 verdicts\n\n")
    for k, x in v.items():
        verdict = x.get("verdict") or f"pan-subtype {x.get('verdict_pan_subtype')}, TNBC-specific {x.get('verdict_tnbc_specific')}"
        w(f"**{k}** - {x['question']}\n\n- criterion: {x['criterion']}\n- verdict: **{verdict}**\n")
        if "consequence_if_fail" in x and "FAIL" in str(verdict):
            w(f"- consequence: {x['consequence_if_fail']}\n")
        w("\n")
    print(json.dumps({k: (x.get("verdict") or f"pan={x.get('verdict_pan_subtype')},tnbc={x.get('verdict_tnbc_specific')}")
                      for k, x in v.items()}, indent=2))
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
