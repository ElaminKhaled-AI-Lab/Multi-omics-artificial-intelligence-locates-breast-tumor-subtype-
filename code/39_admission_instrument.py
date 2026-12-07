#!/usr/bin/env python3
"""
Stage 39 - the per-gene RNAi-detectability admission instrument.

Stage 37's pre-registration (`results/37_prereg_turnover/PREREG_TURNOVER.json`,
sha256[:16] 9287ca2af04e5514) fixed the estimand: a Spearman rank correlation
between consensus mRNA half-life RANK and a per-gene RNAi-detectability
ADMISSION Z, computed within shRNA-count stratum, against a line- and
stratum-matched Hart NEGv1 band. This stage builds that admission z and nothing
else. It does not read a half-life, it does not compute the correlation, and it
contains no depth axis, so there is nothing in it to difference against a
suppression requirement (refusal 55).

WHAT MAKES THIS AN INSTRUMENT RATHER THAN A SCORE
-------------------------------------------------
Three outcomes are possible for every gene, and the third is the one that makes
the other two mean anything: a gene can be admitted, not admitted, or NOT
RESOLVED at this screen's precision - the case where the gene's own measurement
interval spans the cut, so the data cannot tell. Refusal 23 exists because a
criterion with only one possible answer is worthless; an admission rule with no
"cannot tell" state is that criterion.

Operating characteristics are measured AT THE THRESHOLD APPLIED (refusal 49),
using Hart's CEGv2 core-essential set as positives and NEGv1 as negatives, and
the fraction unresolved is reported beside them rather than hidden.

The band is built over the SAME unit of observation as the statistic it judges -
breast-panel means per gene, not single-line scores - and within the same
shRNA-count stratum (refusal 48).

INPUTS (all already on disk; nothing is downloaded)
  results/02_acquire/demeter2_rnai/D2_combined_gene_dep_scores.csv
  results/02_acquire/demeter2_rnai/shRNA-mapping.csv
  results/02_acquire/reference_genesets/NEGv1.txt
  results/02_acquire/reference_genesets/CEGv2.txt

OUTPUT (immutable, ships its own source beside it per refusal 60)
  results/39_admission/ADMISSION.json, .md, and a copy of this file

EXIT CODES (each gate can fire)
  0 success
  2 PROJECT2_ROOT unset, or a required input absent
  3 output already exists
  4 too few NEGv1 genes resolved in the panel to build any band
  5 a band's spread is zero or not finite in a stratum that is used
  6 the positive and negative control sets intersect
  7 the output record carries a forbidden field name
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

STAGE = "39_admission"

# ---------------------------------------------------------------------------
# PRE-REGISTERED CONSTANTS, fixed before the first run of this stage.
# ---------------------------------------------------------------------------
PANEL_SUFFIX = "_BREAST"
MIN_PANEL_LINES = 20          # below this, information_insufficient
MIN_NEG_PER_STRATUM = 15      # below this, the stratum has no usable band
Z_CUT = -2.0                  # admitted when the z interval lies wholly below
CI_Z = 1.96                   # two-sided 95 % interval on the admission z
SHRNA_BINS = [(1, 4), (5, 5), (6, 9), (10, 20), (21, 10**6)]
# Bin edges follow the observed shRNA-per-gene distribution in this library
# (median 9, quartiles 5 and 21) and isolate the 5-shRNA mode, which holds
# 4,572 of 22,577 genes. They are fixed here, before any z is computed.

FORBIDDEN_FIELD = re.compile(
    r"(efficacy|potency|ic50|ec50|predicted|required_depth|suppression_"
    r"requirement)", re.I)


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
            return f"{lo}-{hi if hi < 10**6 else 'max'}"
    return None


def main():
    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT is unset or not a directory")
    me = os.path.abspath(__file__)
    code_digest = sha16(me)

    d2 = os.path.join(root, "results/02_acquire/demeter2_rnai")
    scores = os.path.join(d2, "D2_combined_gene_dep_scores.csv")
    mapping = os.path.join(d2, "shRNA-mapping.csv")
    gs = os.path.join(root, "results/02_acquire/reference_genesets")
    neg_p = os.path.join(gs, "NEGv1.txt")
    ceg_p = os.path.join(gs, "CEGv2.txt")
    for p in (scores, mapping, neg_p, ceg_p):
        if not os.path.isfile(p):
            die(2, f"required input absent: {p}")

    outdir = os.path.join(root, "results", STAGE)
    outjson = os.path.join(outdir, "ADMISSION.json")
    if os.path.exists(outjson):
        die(3, f"{outdir} already holds an artifact; a correction is a new run")

    NEG = read_set(neg_p)
    CEG = read_set(ceg_p)
    both = NEG & CEG
    if both:
        die(6, f"the control sets intersect on {len(both)} genes "
               f"({sorted(both)[:5]}); a gene cannot be both a positive and a "
               "negative control")

    sys.stderr.write("counting shRNAs per gene ...\n")
    shrna = {}
    with open(mapping) as fh:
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
    sys.stderr.write(f"  {len(shrna)} genes with at least one shRNA\n")

    sys.stderr.write("reading the dependency matrix ...\n")
    with open(scores) as fh:
        header = next(fh).rstrip("\n").split(",")
    panel_idx = [i for i, h in enumerate(header)
                 if h.strip('"').endswith(PANEL_SUFFIX)]
    panel_names = [header[i].strip('"') for i in panel_idx]
    sys.stderr.write(f"  {len(panel_idx)} {PANEL_SUFFIX} columns\n")

    genes = {}
    with open(scores) as fh:
        next(fh)
        for line in fh:
            parts = line.rstrip("\n").split(",")
            g = gene_of(parts[0])
            vals = []
            for i in panel_idx:
                v = parts[i].strip()
                if v and v != "NA":
                    try:
                        vals.append(float(v))
                    except ValueError:
                        pass
            if len(vals) < 2:
                genes[g] = {"n": len(vals)}
                continue
            genes[g] = {
                "n": len(vals),
                "mean": statistics.fmean(vals),
                "sd": statistics.stdev(vals),
                "median": statistics.median(vals),
            }
    sys.stderr.write(f"  {len(genes)} genes read\n")

    # ---- the band, per stratum, over the same unit as the statistic ----
    bands = {}
    neg_resolved = 0
    per_stratum_neg = {}
    for g in NEG:
        rec = genes.get(g)
        if not rec or rec["n"] < MIN_PANEL_LINES or "mean" not in rec:
            continue
        s = stratum_of(shrna.get(g, 0))
        if s is None:
            continue
        per_stratum_neg.setdefault(s, []).append(rec["mean"])
        neg_resolved += 1
    if neg_resolved < MIN_NEG_PER_STRATUM:
        die(4, f"only {neg_resolved} NEGv1 genes are resolved in this panel; "
               "no band can be built")
    for s, vals in per_stratum_neg.items():
        if len(vals) < MIN_NEG_PER_STRATUM:
            bands[s] = {"usable": False, "n_neg": len(vals),
                        "reason": f"fewer than {MIN_NEG_PER_STRATUM} NEGv1 "
                                  "genes in this stratum"}
            continue
        c, sd = statistics.fmean(vals), statistics.stdev(vals)
        if not (sd > 0) or sd != sd or sd in (float("inf"), float("-inf")):
            die(5, f"stratum {s}: the NEGv1 band spread is {sd}, so no z is "
                   "defined in a stratum this run uses")
        bands[s] = {"usable": True, "n_neg": len(vals),
                    "center": round(c, 6), "spread": round(sd, 6)}

    # ---- the admission decision, three-way plus insufficient ----
    out_genes = {}
    counts = {"admitted": 0, "not_admitted": 0,
              "not_resolved_at_this_reagent_depth": 0,
              "information_insufficient": 0}
    for g, rec in genes.items():
        s = stratum_of(shrna.get(g, 0))
        if (rec["n"] < MIN_PANEL_LINES or "mean" not in rec or s is None
                or not bands.get(s, {}).get("usable")):
            state = "information_insufficient"
            out_genes[g] = {"state": state, "stratum": s,
                            "panel_lines": rec["n"],
                            "shrna_count": shrna.get(g, 0)}
            counts[state] += 1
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
        counts[state] += 1
        out_genes[g] = {
            "state": state, "stratum": s, "panel_lines": rec["n"],
            "shrna_count": shrna.get(g, 0),
            "admission_z": round(z, 4),
            "admission_z_ci95": [round(lo, 4), round(hi, 4)],
            "panel_mean_dependency": round(rec["mean"], 4),
            "panel_median_dependency": round(rec["median"], 4),
        }

    # ---- operating characteristics AT THE THRESHOLD APPLIED (refusal 49) ----
    def chars(gene_set, label):
        st = {k: 0 for k in counts}
        for g in gene_set:
            r = out_genes.get(g)
            if r:
                st[r["state"]] += 1
        decided = st["admitted"] + st["not_admitted"]
        return {
            "set": label, "n_in_set": len(gene_set),
            "by_state": st,
            "decided": decided,
            "fraction_unresolved_of_those_with_a_band":
                (round(st["not_resolved_at_this_reagent_depth"]
                       / (decided + st["not_resolved_at_this_reagent_depth"]), 4)
                 if decided + st["not_resolved_at_this_reagent_depth"] else None),
            "fraction_admitted_of_decided":
                round(st["admitted"] / decided, 4) if decided else None,
        }

    pos = chars(CEG, "Hart CEGv2 core-essential, the POSITIVE control")
    neg = chars(NEG, "Hart NEGv1 non-essential, the NEGATIVE control")

    out = {
        "stage": STAGE,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "code_sha256_16": code_digest,
        "code_copy_beside_this_artifact": os.path.basename(me),
        "estimand_this_serves":
            "the per-gene RNAi-detectability ADMISSION Z of stage 37's "
            "pre-registration (results/37_prereg_turnover/"
            "PREREG_TURNOVER.json, sha256[:16] 9287ca2af04e5514). This stage "
            "builds the z only. It reads no half-life, computes no "
            "correlation, and contains no depth axis.",
        "what_this_is_not": [
            "not a suppression requirement, and not differenceable against one",
            "not an efficacy prediction: every quantity here is measured in "
            "the screen or derived from it arithmetically",
            "not a statement about any single cell line: the unit of "
            "observation is the gene's mean across the panel",
        ],
        "inputs": {
            "dependency_scores": {"path": scores, "sha256_16": sha16(scores)},
            "shrna_mapping": {"path": mapping, "sha256_16": sha16(mapping)},
            "negv1": {"path": neg_p, "sha256_16": sha16(neg_p),
                      "n_genes": len(NEG)},
            "cegv2": {"path": ceg_p, "sha256_16": sha16(ceg_p),
                      "n_genes": len(CEG)},
            "note": "all four were already on disk; nothing was downloaded.",
        },
        "prereg_constants": {
            "panel_suffix": PANEL_SUFFIX,
            "panel_columns": len(panel_idx),
            "min_panel_lines": MIN_PANEL_LINES,
            "min_negv1_per_stratum": MIN_NEG_PER_STRATUM,
            "z_cut": Z_CUT, "ci_z": CI_Z,
            "shrna_bins": [list(b) for b in SHRNA_BINS],
            "bin_rationale":
                "edges follow the observed shRNA-per-gene distribution of this "
                "library (median 9, quartiles 5 and 21) and isolate the "
                "5-shRNA mode; fixed before any z was computed.",
        },
        "decision_rule":
            "z = (gene's panel mean - the stratum's NEGv1 band centre) / that "
            "band's spread. The gene's own standard error across panel lines "
            "is propagated to a 95 % interval on z. ADMITTED when the whole "
            "interval lies below the cut; NOT ADMITTED when it lies wholly "
            "above; NOT RESOLVED AT THIS REAGENT DEPTH when it spans the cut. "
            "The third state is what keeps the first two meaningful "
            "(refusal 23).",
        "band_unit":
            "the band is built over per-gene panel MEANS, the same unit of "
            "observation as the statistic it judges, and within the same "
            "shRNA-count stratum (refusal 48). A band over single-line scores "
            "would be a different quantity.",
        "why_the_mean_and_not_the_median":
            "the point estimate is the panel mean because its standard error "
            "is exact under the stated assumption while the median's is not, "
            "and the decision rule needs an interval. The panel median is "
            "reported beside it for every gene so the choice can be checked.",
        "bands_by_stratum": bands,
        "counts_by_state": counts,
        "operating_characteristics_at_the_applied_cut": [pos, neg],
        "genes": out_genes,
        "still_required_before_the_estimand_can_be_computed": [
            "a consensus mRNA half-life table, which is NOT on disk and is the "
            "one acquisition stage 40 needs",
            "the five controls of stage 37's pre-registration",
            "a resolvability bar from a measured spread, which stage 37 "
            "deliberately did not fix",
        ],
    }

    def check(o, path="root"):
        if isinstance(o, dict):
            for k, v in o.items():
                if FORBIDDEN_FIELD.search(k):
                    die(7, f"forbidden field name '{k}' at {path}")
                check(v, f"{path}.{k}")
        elif isinstance(o, list):
            for i, v in enumerate(o):
                check(v, f"{path}[{i}]")

    check(out)
    os.makedirs(outdir, exist_ok=True)
    shutil.copy2(me, os.path.join(outdir, os.path.basename(me)))
    body = json.dumps(out, indent=2)
    with open(outjson, "w") as fh:
        fh.write(body + "\n")
    digest = hashlib.sha256(body.encode()).hexdigest()[:16]

    L = [f"# RNAi-detectability admission instrument — stage {STAGE}", "",
         f"Artifact digest: `{digest}`   code `{code_digest}` (copy beside it)",
         "", out["estimand_this_serves"], "",
         f"Panel: **{len(panel_idx)}** `{PANEL_SUFFIX}` lines of the DEMETER2 "
         f"combined screen. Cut: **z < {Z_CUT}** on the whole 95 % interval.",
         "", "## Bands, one per shRNA-count stratum", "",
         "| stratum | NEGv1 genes | centre | spread | usable |",
         "|---|---:|---:|---:|---|"]
    for s in sorted(bands):
        b = bands[s]
        L.append(f"| {s} | {b['n_neg']} | "
                 f"{b.get('center', '—')} | {b.get('spread', '—')} | "
                 f"{'yes' if b['usable'] else 'no — ' + b.get('reason', '')} |")
    L += ["", "## Outcome across all genes", "",
          "| state | genes |", "|---|---:|"]
    for k, v in counts.items():
        L.append(f"| {k} | {v} |")
    L += ["", "## Operating characteristics, at the cut actually applied", "",
          "| control set | n | admitted | not admitted | unresolved | "
          "insufficient | admitted / decided |",
          "|---|---:|---:|---:|---:|---:|---:|"]
    for c in (pos, neg):
        s = c["by_state"]
        L.append(f"| {c['set']} | {c['n_in_set']} | {s['admitted']} | "
                 f"{s['not_admitted']} | "
                 f"{s['not_resolved_at_this_reagent_depth']} | "
                 f"{s['information_insufficient']} | "
                 f"{c['fraction_admitted_of_decided']} |")
    L += ["", "These are measured **at the threshold applied**, not at an "
          "optimum chosen afterwards (refusal 49), and the unresolved column "
          "is reported beside them rather than folded into either.", "",
          "## Still required before the estimand can be computed", ""]
    L += [f"- {x}" for x in
          out["still_required_before_the_estimand_can_be_computed"]]
    L.append("")
    with open(os.path.join(outdir, "ADMISSION.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")

    print(json.dumps({"artifact": outjson, "sha256_16": digest,
                      "counts": counts,
                      "positive_control_admitted_of_decided":
                          pos["fraction_admitted_of_decided"],
                      "negative_control_admitted_of_decided":
                          neg["fraction_admitted_of_decided"]}, indent=2))


if __name__ == "__main__":
    main()
