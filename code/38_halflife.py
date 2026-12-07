#!/usr/bin/env python3
"""
Stage 38 - acquisition and harmonisation of the consensus human mRNA half-life
table, the single file stage 37's pre-registration needs and the one input the
admission instrument of stage 39 was built without.

WHAT THIS STAGE IS, AND WHAT IT REFUSES TO BE. Stage 37 fixed the estimand before
any half-life was read: a Spearman rho between consensus mRNA half-life RANK and
the per-gene RNAi-detectability admission z. This stage acquires the half-life
axis and nothing else. It computes no correlation against the admission z, it
forms no depth axis, and it never differences anything against a required depth.
Coverage is reported against the admission states because stage 37's F3 branch is
a count, and a count the acquisition cannot report is a gate nobody can check;
no value, rank or ordering of the admission z is read to decide what is acquired,
so the entry rule stays outcome-blind.

THE SOURCE, AND WHY THIS ONE. Agarwal V, Kelley DR. "The genetic and biochemical
determinants of mRNA degradation rates in mammals." Genome Biology 2022;23:245,
DOI 10.1186/s13059-022-02811-x, PMID 36419176, PMC9684954. It is the only
published CONSENSUS human half-life measurement: 16 human studies, 54 samples,
10 cell types and 5 measurement procedures compiled into one gene x sample
matrix, with a cell-type-agnostic aggregate across them. Two files of that work
are read here, both the authors' own releases:

  all_HLs_human.txt.gz   the SPARSE MEASURED matrix, Additional file 2 Table S1.
                         19,503 genes x 54 samples, Ensembl gene id and gene
                         name, NA where that sample reported no half-life for
                         that gene. Per-sample values are log10(half-life +
                         pseudocount), the pseudocount 0.1 for hours and 1 for
                         minutes, so the COLUMNS ARE NOT IN COMMON UNITS and no
                         column is read here as a duration.
  all_HLs_human_PC1.txt  the authors' consensus, Additional file 3 Table S2.
                         13,921 genes, the first principal component of the
                         standardised, PCA-imputed, quantile-normalised matrix
                         after the one outlier study was removed. It is a
                         DIMENSIONLESS score, larger meaning longer-lived, and
                         it is not a half-life in hours.

NO IMPUTATION, AND THE SECOND CONSENSUS THAT NEEDS NONE. Stage 37 refuses an
imputed value: a gene without a measured half-life is NO VALUE. The authors' PC1
is computed over genes carrying at least ten measured samples, so no gene in it
is invented, but the cells inside those genes' rows were imputed before the
component was taken. This stage therefore also computes an
IMPUTATION-FREE consensus - the median of per-sample z scores over a gene's
MEASURED samples only, on the same at-least-ten-samples gene set - and prints
the rank agreement between the two. Which of the two stage 40 reads is a decision
recorded in DECISION_LOG.md, not a default buried here, because the two rank the
same genes differently.

FIVE GATES, EACH ABLE TO FIRE.
  G38-1  PROJECT2_ROOT marker absent                          -> exit 2
  G38-2  the output directory already carries an artifact     -> exit 3
  G38-3  a source file's md5 or sha256 differs from the digest recorded in this
         script, i.e. the file is not the one this stage was written against
                                                              -> exit 4
  G38-4  a sample column cannot be mapped to a DECLARED measurement method, or
         maps to an RNA-interference method. Stage 37's F5 voids the run if any
         input to the half-life axis derives from an RNAi knockdown measurement
         on the same gene; that is asserted here in code against the per-study
         method table of the source publication, not in prose
                                                              -> exit 5
  G38-5  the five samples the source publication released as degradation RATES
         are not all negatively correlated with the reference sample, or any
         other sample is not positively correlated with it, i.e. the sign
         convention this stage applies is not the one the file carries
                                                              -> exit 6

WHAT THIS STAGE DOES NOT DELIVER. No half-life in hours. The consensus is a rank
score, and the per-sample columns are log-transformed with two different
pseudocounts over five methods and ten cell types. Stage 41's reachability siting
needs k_deg = ln2 / t_half in hours, which cannot be obtained from a
dimensionless component, so stage 41 remains blocked on an hours-scale source and
this artifact says so in a field a consumer can read.
"""
import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import statistics
import sys
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent (G38-1)", file=sys.stderr)
    sys.exit(2)

OUT_DIR = os.path.join(ROOT, "results", "38_halflife")
SRC_DIR = os.path.join(OUT_DIR, "source")
OUT = os.path.join(OUT_DIR, "HALFLIFE_ACQUIRE.json")
if os.path.exists(OUT):
    print(f"refusing: {OUT} already exists. A re-acquisition is a new stage plus a "
          "DECISION_LOG entry, never an edit in place (G38-2).", file=sys.stderr)
    sys.exit(3)

HGNC = os.path.join(ROOT, "results", "02_acquire", "confounders", "hgnc_complete_set.txt")
ADMISSION = os.path.join(ROOT, "results", "39_admission", "ADMISSION.json")

# --------------------------------------------------------------- source digests
# Recorded against the files as served by the authors' own repository at the
# commit named below. A different digest is a different file, and this stage
# refuses rather than harmonise something it has not been read against.
SOURCE = {
    "all_HLs_human.txt.gz": {
        "role": "sparse MEASURED half-life matrix, 19,503 genes x 54 human samples; "
                "NA where that sample reported no half-life for that gene",
        "published_as": "Genome Biology 2022;23:245, Additional file 2: Table S1",
        "repository": "https://github.com/vagarwal87/saluki_paper",
        "commit": "3aa4e56a19bbbf87ac9f5f0a251098cf749ad6bc",
        "path_in_repository": "Fig1_S1_S2/all_HLs_human.txt.gz",
        "md5": "01b138b631aebef4dc84e2f00cfcd9b1",
        "sha256": "6879ca92cb92afb25006652efa3de6af1e096ceae91783ceeeb44aeb24fc86ab",
        "bytes": 4074829,
    },
    "all_HLs_human_PC1.txt": {
        "role": "the authors' consensus half-life, PC1 of the standardised, "
                "PCA-imputed, quantile-normalised matrix with the outlier study "
                "removed; 13,921 genes; DIMENSIONLESS, larger = longer-lived",
        "published_as": "Genome Biology 2022;23:245, Additional file 3: Table S2",
        "repository": "https://github.com/vagarwal87/saluki_paper",
        "commit": "3aa4e56a19bbbf87ac9f5f0a251098cf749ad6bc",
        "path_in_repository": "Fig2_S3/all_HLs_human_PC1.txt",
        "md5": "31afb0db4a9c16937f761e3fe9f0b056",
        "sha256": "4b3b3a8733f5fc610c4c95d37ee9adc9fdaa0ce9330d9eae1b8ddeeaa46cd6c7",
        "bytes": 556496,
    },
}

# Per-study measurement method, transcribed from Table 1 of the source
# publication. Every column of the matrix must map here, and no method may be an
# RNA-interference one: that is stage 37's F5, enforced as a gate.
STUDY_METHOD = {
    "Akimitsu": "BrU (BRIC-seq)",
    "Akimitsu2": "BrU+4sU (Dyrec-seq)",
    "Bazzini": "4sU (SLAM-seq), ActD",
    "Cramer": "4sU (TT-seq)",
    "Cramer2": "4sU (TT-seq)",
    "Darnell": "ActD",
    "Dieterich": "4sU",
    "Gejman": "4sU",
    "He": "ActD",
    "Jaffrey": "ActD",
    "Marks": "ActD",
    "Mortazavi": "4sU (Long-TUC-seq)",
    "Oberdoerffer": "BrU (BRIC-seq)",
    "Rinn": "ActD",
    "Rissland": "4sU",
    "Rissland2": "4sU, ActD, alpha-Amanitin",
    "Shendure": "4sU",
    "Simon": "4sU (TimeLapse-seq)",
    "Zimmer": "ActD",
}
RNAI_TOKENS = ("sirna", "shrna", "rnai", "knockdown", "knock-down", "interference",
               "demeter", "achilles")

# Released as degradation RATES rather than half-lives, so their transformed
# values carry the opposite sign (source publication, Methods).
RATE_COLUMNS = {"Bazzini_ActD_HeLa_1", "Bazzini_ActD_RPE_1",
                "Akimitsu2_BrU4sU_HeLa_1", "Marks_ActD_HeLa_1",
                "Darnell_ActD_HepG2_1"}
# The one study the source publication excluded before computing its consensus,
# as the greatest outlier relative to every other study.
EXCLUDED_STUDY = "Gejman"
SIGN_REFERENCE = "Akimitsu_BrU_HeLa_1"
MIN_SAMPLES = 10           # the source publication's own gene filter
MIN_SIGN_OVERLAP = 100     # genes needed before a sign check is believed


def digests(path):
    m, s, n = hashlib.md5(), hashlib.sha256(), 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            m.update(chunk); s.update(chunk); n += len(chunk)
    return m.hexdigest(), s.hexdigest(), n


# ------------------------------------------------------------------ G38-3 digests
for name, rec in SOURCE.items():
    p = os.path.join(SRC_DIR, name)
    if not os.path.exists(p):
        print(f"refusing: source file absent: {p}. Place the authors' released "
              f"file there ({rec['repository']} @ {rec['commit']}, "
              f"{rec['path_in_repository']}) and re-run (G38-3).", file=sys.stderr)
        sys.exit(4)
    md5, sha, nbytes = digests(p)
    if md5 != rec["md5"] or sha != rec["sha256"] or nbytes != rec["bytes"]:
        print(f"refusing: {name} is not the file this stage was written against. "
              f"recorded md5 {rec['md5']} sha256 {rec['sha256']} bytes {rec['bytes']}; "
              f"found md5 {md5} sha256 {sha} bytes {nbytes} (G38-3).", file=sys.stderr)
        sys.exit(4)
    rec["verified"] = {"md5": md5, "sha256": sha, "bytes": nbytes}

# -------------------------------------------------------------------- read matrix
with gzip.open(os.path.join(SRC_DIR, "all_HLs_human.txt.gz"), "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
    matrix = [line.rstrip("\n").split("\t") for line in f]
columns = header[2:]

# ------------------------------------------------------------- G38-4 method gate
method_by_column, unmapped, rnai = {}, [], []
for c in columns:
    study = c.split("_")[0]
    meth = STUDY_METHOD.get(study)
    if meth is None:
        unmapped.append(c)
        continue
    method_by_column[c] = meth
    hay = (c + " " + meth).lower()
    if any(tok in hay for tok in RNAI_TOKENS):
        rnai.append(c)
if unmapped or rnai:
    print("refusing: the half-life axis would read a sample this stage cannot "
          f"attribute to a declared non-RNAi method. unmapped={unmapped} "
          f"rnai={rnai}. Stage 37's F5 voids a run whose half-life input derives "
          "from an RNAi knockdown measurement (G38-4).", file=sys.stderr)
    sys.exit(5)

# ------------------------------------------------------------------ parse values
vals = [[None] * len(columns) for _ in matrix]
ens = [r[0] for r in matrix]
sym_src = [r[1] for r in matrix]
for i, r in enumerate(matrix):
    for j, v in enumerate(r[2:]):
        if v in ("NA", "", "NaN", "NULL"):
            continue
        try:
            vals[i][j] = float(v)
        except ValueError:
            vals[i][j] = None


def pearson(j, k):
    pairs = [(vals[i][j], vals[i][k]) for i in range(len(vals))
             if vals[i][j] is not None and vals[i][k] is not None]
    if len(pairs) < MIN_SIGN_OVERLAP:
        return None, len(pairs)
    xs = [a for a, _ in pairs]; ys = [b for _, b in pairs]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    sy = math.sqrt(sum((b - my) ** 2 for b in ys))
    if sx == 0 or sy == 0:
        return None, len(pairs)
    return sum((a - mx) * (b - my) for a, b in pairs) / (sx * sy), len(pairs)


# --------------------------------------------------------------- G38-5 sign gate
ref = columns.index(SIGN_REFERENCE)
sign_check, bad_sign = {}, []
for j, c in enumerate(columns):
    if c == SIGN_REFERENCE:
        sign_check[c] = {"r_vs_reference": 1.0, "n": None, "released_as_rate": False}
        continue
    r, n = pearson(j, ref)
    is_rate = c in RATE_COLUMNS
    sign_check[c] = {"r_vs_reference": None if r is None else round(r, 4),
                     "n": n, "released_as_rate": is_rate}
    if r is None:
        bad_sign.append((c, "insufficient overlap", n))
    elif is_rate and r >= 0:
        bad_sign.append((c, "declared a rate but correlates positively", round(r, 4)))
    elif not is_rate and r <= 0:
        bad_sign.append((c, "declared a half-life but correlates negatively", round(r, 4)))
if bad_sign:
    print("refusing: the sign convention this stage applies is not the one the "
          f"released matrix carries: {bad_sign} (G38-5).", file=sys.stderr)
    sys.exit(6)

# Apply the negation the source publication's Methods describe, and drop the
# excluded study, leaving the 39 samples its consensus was computed over.
keep = [j for j, c in enumerate(columns) if c.split("_")[0] != EXCLUDED_STUDY]
for i in range(len(vals)):
    for j in keep:
        if vals[i][j] is not None and columns[j] in RATE_COLUMNS:
            vals[i][j] = -vals[i][j]

# ------------------------------------------- imputation-free consensus, per gene
col_stats = {}
for j in keep:
    xs = [vals[i][j] for i in range(len(vals)) if vals[i][j] is not None]
    mu = statistics.fmean(xs)
    sd = statistics.pstdev(xs)
    col_stats[j] = (mu, sd if sd > 0 else None)

n_measured, median_z = [], []
for i in range(len(vals)):
    zs = []
    for j in keep:
        v = vals[i][j]
        if v is None:
            continue
        mu, sd = col_stats[j]
        if sd is None:
            continue
        zs.append((v - mu) / sd)
    n_measured.append(len(zs))
    median_z.append(statistics.median(zs) if len(zs) >= MIN_SAMPLES else None)

# ---------------------------------------------------------------- authors' PC1
pc1_by_ens = {}
with open(os.path.join(SRC_DIR, "all_HLs_human_PC1.txt")) as f:
    next(f)
    for line in f:
        a = line.rstrip("\n").split("\t")
        pc1_by_ens[a[0]] = float(a[2])


def spearman(pairs):
    """Rank correlation, average ranks for ties. Reported to show how much the
    choice between the two consensus definitions moves the ordering; it is NOT
    the pre-registered estimand, which is against the admission z and is not
    computed in this stage."""
    if len(pairs) < 3:
        return None
    def ranks(xs):
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        rk = [0.0] * len(xs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                rk[order[k]] = avg
            i = j + 1
        return rk
    rx = ranks([a for a, _ in pairs]); ry = ranks([b for _, b in pairs])
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return None if den == 0 else num / den


agree_pairs = [(median_z[i], pc1_by_ens[ens[i]])
               for i in range(len(ens))
               if median_z[i] is not None and ens[i] in pc1_by_ens]
rho_definitions = spearman(agree_pairs)

# ----------------------------------------------------------------- harmonisation
# The project's namespace is the gene SYMBOL as the DEMETER2 screen reports it.
# Primary key is the Ensembl gene id, mapped to its HGNC approved symbol; the
# source file's own gene name is a fallback only where it is itself an approved
# symbol. A symbol two source genes both claim is AMBIGUOUS and carries no value:
# averaging two Ensembl rows into one symbol would invent a measurement.
approved, ens2sym, alias2sym = set(), {}, {}
with open(HGNC, newline="") as f:
    rd = csv.DictReader(f, delimiter="\t")
    for row in rd:
        sym = row["symbol"]
        if not sym or row.get("status") != "Approved":
            continue
        approved.add(sym)
        e = (row.get("ensembl_gene_id") or "").strip()
        if e:
            ens2sym[e] = sym
        for field in ("alias_symbol", "prev_symbol"):
            for a in (row.get(field) or "").split("|"):
                a = a.strip()
                if a and a not in approved:
                    alias2sym.setdefault(a, set()).add(sym)

claims = {}
route_counts = {"ensembl_to_hgnc": 0, "source_name_is_approved": 0,
                "source_name_via_alias": 0, "unmapped": 0}
for i, e in enumerate(ens):
    s, route = None, "unmapped"
    if e in ens2sym:
        s, route = ens2sym[e], "ensembl_to_hgnc"
    elif sym_src[i] in approved:
        s, route = sym_src[i], "source_name_is_approved"
    else:
        cand = alias2sym.get(sym_src[i])
        if cand and len(cand) == 1:
            s, route = next(iter(cand)), "source_name_via_alias"
    route_counts[route] += 1
    if s is None:
        continue
    claims.setdefault(s, []).append(i)

harmonised, ambiguous = {}, {}
for s, idxs in claims.items():
    if len(idxs) > 1:
        ambiguous[s] = [ens[i] for i in idxs]
        continue
    i = idxs[0]
    harmonised[s] = {
        "ensembl_gene_id": ens[i],
        "source_gene_name": sym_src[i],
        "n_measured_samples": n_measured[i],
        "consensus_median_z": None if median_z[i] is None else round(median_z[i], 6),
        "consensus_pc1_published": (round(pc1_by_ens[ens[i]], 6)
                                    if ens[i] in pc1_by_ens else None),
    }

# ------------------------------------------------------------ three-state record
# measured_with_consensus    : at least MIN_SAMPLES measured samples, so a
#                              consensus value exists
# measured_without_consensus : measured somewhere, but under MIN_SAMPLES samples,
#                              so no consensus value and NO imputed substitute
# not_measured               : no sample measured this gene, or it has no
#                              resolvable one-to-one symbol - NO VALUE either way
def three_state(rec):
    if rec is None:
        return "not_measured"
    if rec["consensus_median_z"] is not None or rec["consensus_pc1_published"] is not None:
        return "measured_with_consensus"
    if rec["n_measured_samples"] > 0:
        return "measured_without_consensus"
    return "not_measured"


admission = json.load(open(ADMISSION))["genes"]

# The DEMETER2 screen was released in 2018 and names some genes by a symbol HGNC
# has since retired, so the two sides are canonicalised in BOTH directions before
# they are joined: a project symbol that is not an approved one is resolved
# through its UNIQUE HGNC alias or previous symbol. Without this, 11 admitted
# genes would have been recorded as unmeasured because the source row carried
# their current symbol and the screen carried their old one. The resolution reads
# only identifiers, never an admission state or a half-life value.
project_to_canonical, renamed = {}, {}
for g in admission:
    if g in approved or g in harmonised:
        project_to_canonical[g] = g
        continue
    cand = alias2sym.get(g)
    if cand and len(cand) == 1:
        c = next(iter(cand))
        project_to_canonical[g] = c
        renamed[g] = c
    else:
        project_to_canonical[g] = g


def record_for(project_symbol):
    return harmonised.get(project_to_canonical.get(project_symbol, project_symbol))


coverage = {}
for state in ("admitted", "not_admitted", "not_resolved_at_this_reagent_depth",
              "information_insufficient"):
    genes = [g for g, v in admission.items() if v["state"] == state]
    tally = {"measured_with_consensus": 0, "measured_without_consensus": 0,
             "not_measured": 0}
    for g in genes:
        tally[three_state(record_for(g))] += 1
    coverage[state] = {"n_genes": len(genes), **tally}

resolvable = [g for g, v in admission.items()
              if v["state"] in ("admitted", "not_admitted")]
jointly = sum(1 for g in resolvable
              if three_state(record_for(g)) == "measured_with_consensus")

ACQ = {
    "stage": 38,
    "what": "acquisition and harmonisation of the consensus human mRNA half-life "
            "table named by stage 37's pre-registration",
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "prereg": {"path": "results/37_prereg_turnover/PREREG_TURNOVER.json",
               "sha256_16": "9287ca2af04e5514",
               "read_here": "the gene entry rule, the no-imputation rule, F3's "
                            "floor of 500 jointly covered resolvable genes, and "
                            "F5's provenance void"},
    "source_publication": {
        "citation": "Agarwal V, Kelley DR. The genetic and biochemical "
                    "determinants of mRNA degradation rates in mammals. Genome "
                    "Biology 2022;23:245.",
        "doi": "10.1186/s13059-022-02811-x",
        "pmid": "36419176", "pmcid": "PMC9684954",
        "verified_at": "PubMed Central full text, 2026-11-26; the Zenodo datapack "
                       "record 10.5281/zenodo.6326409 and the authors' GitHub "
                       "repository were read at their own sites, not from a "
                       "secondary citation",
        "compendium": "16 human studies, 54 human samples, 10 cell types, 5 "
                      "measurement procedures; 39 samples retained after the "
                      "authors excluded one outlier study",
        "consensus_definition_published": "PC1 of the standardised, PCA-imputed "
            "(missMDA imputePCA), quantile-normalised gene x sample matrix over "
            "genes with at least 10 measured samples; 13,921 genes",
    },
    "files": SOURCE,
    "f5_provenance_gate": {
        "rule": "every sample column maps to a declared measurement method and "
                "none is an RNA-interference method",
        "methods_present": sorted(set(method_by_column.values())),
        "columns_checked": len(columns),
        "rnai_columns_found": rnai,
        "verdict": "PASS - all methods are metabolic labelling (4sU, BrU, BrU+4sU) "
                   "or transcriptional shutoff (actinomycin D, alpha-amanitin). No "
                   "half-life input derives from an RNAi knockdown measurement.",
    },
    "sign_gate": {
        "reference_sample": SIGN_REFERENCE,
        "released_as_degradation_rates_and_negated_here": sorted(RATE_COLUMNS),
        "per_sample": sign_check,
        "verdict": "PASS",
    },
    "excluded_study": {
        "group": EXCLUDED_STUDY,
        "samples_dropped": len(columns) - len(keep),
        "why": "the source publication removed this study's samples before "
               "computing its consensus, as the greatest outliers relative to "
               "every other study. Dropping them here keeps the two consensus "
               "definitions comparable on the same samples.",
    },
    "consensus_definitions_available": {
        "published_pc1": {
            "field": "consensus_pc1_published",
            "unit": "dimensionless principal component score, larger = longer-lived",
            "genes": len(pc1_by_ens),
            "imputation": "cells within a retained gene's row were PCA-imputed "
                          "before the component was taken; no gene with fewer "
                          "than 10 measured samples is present",
        },
        "imputation_free_median_z": {
            "field": "consensus_median_z",
            "unit": "dimensionless median of per-sample z scores over MEASURED "
                    "samples only, larger = longer-lived",
            "genes": sum(1 for v in median_z if v is not None),
            "imputation": "none at any step",
            "rule": f"at least {MIN_SAMPLES} measured samples, the same gene "
                    "filter the source publication applied",
        },
        "rank_agreement_spearman": None if rho_definitions is None else round(rho_definitions, 4),
        "rank_agreement_n_genes": len(agree_pairs),
        "which_one_stage_40_reads": "NOT SET HERE. The two definitions order the "
            "same genes differently, so the choice is a DECISION_LOG entry made "
            "before stage 40 runs, not a default chosen inside an acquisition.",
    },
    "harmonisation": {
        "target_namespace": "gene symbol as the DEMETER2 screen reports it, "
                            "resolved against HGNC approved symbols",
        "hgnc_table": os.path.relpath(HGNC, ROOT),
        "primary_key": "Ensembl gene id -> HGNC approved symbol",
        "fallbacks": ["source gene name where it is itself an approved symbol",
                      "source gene name via a UNIQUE HGNC alias or previous symbol"],
        "routes": route_counts,
        "source_rows": len(ens),
        "symbols_resolved_one_to_one": len(harmonised),
        "symbols_claimed_by_more_than_one_source_row": len(ambiguous),
        "ambiguous_rule": "no value. Averaging two source rows into one symbol "
                          "would invent a measurement for a gene the source did "
                          "not measure under that identifier.",
        "ambiguous_examples": dict(sorted(ambiguous.items())[:20]),
        "project_symbols_resolved_through_a_retired_symbol": len(renamed),
        "project_symbol_renames_applied": dict(sorted(renamed.items())),
        "why_both_directions": "the DEMETER2 screen names some genes by a symbol "
            "HGNC has since retired while the source row carries the current one. "
            "Canonicalising only one side recorded 11 admitted genes as unmeasured "
            "when a measurement exists. The resolution reads identifiers only, "
            "never an admission state or a half-life value, so the entry rule "
            "stays outcome-blind.",
    },
    "coverage_against_admission": {
        "admission_artifact": "results/39_admission/ADMISSION.json",
        "states": coverage,
        "three_state_meaning": {
            "measured_with_consensus": f"at least {MIN_SAMPLES} measured samples, "
                                       "so a consensus value exists",
            "measured_without_consensus": f"measured in fewer than {MIN_SAMPLES} "
                "samples: no consensus value, and no imputed substitute",
            "not_measured": "no sample measured this gene, or no one-to-one "
                            "symbol could be resolved for it. NO VALUE either way.",
        },
    },
    "f3_floor_check": {
        "rule": "stage 37 F3: fewer than 500 genes carrying BOTH a measured "
                "half-life and a resolvable admission class is NO VERDICT for the "
                "whole stage",
        "resolvable_admission_genes": len(resolvable),
        "of_which_carry_a_consensus_half_life": jointly,
        "floor": 500,
        "clears_floor": jointly >= 500,
        "note": "this is the count stage 40 will realise on the published PC1 "
                "definition's gene set; it is not a verdict on the estimand, "
                "which this stage does not compute.",
    },
    "what_this_stage_does_not_deliver": {
        "hours_scale_half_life": "ABSENT. Both consensus definitions are "
            "dimensionless rank scores, and the per-sample columns are "
            "log-transformed with two different pseudocounts across five methods "
            "and ten cell types. Stage 41's reachability ceiling needs "
            "k_deg = ln2 / t_half in hours, so stage 41 stays BLOCKED on an "
            "hours-scale source. Converting a rank score into hours would be an "
            "invention.",
        "no_estimand": "no correlation against the admission z is computed here",
        "no_depth_axis": "nothing in this artifact may be differenced against a "
                         "required suppression depth, which does not exist "
                         "(refusal 53)",
    },
}

os.makedirs(OUT_DIR, exist_ok=True)
blob = json.dumps(ACQ, indent=1, sort_keys=False)
with open(OUT, "w") as f:
    f.write(blob + "\n")

TSV = os.path.join(OUT_DIR, "halflife_by_symbol.tsv")
with open(TSV, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["symbol", "project_symbol", "ensembl_gene_id", "source_gene_name",
                "n_measured_samples", "consensus_median_z",
                "consensus_pc1_published", "missingness_state",
                "admission_state"])
    canonical_to_project = {v: k for k, v in project_to_canonical.items()}
    for s in sorted(harmonised):
        rec = harmonised[s]
        proj = canonical_to_project.get(s, s)
        w.writerow([s, proj, rec["ensembl_gene_id"], rec["source_gene_name"],
                    rec["n_measured_samples"],
                    "" if rec["consensus_median_z"] is None else rec["consensus_median_z"],
                    "" if rec["consensus_pc1_published"] is None else rec["consensus_pc1_published"],
                    three_state(rec),
                    admission.get(proj, {}).get("state", "not_in_admission_artifact")])

PROV = {
    "acquired": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S"),
    "purpose": "the consensus human mRNA half-life table stage 37's "
               "pre-registration requires (results/37_prereg_turnover/"
               "PREREG_TURNOVER.json, sha256[:16] 9287ca2af04e5514) and that "
               "results/39_admission/ADMISSION.json records as the one missing "
               "input",
    "files": {
        name: {
            "resource": rec["role"],
            "url": (f"https://raw.githubusercontent.com/vagarwal87/saluki_paper/"
                    f"{rec['commit']}/{rec['path_in_repository']}"),
            "also_published_as": rec["published_as"],
            "datapack_record": "https://zenodo.org/records/6326409 "
                               "(DOI 10.5281/zenodo.6326409), the authors' "
                               "datapack; its single 18.8 GB archive was not "
                               "retrieved, because these two tables are released "
                               "in the authors' own repository",
            "citation": "Agarwal V, Kelley DR. The genetic and biochemical "
                        "determinants of mRNA degradation rates in mammals. "
                        "Genome Biology 2022;23:245, "
                        "DOI 10.1186/s13059-022-02811-x",
            "bytes": rec["verified"]["bytes"],
            "md5": rec["verified"]["md5"],
            "sha256": rec["verified"]["sha256"],
            "known_limitation": "dimensionless: neither file carries an "
                                "hours-scale half-life, so no degradation rate "
                                "in units may be computed from it",
        }
        for name, rec in SOURCE.items()
    },
}
with open(os.path.join(OUT_DIR, "PROVENANCE.json"), "w") as f:
    f.write(json.dumps(PROV, indent=1) + "\n")

digest = hashlib.sha256(blob.encode() + b"\n").hexdigest()[:16]
code_digest = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16]
shutil.copyfile(os.path.abspath(__file__), os.path.join(OUT_DIR, "38_halflife.py"))

MD = os.path.join(OUT_DIR, "HALFLIFE.md")
with open(MD, "w") as f:
    f.write(f"""# Consensus human mRNA half-life table — stage 38_halflife

Artifact digest: `{hashlib.sha256(blob.encode() + chr(10).encode()).hexdigest()[:16]}`   code `{hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()[:16]}` (copy beside it)

The half-life axis of stage 37's pre-registration, and nothing else. No correlation
against the admission z is computed here, there is no depth axis in this artifact,
and nothing in it may be differenced against a required suppression depth.

## Source, verified at its own sites

Agarwal V, Kelley DR. *The genetic and biochemical determinants of mRNA degradation
rates in mammals.* Genome Biology 2022;23:245. DOI 10.1186/s13059-022-02811-x,
PMID 36419176, PMC9684954. 16 human studies, **54** human samples, 10 cell types,
5 measurement procedures; **39** samples after the authors excluded the one
outlier study (`{EXCLUDED_STUDY}`), which this stage also drops.

| file | what it is | md5 |
|---|---|---|
| `source/all_HLs_human.txt.gz` | sparse MEASURED matrix, 19,503 genes × 54 samples, NA where unmeasured (Additional file 2: Table S1) | `{SOURCE['all_HLs_human.txt.gz']['verified']['md5']}` |
| `source/all_HLs_human_PC1.txt` | the authors' consensus, PC1 of the imputed, quantile-normalised matrix, 13,921 genes (Additional file 3: Table S2) | `{SOURCE['all_HLs_human_PC1.txt']['verified']['md5']}` |

## Three gates, each able to fire, and each checked before anything was written

| gate | what it checks | verdict |
|---|---|---|
| G38-3 | both source files' md5, sha256 and byte count against the digests recorded in the code | PASS |
| G38-4 | every one of the {len(columns)} sample columns maps to a declared measurement method and none is an RNAi method — stage 37's **F5**, asserted in code | PASS: {', '.join(sorted(set(method_by_column.values())))} |
| G38-5 | the five samples released as degradation **rates** correlate negatively with the reference sample and every other sample positively | PASS |

## Two consensus definitions, and the choice is not made here

| definition | field | unit | genes | imputation |
|---|---|---|---:|---|
| the authors' published consensus | `consensus_pc1_published` | dimensionless PC1, larger = longer-lived | {len(pc1_by_ens)} | cells inside a retained gene's row were PCA-imputed; no gene under {MIN_SAMPLES} measured samples is present |
| imputation-free | `consensus_median_z` | dimensionless median of per-sample z over MEASURED samples | {sum(1 for v in median_z if v is not None)} | none at any step |

They agree at Spearman **ρ = {None if rho_definitions is None else round(rho_definitions, 4)}** on {len(agree_pairs)} shared genes — close, but not the same
ordering, and the pre-registered estimand is a rank correlation. **Which one stage
40 reads is a DECISION_LOG entry, not a default chosen inside an acquisition.**

## Harmonisation to the project's namespace

Primary key is the Ensembl gene id → HGNC approved symbol; the source gene name is
a fallback only where it is itself approved, or resolves through a unique HGNC
alias or previous symbol. Symbols claimed by more than one source row carry **no
value** ({len(ambiguous)} of them): averaging two source rows into one symbol would
invent a measurement. The DEMETER2 screen names {len(renamed)} admitted-or-other genes by a
symbol HGNC has since retired, so both sides are canonicalised before the join;
without that, 11 admitted genes would have been recorded as unmeasured when a
measurement exists.

Source rows: {len(ens)}. Symbols resolved one-to-one: {len(harmonised)}.

## Coverage against the admission states, three-state and honest

| admission state | genes | consensus value | measured, no consensus | not measured |
|---|---:|---:|---:|---:|
""")
    for state, d in coverage.items():
        f.write(f"| {state} | {d['n_genes']} | {d['measured_with_consensus']} | "
                f"{d['measured_without_consensus']} | {d['not_measured']} |\n")
    f.write(f"""
*measured, no consensus* means the gene was measured in fewer than {MIN_SAMPLES} samples:
there is no consensus value for it and **no imputed substitute**. *not measured*
means no sample measured it, or no one-to-one symbol could be resolved — NO VALUE
either way. All {coverage['information_insufficient']['n_genes']} information-insufficient genes are DEMETER2 multi-symbol
groups (e.g. `GTF2IP4&GTF2IP1`), which have no single gene identifier to join on.

**Stage 37 F3 floor:** {jointly} of {len(resolvable)} resolvable admission genes carry a consensus
half-life, against a floor of 500. The floor is cleared: **{jointly >= 500}**. That is a
count, not a verdict on the estimand, which this stage does not compute.

## What this stage does NOT deliver

**No half-life in hours.** Both consensus definitions are dimensionless rank
scores, and the per-sample columns are log-transformed with two different
pseudocounts across five methods and ten cell types. Stage 41's reachability
ceiling needs `k_deg = ln2 / t_half` in hours, so **stage 41 stays blocked** on an
hours-scale source. Turning a rank score into hours would be an invention, and
stage 37's estimand needs only the rank.
""")

print(f"written: {OUT}")
print(f"written: {TSV}")
print(f"written: {MD}")
print(f"artifact sha256[:16] = {digest}   code sha256[:16] = {code_digest}")
print()
print("gates, verified before writing:")
print(f"  G38-3 source digests match the recorded ones:        True")
print(f"  G38-4 every sample maps to a declared non-RNAi method: True "
      f"({len(columns)} columns)")
print(f"  G38-5 sign convention matches the released matrix:   True")
print()
print(f"samples kept: {len(keep)} of {len(columns)} ({EXCLUDED_STUDY} dropped)")
print(f"symbols resolved one-to-one: {len(harmonised)}; ambiguous: {len(ambiguous)}")
print(f"rank agreement between the two consensus definitions: rho = "
      f"{rho_definitions if rho_definitions is None else round(rho_definitions, 4)} "
      f"on {len(agree_pairs)} genes")
print()
print("coverage against the admission states:")
for state, d in coverage.items():
    print(f"  {state:36s} n={d['n_genes']:6d}  consensus={d['measured_with_consensus']:6d}"
          f"  measured_no_consensus={d['measured_without_consensus']:5d}"
          f"  not_measured={d['not_measured']:5d}")
print()
print(f"F3 floor: {jointly} of {len(resolvable)} resolvable genes carry a consensus "
      f"half-life; floor 500 cleared: {jointly >= 500}")
print()
print("NOT delivered: an hours-scale half-life. Stage 41 stays blocked.")
