#!/usr/bin/env python3
"""
Project 2, stage 80 - PREPARE the external three-layer cohort (METABRIC).

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md, written before this ran.
Authorised by preregistration/record-34.md.

WHY THIS STAGE EXISTS. Manuscript v7.0's first limitation says a three-layer
restriction "is the most that could be validated and it was not run here". This
stage runs its preparation: it parses the only genuinely external breast cohort
on the read-only store, joins its three layers, and caches them as arrays.

THE STORE IS READ-ONLY TO THIS PROJECT. Every path under
/path/to/archive/ is opened for reading and nothing else. No
file there is written, moved or renamed.

WHAT THIS STAGE DOES NOT ESTABLISH. That three layers validate a six-layer
result - refusal 63 is binding. That this platform is comparable to Xena
gene-level TCGA data; it is a different assay (Illumina microarray log2
intensity against RNA-seq-derived gene level), a different copy-number
representation (discrete -2..2 against ploidy-adjusted log2) and a 173-gene
targeted mutation panel against a 15,144-gene matrix. Every one of those
differences works against reproducing an effect, which is why a reproduction
here is informative and a failure to reproduce is ambiguous.

Usage:  python3 code/80_metabric_prepare.py
"""
from __future__ import annotations

import csv
import datetime
import hashlib
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()

STORE = "/path/to/archive/raw/cbio_brca_metabric"
OUT = os.path.join(ROOT, "results", "80_metabric_external")
CACHE = os.path.join(OUT, "cache")

# The five classes the TCGA endpoint carries. METABRIC's claudin-low and NC
# calls are outside that set; they are EXCLUDED and COUNTED, never folded in.
FIVE = ["Basal", "Her2", "LumA", "LumB", "Normal"]

# A somatic mutation counts as present only for these consequences. The panel
# is targeted, so a silent call carries no information this stage can use and a
# germline-filtered panel's synonymous calls are noise.
CODING = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
    "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site",
    "Nonstop_Mutation", "Translation_Start_Site", "Splice_Region",
}


def sha16_of(path, cap=None):
    """sha256 prefix of a file, optionally of its first `cap` bytes only."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        if cap is None:
            for chunk in iter(lambda: fh.read(1 << 22), b""):
                h.update(chunk)
        else:
            h.update(fh.read(cap))
    return h.hexdigest()[:16]


def read_matrix(path, label):
    """Parse a cBioPortal gene-by-sample matrix.

    Returns (genes, samples, X) with X shaped (n_samples, n_genes), float32,
    non-finite where the source cell was empty or unparseable. A duplicated
    Hugo symbol keeps its FIRST row and the duplicates are counted: collapsing
    duplicates by a summary would invent a value the source does not carry.
    """
    genes, rows, dup = [], [], 0
    seen = set()
    with open(path, "r", errors="replace") as fh:
        hd = fh.readline().rstrip("\n").split("\t")
        samples = hd[2:]
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            g = f[0].strip()
            if not g:
                continue
            if g in seen:
                dup += 1
                continue
            seen.add(g)
            vals = np.empty(len(samples), dtype=np.float32)
            body = f[2:]
            for i in range(len(samples)):
                v = body[i] if i < len(body) else ""
                if v == "" or v == "NA":
                    vals[i] = np.nan
                else:
                    try:
                        vals[i] = float(v)
                    except ValueError:
                        vals[i] = np.nan
            genes.append(g)
            rows.append(vals)
    X = np.vstack(rows).T if rows else np.zeros((len(samples), 0), np.float32)
    print("  %-12s %5d genes x %5d samples, %d duplicate symbols dropped"
          % (label, len(genes), len(samples), dup), flush=True)
    return genes, samples, X, dup


def main() -> int:
    if os.path.exists(os.path.join(OUT, "METABRIC_PREPARE.json")):
        print("refusing: %s already holds an artifact; a correction is a new run"
              % OUT, file=sys.stderr)
        return 3
    os.makedirs(CACHE, exist_ok=True)

    f_expr = os.path.join(STORE, "data_mrna_illumina_microarray.txt")
    f_cna = os.path.join(STORE, "data_cna.txt")
    f_mut = os.path.join(STORE, "data_mutations.txt")
    f_pat = os.path.join(STORE, "data_clinical_patient.txt")
    for p in (f_expr, f_cna, f_mut, f_pat):
        if not os.path.exists(p):
            print("refusing: absent source %s" % p, file=sys.stderr)
            return 2

    # ---------------------------------------------------------- clinical
    # cBioPortal clinical files carry four comment/metadata lines, then the
    # column-name line, then the rows. The column-name line is located by
    # looking for PATIENT_ID rather than by counting lines.
    hdr_i, hdr = None, None
    lines = open(f_pat, "r", errors="replace").read().split("\n")
    for i, ln in enumerate(lines[:10]):
        f = ln.split("\t")
        if f and f[0].strip() == "PATIENT_ID":
            hdr_i, hdr = i, [c.strip() for c in f]
            break
    if hdr is None:
        print("refusing: no PATIENT_ID header line in the clinical file",
              file=sys.stderr)
        return 3
    need = ["PATIENT_ID", "CLAUDIN_SUBTYPE", "OS_MONTHS", "OS_STATUS",
            "RFS_MONTHS", "RFS_STATUS", "AGE_AT_DIAGNOSIS", "ER_IHC",
            "HER2_SNP6"]
    for c in need:
        if c not in hdr:
            print("refusing: clinical column %s absent" % c, file=sys.stderr)
            return 3
    ix = {c: hdr.index(c) for c in need}
    clin = {}
    subtype_counts = {}
    for ln in lines[hdr_i + 1:]:
        f = ln.split("\t")
        if len(f) <= max(ix.values()):
            continue
        pid = f[ix["PATIENT_ID"]].strip()
        if not pid:
            continue
        sub = f[ix["CLAUDIN_SUBTYPE"]].strip()
        subtype_counts[sub or "(empty)"] = subtype_counts.get(sub or "(empty)", 0) + 1
        clin[pid] = {c: f[ix[c]].strip() for c in need}

    # ------------------------------------------------------------ layers
    g_e, s_e, Xe, dup_e = read_matrix(f_expr, "expression")
    g_c, s_c, Xc, dup_c = read_matrix(f_cna, "copy number")

    # mutations: binary gene-by-patient over the sequenced samples
    mut_rows = open(f_mut, "r", errors="replace")
    first = mut_rows.readline()
    seq_samples = []
    if first.startswith("#Sequenced_Samples:"):
        seq_samples = first.split(":", 1)[1].split()
        mhdr = [c.strip() for c in mut_rows.readline().rstrip("\n").split("\t")]
    else:
        mhdr = [c.strip() for c in first.rstrip("\n").split("\t")]
    if "Hugo_Symbol" not in mhdr or "Tumor_Sample_Barcode" not in mhdr:
        print("refusing: mutation header lacks Hugo_Symbol/Tumor_Sample_Barcode",
              file=sys.stderr)
        return 3
    gi = mhdr.index("Hugo_Symbol")
    bi = mhdr.index("Tumor_Sample_Barcode")
    vi = mhdr.index("Variant_Classification")
    events, panel_genes, n_rows, n_noncoding = {}, set(), 0, 0
    for ln in mut_rows:
        f = ln.rstrip("\n").split("\t")
        if len(f) <= max(gi, bi, vi):
            continue
        n_rows += 1
        g = f[gi].strip()
        panel_genes.add(g)
        if f[vi].strip() not in CODING:
            n_noncoding += 1
            continue
        events.setdefault(f[bi].strip(), set()).add(g)
    mut_rows.close()
    g_m = sorted(panel_genes)
    print("  %-12s %5d panel genes, %d rows, %d non-coding rows dropped, "
          "%d samples with at least one coding event"
          % ("mutation", len(g_m), n_rows, n_noncoding, len(events)), flush=True)

    # -------------------------------------------------------------- join
    # The analysis set is whatever the join returns. It is not chosen.
    ei = {s: i for i, s in enumerate(s_e)}
    ci = {s: i for i, s in enumerate(s_c)}
    seq_set = set(seq_samples) if seq_samples else set(events)
    cohort = [p for p in s_e
              if p in ci
              and p in clin
              and clin[p]["CLAUDIN_SUBTYPE"] in FIVE
              and p in seq_set]
    cohort.sort()
    n = len(cohort)
    if n < 100:
        print("refusing: the three-layer join returned %d patients, which is "
              "too few to carry any arm here" % n, file=sys.stderr)
        return 3

    # attrition, stated as a chain so no step is hidden
    in_expr = set(s_e)
    attrition = [
        {"step": "patients in the expression matrix", "n": len(in_expr)},
        {"step": "and in the copy-number matrix",
         "n": len(in_expr & set(s_c))},
        {"step": "and carrying a clinical record",
         "n": len(in_expr & set(s_c) & set(clin))},
        {"step": "and a subtype call inside the five TCGA classes",
         "n": len([p for p in in_expr & set(s_c) & set(clin)
                   if clin[p]["CLAUDIN_SUBTYPE"] in FIVE])},
        {"step": "and sequenced for the mutation panel", "n": n},
    ]

    Xe_c = np.asarray(Xe[[ei[p] for p in cohort], :], dtype=np.float32)
    Xc_c = np.asarray(Xc[[ci[p] for p in cohort], :], dtype=np.float32)
    Xm_c = np.zeros((n, len(g_m)), dtype=np.float32)
    gm_ix = {g: j for j, g in enumerate(g_m)}
    for i, p in enumerate(cohort):
        for g in events.get(p, ()):
            Xm_c[i, gm_ix[g]] = 1.0

    y = np.array([FIVE.index(clin[p]["CLAUDIN_SUBTYPE"]) for p in cohort],
                 dtype=np.int16)
    cls_counts = {c: int((y == k).sum()) for k, c in enumerate(FIVE)}

    # survival, parsed but NOT analysed here; stage 80c uses it
    def num(s):
        try:
            return float(s)
        except (TypeError, ValueError):
            return float("nan")

    os_m = np.array([num(clin[p]["OS_MONTHS"]) for p in cohort], np.float32)
    os_e = np.array([1.0 if clin[p]["OS_STATUS"].startswith("1")
                     else 0.0 for p in cohort], np.float32)
    rfs_m = np.array([num(clin[p]["RFS_MONTHS"]) for p in cohort], np.float32)
    rfs_e = np.array([1.0 if clin[p]["RFS_STATUS"].startswith("1")
                      else 0.0 for p in cohort], np.float32)
    age = np.array([num(clin[p]["AGE_AT_DIAGNOSIS"]) for p in cohort], np.float32)

    np.save(os.path.join(CACHE, "expression.npy"), Xe_c)
    np.save(os.path.join(CACHE, "cnv.npy"), Xc_c)
    np.save(os.path.join(CACHE, "mutation.npy"), Xm_c)
    np.save(os.path.join(CACHE, "y5.npy"), y)
    np.save(os.path.join(CACHE, "os_months.npy"), os_m)
    np.save(os.path.join(CACHE, "os_event.npy"), os_e)
    np.save(os.path.join(CACHE, "rfs_months.npy"), rfs_m)
    np.save(os.path.join(CACHE, "rfs_event.npy"), rfs_e)
    np.save(os.path.join(CACHE, "age.npy"), age)
    for nm, lst in [("cohort", cohort), ("expression_genes", g_e),
                    ("cnv_genes", g_c), ("mutation_genes", g_m)]:
        with open(os.path.join(CACHE, nm + ".txt"), "w") as fh:
            fh.write("\n".join(lst) + "\n")

    nonfinite = {k: int((~np.isfinite(v)).sum())
                 for k, v in [("expression", Xe_c), ("cnv", Xc_c),
                              ("mutation", Xm_c)]}

    rep = {
        "stage": 80,
        "title": "preparation of the external three-layer cohort (METABRIC)",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/80_metabric_prepare.py",
        "code_sha256_16": CODE_SHA[:16],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "spec_sha256_16": sha16_of(os.path.join(
                ROOT, "docs", "STAGES_80_86_PREREG_2026-12-01.md")),
            "preregistration": "preregistration/record-34.md",
            "written_before_this_stage_ran": True,
        },
        "source": {
            "directory": STORE,
            "treated_as": "read-only; every operation here is a read",
            "files": {
                os.path.basename(p): {
                    "bytes": os.path.getsize(p),
                    "sha256_16_of_first_64MiB": sha16_of(p, 64 << 20),
                } for p in (f_expr, f_cna, f_mut, f_pat)
            },
            "why_a_prefix_digest_for_the_large_files": (
                "the expression matrix is 689 MB and the copy-number matrix "
                "106 MB; a prefix digest identifies the file for provenance "
                "without a full read on every rerun, and the full digest of "
                "the two small files is the whole file"),
        },
        "endpoint": {
            "field": "CLAUDIN_SUBTYPE",
            "classes_used": FIVE,
            "why_these_five": "the TCGA endpoint this is compared against "
                              "carries exactly these five classes, so the two "
                              "endpoints have the same cardinality",
            "classes_excluded_and_counted": {
                k: v for k, v in subtype_counts.items() if k not in FIVE},
            "class_counts_in_the_analysis_set": cls_counts,
            "the_label_is_itself_expression_derived": True,
            "so_the_circularity_of_the_TCGA_endpoint_reproduces_here": True,
        },
        "attrition": attrition,
        "analysis_set": {
            "n": n,
            "digest": hashlib.sha256(
                "\n".join(cohort).encode()).hexdigest()[:16],
            "zero_TCGA_identifiers": not any(p.startswith("TCGA") for p in cohort),
        },
        "layers": {
            "expression": {"n_columns": len(g_e), "duplicate_symbols_dropped": dup_e,
                           "assay": "Illumina HT-12 microarray, log2 intensity"},
            "cnv": {"n_columns": len(g_c), "duplicate_symbols_dropped": dup_c,
                    "assay": "Affymetrix SNP 6.0, discrete -2..2 gene-level call"},
            "mutation": {"n_columns": len(g_m),
                         "assay": "targeted panel, binary coding-event indicator",
                         "coding_consequences_counted": sorted(CODING),
                         "non_coding_rows_dropped": n_noncoding,
                         "n_samples_declared_sequenced": len(seq_samples)},
        },
        "non_finite_cells_after_join": nonfinite,
        "survival_fields_parsed_not_analysed_here": {
            "os_events": int(np.nansum(os_e)),
            "rfs_events": int(np.nansum(rfs_e)),
            "n_with_finite_os_months": int(np.isfinite(os_m).sum()),
            "n_with_finite_rfs_months": int(np.isfinite(rfs_m).sum()),
        },
        "what_this_stage_does_NOT_establish": [
            "that a three-layer external cohort validates the six-layer "
            "result; pre-registration refusal 63 forbids that wording anywhere",
            "that this platform is comparable to the TCGA layers: microarray "
            "intensity against RNA-seq gene level, a discrete copy-number "
            "call against a ploidy-adjusted log2 value, and a targeted panel "
            "against a 15,144-gene matrix",
            "that the endpoint here is non-circular; CLAUDIN_SUBTYPE is "
            "expression-derived in the same way the TCGA label is",
            "anything at all about accuracy; this stage fits no model",
        ],
    }
    with open(os.path.join(OUT, "METABRIC_PREPARE.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("stage 80 prepared n=%d patients, three layers "
          "(%d + %d + %d columns)" % (n, len(g_e), len(g_c), len(g_m)))
    print("  class counts: %s" % cls_counts)
    print("  excluded subtype calls: %s"
          % {k: v for k, v in subtype_counts.items()
             if k not in FIVE and k != "CLAUDIN_SUBTYPE"})
    return 0


if __name__ == "__main__":
    sys.exit(main())
