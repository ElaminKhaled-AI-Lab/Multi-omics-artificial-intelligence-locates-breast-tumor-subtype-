#!/usr/bin/env python3
"""
Project 2, stage 05 - the Perturb-seq knockdown axis (GSE132080).

Builds the ONE configuration pre-registration record 6 accepted:

    x-axis  per-cell expression of the TARGETED gene, from the 10X matrix
            -> a sequencing measurement
    y-axis  gamma, from the pooled growth screen read counts
            -> a different assay entirely

Refused configuration, for the record: any phenotype derived from the same
single-cell matrix as the knockdown axis. Different genes, same sequencing run,
same sampling noise.

Residual expression is normalised to NON-TARGETING CONTROL cells, never to the
strongest sgRNA - normalising to the strongest reagent is how the G7 circularity
entered.

Acceptance criteria, fixed by pre-registration record 6 before this ran:
  - a gene is usable if >= 4 sgRNAs have both a residual expression and a gamma,
    and those sgRNAs span >= 40 % of residual-expression range
  - the dataset passes if >= 10 of the 25 genes are usable

Usage:  python3 code/05_perturbseq_axis.py
"""
from __future__ import annotations
import csv, gzip, json, os, statistics, sys, datetime
from collections import defaultdict

MIN_SGRNA_PER_GENE = 4
MIN_RESIDUAL_SPAN = 0.40
MIN_USABLE_GENES = 10
MIN_CELLS_PER_SGRNA = 10

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    D = os.path.join(root, "results", "02_acquire", "jost2020_GSE132080")
    out = os.path.join(root, "results", "05_perturbseq_axis")
    os.makedirs(out, exist_ok=True)

    # ---- phenotype table: sgRNA -> gene, gamma -------------------
    pheno = {}
    with gzip.open(os.path.join(D, "GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            pheno[r["sgRNA_name"]] = {"gene": r["gene"],
                                      "gamma_day10": float(r["gamma_day10"]),
                                      "gamma_day5": float(r["gamma_day5"])}
    genes_of_interest = sorted({v["gene"] for v in pheno.values()})
    print(f"phenotype table: {len(pheno)} sgRNAs, {len(genes_of_interest)} genes")

    # ---- gene and barcode indices --------------------------------
    sym_rows = {}
    with gzip.open(os.path.join(D, "GSE132080_10X_genes.tsv.gz"), "rt") as fh:
        for i, line in enumerate(fh, start=1):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1] in genes_of_interest:
                sym_rows.setdefault(p[1], []).append(i)
    row_to_sym = {i: s for s, idx in sym_rows.items() for i in idx}
    print(f"target gene rows located: {len(row_to_sym)} rows for {len(sym_rows)} symbols")
    missing_sym = [g for g in genes_of_interest if g not in sym_rows]
    if missing_sym:
        print(f"  symbols absent from the 10X gene list: {missing_sym}")

    with gzip.open(os.path.join(D, "GSE132080_10X_barcodes.tsv.gz"), "rt") as fh:
        barcodes = [l.strip() for l in fh if l.strip()]
    col_of = {b: j for j, b in enumerate(barcodes, start=1)}

    # ---- cell -> sgRNA, singlets with good coverage only ---------
    cell_sg, ctrl_cols = {}, set()
    n_ident = n_kept = 0
    with gzip.open(os.path.join(D, "GSE132080_cell_identities.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            n_ident += 1
            if r.get("good_coverage", "").strip().lower() != "true":
                continue
            try:
                if int(r.get("number_of_cells", "1")) != 1:
                    continue
            except ValueError:
                continue
            col = col_of.get(r["cell_barcode"])
            if col is None:
                continue
            gi = r["guide_identity"]
            n_kept += 1
            if gi.startswith("neg_ctrl"):
                ctrl_cols.add(col); continue
            # guide_identity is "GENE_<sgRNA_name>"; recover the sgRNA name
            sg = None
            for name in pheno:
                if gi.endswith(name):
                    sg = name; break
            if sg:
                cell_sg[col] = sg
    print(f"cell identities: {n_ident} rows, {n_kept} singlets with good coverage")
    print(f"  assigned to a phenotyped sgRNA: {len(cell_sg)} cells")
    print(f"  non-targeting control cells: {len(ctrl_cols)}")

    # ---- one streaming pass over the matrix ----------------------
    keep_cols = set(cell_sg) | ctrl_cols
    totals = defaultdict(int)             # per-cell total UMI, all genes
    target = defaultdict(int)             # (row, col) -> count, target rows only
    print("streaming the matrix (112M entries) ...")
    with gzip.open(os.path.join(D, "GSE132080_10X_matrix.mtx.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("%"):
                continue
            break                          # dimension line consumed
        n = 0
        for line in fh:
            a = line.split()
            if len(a) != 3:
                continue
            c = int(a[1])
            if c not in keep_cols:
                continue
            v = int(a[2])
            totals[c] += v
            r = int(a[0])
            if r in row_to_sym:
                target[(r, c)] += v
            n += 1
            if n % 20_000_000 == 0:
                print(f"  {n:,} entries in kept cells")
    print(f"  done; {n:,} entries in kept cells, {len(totals)} cells with counts")

    def cpm(row, col):
        t = totals.get(col, 0)
        return (target.get((row, col), 0) / t * 1e4) if t else None

    # ---- per-sgRNA residual target expression --------------------
    ctrl_level = {}
    for sym, rows in sym_rows.items():
        vals = []
        for col in ctrl_cols:
            v = sum((cpm(r, col) or 0) for r in rows)
            vals.append(v)
        ctrl_level[sym] = statistics.median(vals) if vals else None

    by_sg = defaultdict(list)
    for col, sg in cell_sg.items():
        by_sg[sg].append(col)

    rows_out, by_gene = [], defaultdict(list)
    for sg, cols in sorted(by_sg.items()):
        sym = pheno[sg]["gene"]
        rws = sym_rows.get(sym)
        if not rws or ctrl_level.get(sym) in (None, 0):
            continue
        vals = [sum((cpm(r, c) or 0) for r in rws) for c in cols]
        if len(vals) < MIN_CELLS_PER_SGRNA:
            continue
        med = statistics.median(vals)
        residual = med / ctrl_level[sym]
        rec = {"sgRNA": sg, "gene": sym, "n_cells": len(cols),
               "target_cpm_median": round(med, 4),
               "control_cpm_median": round(ctrl_level[sym], 4),
               "residual_fraction": round(residual, 4),
               "knockdown_fraction": round(1 - residual, 4),
               "gamma_day10": pheno[sg]["gamma_day10"],
               "gamma_day5": pheno[sg]["gamma_day5"]}
        rows_out.append(rec); by_gene[sym].append(rec)

    # ---- pre-registration record criteria ----------------------------------------
    per_gene = {}
    for sym, recs in by_gene.items():
        res = [r["residual_fraction"] for r in recs]
        span = (max(res) - min(res)) if len(res) > 1 else 0.0
        usable = len(recs) >= MIN_SGRNA_PER_GENE and span >= MIN_RESIDUAL_SPAN
        per_gene[sym] = {"n_sgRNA": len(recs), "residual_min": round(min(res), 4),
                         "residual_max": round(max(res), 4), "residual_span": round(span, 4),
                         "usable": usable}
    usable_genes = sorted(g for g, d in per_gene.items() if d["usable"])

    rep = {
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "source": "GSE132080 (Jost et al. 2020, DOI 10.1038/s41587-019-0387-5)",
        "configuration": "x = per-cell expression of the targeted gene (10X); "
                         "y = gamma from the pooled growth screen. Two different assays.",
        "normalisation": "residual = median target CPM in sgRNA cells / median in "
                         "non-targeting control cells",
        "criteria": {"min_sgRNA_per_gene": MIN_SGRNA_PER_GENE,
                     "min_residual_span": MIN_RESIDUAL_SPAN,
                     "min_usable_genes": MIN_USABLE_GENES,
                     "min_cells_per_sgRNA": MIN_CELLS_PER_SGRNA,
                     "fixed_by": "pre-registration record 6, before this run"},
        "cells": {"singlets_good_coverage": n_kept, "assigned_to_phenotyped_sgRNA": len(cell_sg),
                  "non_targeting_controls": len(ctrl_cols)},
        "sgRNA_with_axis": len(rows_out),
        "genes_with_any_sgRNA": len(per_gene),
        "per_gene": per_gene,
        "usable_genes": usable_genes,
        "n_usable_genes": len(usable_genes),
        "verdict": "PASS" if len(usable_genes) >= MIN_USABLE_GENES else "FAIL",
    }
    json.dump(rep, open(os.path.join(out, "perturbseq_axis.json"), "w"), indent=2)
    if rows_out:
        with open(os.path.join(out, "sgrna_axis.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(sorted(rows_out, key=lambda r: (r["gene"], r["residual_fraction"])))

    print(f"\nsgRNAs with a knockdown axis: {len(rows_out)}")
    print(f"genes usable under pre-registration record criteria: {len(usable_genes)} of {len(per_gene)}")
    print("VERDICT:", rep["verdict"])
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
