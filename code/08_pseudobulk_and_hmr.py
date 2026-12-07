#!/usr/bin/env python3
"""
Project 2, stage 08 - two pieces of work authorised by pre-registration records 7 and 8.

(a) PSEUDOBULK SENSITIVITY ANALYSIS, ruling 5 of session 8 and ruling 2 of
    session 7. The same acceptance criteria as Gate D3, with the per-cell MEDIAN
    estimator replaced by a pooled estimator, applied UNIFORMLY to all 25 genes.
    This is a declared sensitivity analysis. It is NOT a re-run of Gate D3 and
    cannot change its verdict, whatever it returns.

(b) THE MEASURED HALF-MAXIMAL RESIDUAL per gene, ruling 4 of session 8: the
    residual target expression at which the growth phenotype reaches half its
    maximum, interpolated inside each gene's own sgRNA series. Continuous, so it
    has variance where the three-state class had none.

    It is NOT called S*. The standing constraint forbids S* language before Gate
    X passes, and Gate X has not run. This is the measured half-maximal residual
    of a graded CRISPRi series in K562, which is what it is.

Usage:  python3 code/08_pseudobulk_and_hmr.py
"""
from __future__ import annotations
import csv, gzip, json, os, statistics, sys, datetime
from collections import defaultdict

MIN_SGRNA_PER_GENE = 4          # identical to Gate D3
MIN_RESIDUAL_SPAN = 0.40        # identical to Gate D3
MIN_CELLS_PER_SGRNA = 10        # identical to Gate D3
D3_BAR = 10                     # for reference only; this stage cannot pass it

def interp_half_max(recs):
    """Residual at which |gamma| = 0.5 * max|gamma| within one gene's series.

    Returns (hmr, note). Refuses rather than extrapolating.
    """
    pts = sorted(((r["residual"], r["gamma"]) for r in recs), key=lambda t: t[0])
    # A degenerate axis has no half-maximal point to find. CAD and COX11 collapse
    # to residual 0.000 on the median estimator (results/05_perturbseq_axis/
    # CAD_COX11_DIAGNOSIS.md), and interpolating across a zero-width series would
    # return 0.000 as if it were a measurement. Refuse instead.
    if max(r for r, _ in pts) == min(r for r, _ in pts):
        return None, "degenerate axis: the residual series has zero width"
    gmax = min(g for _, g in pts)                 # most negative gamma
    if gmax >= 0:
        return None, "no growth defect in the series"
    half = 0.5 * gmax
    # walk the series in increasing residual, find the first bracket of `half`
    for (r1, g1), (r2, g2) in zip(pts, pts[1:]):
        if (g1 <= half <= g2) or (g2 <= half <= g1):
            if g2 == g1:
                return round((r1 + r2) / 2, 4), "flat bracket, midpoint taken"
            f = (half - g1) / (g2 - g1)
            return round(r1 + f * (r2 - r1), 4), "interpolated"
    return None, ("series does not bracket half-maximal gamma "
                  f"(gamma range {min(g for _, g in pts):.3f} to "
                  f"{max(g for _, g in pts):.3f}, half-maximal {half:.3f})")

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    D = os.path.join(root, "results", "02_acquire", "jost2020_GSE132080")
    out = os.path.join(root, "results", "08_pseudobulk_and_hmr")
    os.makedirs(out, exist_ok=True)

    pheno = {}
    with gzip.open(os.path.join(D, "GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            pheno[r["sgRNA_name"]] = {"gene": r["gene"],
                                      "gamma_day10": float(r["gamma_day10"]),
                                      "gamma_day5": float(r["gamma_day5"])}
    goi = sorted({v["gene"] for v in pheno.values()})

    sym_rows = {}
    with gzip.open(os.path.join(D, "GSE132080_10X_genes.tsv.gz"), "rt") as fh:
        for i, line in enumerate(fh, start=1):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1] in goi:
                sym_rows.setdefault(p[1], []).append(i)
    row_to_sym = {i: s for s, idx in sym_rows.items() for i in idx}

    with gzip.open(os.path.join(D, "GSE132080_10X_barcodes.tsv.gz"), "rt") as fh:
        col_of = {b.strip(): j for j, b in enumerate(fh, start=1) if b.strip()}

    cell_sg, ctrl_cols = {}, set()
    with gzip.open(os.path.join(D, "GSE132080_cell_identities.csv.gz"), "rt") as fh:
        for r in csv.DictReader(fh):
            if r.get("good_coverage", "").strip().lower() != "true": continue
            try:
                if int(r.get("number_of_cells", "1")) != 1: continue
            except ValueError: continue
            col = col_of.get(r["cell_barcode"])
            if col is None: continue
            gi = r["guide_identity"]
            if gi.startswith("neg_ctrl"):
                ctrl_cols.add(col); continue
            for name in pheno:
                if gi.endswith(name):
                    cell_sg[col] = name; break
    print(f"cells: {len(cell_sg)} assigned, {len(ctrl_cols)} non-targeting controls")

    # ---- one streaming pass: per-cell totals and per-gene target counts ----
    keep = set(cell_sg) | ctrl_cols
    totals = defaultdict(int); target = defaultdict(int)
    print("streaming the matrix ...")
    with gzip.open(os.path.join(D, "GSE132080_10X_matrix.mtx.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("%"): continue
            break
        n = 0
        for line in fh:
            a = line.split()
            if len(a) != 3: continue
            c = int(a[1])
            if c not in keep: continue
            v = int(a[2]); totals[c] += v
            r = int(a[0])
            if r in row_to_sym: target[(r, c)] += v
            n += 1
    print(f"  {n:,} entries in kept cells")

    by_sg = defaultdict(list)
    for col, sg in cell_sg.items(): by_sg[sg].append(col)

    def pooled(sym, cols):
        """pseudobulk: summed target UMI / summed total UMI over the cell set."""
        rws = sym_rows.get(sym) or []
        tgt = sum(target.get((r, c), 0) for r in rws for c in cols)
        tot = sum(totals.get(c, 0) for c in cols)
        return (tgt / tot * 1e4) if tot else None

    ctrl_pooled = {s: pooled(s, sorted(ctrl_cols)) for s in sym_rows}

    rows_out, by_gene = [], defaultdict(list)
    for sg, cols in sorted(by_sg.items()):
        sym = pheno[sg]["gene"]
        cl = ctrl_pooled.get(sym)
        if not cl or len(cols) < MIN_CELLS_PER_SGRNA: continue
        tc = pooled(sym, cols)
        if tc is None: continue
        res = tc / cl
        rec = {"sgRNA": sg, "gene": sym, "n_cells": len(cols),
               "target_cpm_pooled": round(tc, 4), "control_cpm_pooled": round(cl, 4),
               "residual_fraction_pseudobulk": round(res, 4),
               "gamma_day10": pheno[sg]["gamma_day10"]}
        rows_out.append(rec); by_gene[sym].append(rec)

    per_gene, usable = {}, []
    for sym, recs in by_gene.items():
        r = [x["residual_fraction_pseudobulk"] for x in recs]
        span = (max(r) - min(r)) if len(r) > 1 else 0.0
        ok = len(recs) >= MIN_SGRNA_PER_GENE and span >= MIN_RESIDUAL_SPAN
        per_gene[sym] = {"n_sgRNA": len(recs), "residual_min": round(min(r), 4),
                         "residual_max": round(max(r), 4), "residual_span": round(span, 4),
                         "usable": ok}
        if ok: usable.append(sym)
    print(f"pseudobulk usable genes: {len(usable)} of {len(goi)} -> {sorted(usable)}")

    # ---- (b) measured half-maximal residual, on BOTH axes ------------------
    prim = defaultdict(list)
    with open(os.path.join(root, "results", "05_perturbseq_axis", "sgrna_axis.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            prim[r["gene"]].append({"residual": float(r["residual_fraction"]),
                                    "gamma": float(r["gamma_day10"])})
    psb = {s: [{"residual": x["residual_fraction_pseudobulk"], "gamma": x["gamma_day10"]}
               for x in recs] for s, recs in by_gene.items()}

    hmr = {}
    for sym in sorted(set(prim) | set(psb)):
        e = {}
        for label, src in (("median_primary", prim.get(sym)), ("pseudobulk", psb.get(sym))):
            if not src or len(src) < MIN_SGRNA_PER_GENE:
                e[label] = {"hmr": None, "note": "fewer than 4 sgRNAs on this axis"}
            else:
                v, note = interp_half_max(src)
                rr = [x["residual"] for x in src]
                e[label] = {"hmr": v, "note": note, "n_sgRNA": len(src),
                            "residual_span": round(max(rr) - min(rr), 4)}
                if max(rr) > 1.05:
                    e[label]["flag"] = (f"a residual of {max(rr):.3f} exceeds the control "
                                        "level; the knockdown axis is noisy for this gene")
        hmr[sym] = e
    derivable = [g for g, v in hmr.items() if v["median_primary"]["hmr"] is not None]
    print(f"half-maximal residual derivable on the primary axis: {len(derivable)} genes "
          f"-> {sorted(derivable)}")

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "authority": "pre-registration record 8 rulings 4 and 5; pre-registration record 7 ruling 2",
      "part_a_pseudobulk_sensitivity": {
        "status": "DECLARED SENSITIVITY ANALYSIS - NOT A GATE",
        "criteria_identical_to_D3": {"min_sgRNA_per_gene": MIN_SGRNA_PER_GENE,
          "min_residual_span": MIN_RESIDUAL_SPAN, "min_cells_per_sgRNA": MIN_CELLS_PER_SGRNA},
        "estimator": "pooled: summed target UMI / summed total UMI within each sgRNA's cells, "
                     "over the same quantity in non-targeting control cells",
        "n_usable_genes": len(usable), "usable_genes": sorted(usable),
        "per_gene": per_gene,
        "d3_bar_for_reference": D3_BAR,
        "effect_on_gate_D3": "NONE. Gate D3 is FAIL at 8 of 25 on the median estimator and "
                             "stays FAIL. See results/04_gate_d/D3_OVERRIDE.json."},
      "part_b_measured_half_maximal_residual": {
        "definition": "residual target expression at which |gamma| reaches half its maximum "
                      "within the gene's own sgRNA series, by linear interpolation; no "
                      "extrapolation, and a series that does not bracket the level is refused",
        "NOT_called": "S*. Gate X has not passed; the standing constraint forbids the term.",
        "n_derivable_primary_axis": len(derivable),
        "per_gene": hmr}}
    json.dump(rep, open(os.path.join(out, "PSEUDOBULK_AND_HMR.json"), "w"), indent=2)
    with open(os.path.join(out, "pseudobulk_axis.tsv"), "w", newline="") as fh:
        if rows_out:
            w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(sorted(rows_out, key=lambda r: (r["gene"], r["residual_fraction_pseudobulk"])))
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
