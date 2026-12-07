#!/usr/bin/env python3
"""
Project 2, stage 02 - S* PILOT on the 25 genes of GSE132080.

A pilot, not a result. Fits the measured dose-response of growth phenotype
(gamma) against knockdown strength (relative_activity) for each gene, and reads
off the knockdown fraction at which half the maximal growth defect appears.
That quantity is the suppression requirement S*.

OUTCOME, 2026-11-21: this stage REFUSES to emit S*. Before fitting anything it
tests whether the knockdown axis is independent of the phenotype axis, and the
test fails: in this file `relative_activity` is exactly `gamma` divided by the
perfect-match sgRNA's `gamma`, agreeing to 5e-10 across all 128 sgRNAs. Plotting
gamma against relative_activity therefore plots a quantity against itself, and
the half-maximal crossing lands at 0.500 for every gene by arithmetic rather
than by biology. The axis is the normalised phenotype, not a measurement of
knockdown.

A real dose-response needs knockdown measured independently of phenotype, which
means the per-cell mRNA levels in the Perturb-seq expression matrix
(GSE132080_10X_matrix.mtx.gz, 336 MB) or the paper's own qPCR/FACS measurements -
not this table.

Other limits, which would have applied anyway:
  - about five points per gene, so any curve is interpolated, not modelled;
  - no replicate-level uncertainty in this file, so no confidence intervals;
  - all 25 genes are pan-essential, so this is stratum A only;
  - K562 cells; no breast line represented.

Usage:  python3 code/02_s_star_pilot.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
from collections import defaultdict

HALF = 0.5  # fraction of maximal defect defining the requirement

def s_star(points: list[tuple[float, float]]) -> tuple[float | None, str]:
    """points = [(relative_activity, gamma)]. Returns the activity at which
    |gamma| first reaches HALF of its maximal magnitude, by linear
    interpolation between bracketing points."""
    pts = sorted((a, g) for a, g in points if a is not None and g is not None)
    if len(pts) < 3:
        return None, "fewer than three usable points"
    gmax = min(g for _, g in pts)          # growth defects are negative
    if gmax >= -0.05:
        return None, f"no appreciable defect at full knockdown (min gamma {gmax:.3f})"
    target = HALF * gmax
    prev = None
    for a, g in pts:                        # activity ascending, gamma descending
        if g <= target:
            if prev is None:
                return a, "crossed at the lowest available activity; value is an upper bound"
            a0, g0 = prev
            if g == g0:
                return a, "flat bracket"
            frac = (target - g0) / (g - g0)
            return a0 + frac * (a - a0), "interpolated"
        prev = (a, g)
    return None, "never reached half-maximal defect within the measured range"

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    src = os.path.join(root, "results", "02_acquire", "jost2020_GSE132080",
                       "GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz")
    if not os.path.exists(src):
        sys.exit(f"missing input: {src}\nRun the G7 acquisition first.")
    out = os.path.join(root, "results", "02_s_star_pilot")

    # ---- independence guard: is the knockdown axis independent of phenotype?
    raw = list(csv.DictReader(gzip.open(src, "rt")))
    devs = []
    per_gene = defaultdict(list)
    for r in raw:
        per_gene[r["gene"]].append(r)
    for g, rs in per_gene.items():
        pm = [r for r in rs if abs(float(r["relative_activity_day10"]) - 1.0) < 1e-9]
        if not pm:
            continue
        gmax = float(pm[0]["gamma_day10"])
        if gmax == 0:
            continue
        for r in rs:
            devs.append(abs(float(r["gamma_day10"]) / gmax
                            - float(r["relative_activity_day10"])))
    guard = {
        "test": "is relative_activity independent of gamma?",
        "comparison": "relative_activity vs gamma / gamma(perfect-match sgRNA)",
        "n_sgRNA": len(devs),
        "max_abs_deviation": max(devs) if devs else None,
        "mean_abs_deviation": (sum(devs) / len(devs)) if devs else None,
        "independent": bool(devs and max(devs) > 1e-4),
    }
    if not guard["independent"]:
        guard["verdict"] = "FAIL - the axes are the same quantity"
        guard["consequence"] = (
            "S* cannot be estimated from this file. relative_activity is the "
            "phenotype normalised to the perfect-match guide, so a half-maximal "
            "crossing is fixed at 0.500 by construction. An independent knockdown "
            "measurement is required: the Perturb-seq expression matrix, or the "
            "paper's qPCR/FACS data.")
        os.makedirs(out, exist_ok=True)
        json.dump(guard, open(os.path.join(out, "INDEPENDENCE_GUARD.json"), "w"), indent=2)
        print("INDEPENDENCE GUARD: FAIL")
        print(f"  compared {guard['n_sgRNA']} sgRNAs")
        print(f"  max |gamma/gamma_pm - relative_activity| = {guard['max_abs_deviation']:.2e}")
        print("  " + guard["consequence"])
        print("written:", os.path.join(out, "INDEPENDENCE_GUARD.json"))
        return 0

    by_gene = defaultdict(lambda: {"d5": [], "d10": []})
    with gzip.open(src, "rt") as fh:
        for r in csv.DictReader(fh):
            g = r["gene"]
            for day, ga, ra in (("d5", "gamma_day5", "relative_activity_day5"),
                                ("d10", "gamma_day10", "relative_activity_day10")):
                try:
                    by_gene[g][day].append((float(r[ra]), float(r[ga])))
                except (ValueError, KeyError):
                    pass

    rows = []
    for gene in sorted(by_gene):
        s5, n5 = s_star(by_gene[gene]["d5"])
        s10, n10 = s_star(by_gene[gene]["d10"])
        both = [v for v in (s5, s10) if v is not None]
        rows.append({
            "gene": gene,
            "n_sgRNA": len(by_gene[gene]["d5"]),
            "max_defect_day10": min((g for _, g in by_gene[gene]["d10"]), default=None),
            "s_star_day5": s5, "note_day5": n5,
            "s_star_day10": s10, "note_day10": n10,
            "s_star_range": (round(max(both) - min(both), 4) if len(both) == 2 else None),
        })

    usable = [r for r in rows if r["s_star_day10"] is not None]
    vals = sorted(r["s_star_day10"] for r in usable)
    summary = {
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "source": "GSE132080 sgRNA phenotypes (Jost et al. 2020, DOI 10.1038/s41587-019-0387-5)",
        "definition": "S* = knockdown strength (relative_activity) at which half the "
                      "maximal growth defect appears, by linear interpolation",
        "genes_total": len(rows),
        "genes_with_an_estimate_day10": len(usable),
        "genes_without": [r["gene"] for r in rows if r["s_star_day10"] is None],
        "s_star_day10_min": vals[0] if vals else None,
        "s_star_day10_median": vals[len(vals) // 2] if vals else None,
        "s_star_day10_max": vals[-1] if vals else None,
        "day5_vs_day10_max_discrepancy": max((r["s_star_range"] for r in rows
                                              if r["s_star_range"] is not None), default=None),
        "limits": [
            "about five points per gene; the curve is interpolated, not modelled",
            "no replicate-level uncertainty in this file, so no confidence intervals",
            "all genes are pan-essential: this describes stratum A only",
            "K562 cells; no breast line is represented",
        ],
    }
    with open(os.path.join(out, "s_star_pilot.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    json.dump(summary, open(os.path.join(out, "s_star_pilot.json"), "w"), indent=2)

    print(f"{'gene':10s} {'n':>2s} {'maxdefect':>10s} {'S*(d10)':>8s} {'S*(d5)':>8s}  note")
    for r in rows:
        f = lambda v: f"{v:8.3f}" if isinstance(v, float) else f"{'-':>8s}"
        print(f"{r['gene']:10s} {r['n_sgRNA']:2d} {r['max_defect_day10']:10.3f} "
              f"{f(r['s_star_day10'])} {f(r['s_star_day5'])}  {r['note_day10']}")
    print(f"\nestimable: {len(usable)} of {len(rows)} genes")
    if vals:
        print(f"S* (day 10) min {vals[0]:.3f} | median {summary['s_star_day10_median']:.3f} | max {vals[-1]:.3f}")
        print(f"largest day5-vs-day10 discrepancy: {summary['day5_vs_day10_max_discrepancy']}")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
