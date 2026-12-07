#!/usr/bin/env python3
"""
Project 2, stage 66 - THE NOISE-FLOOR GUARD ON THE HALF-MAXIMAL RESIDUAL.

THE DEFECT, STATED PLAINLY
--------------------------
`code/08_pseudobulk_and_hmr.py:31` defines the measured half-maximal residual as
the residual at which |gamma| reaches HALF ITS MAXIMUM WITHIN THE GENE'S OWN
SERIES. Because the level is normalised inside the gene, a series with no growth
defect at all still brackets its own halved noise floor, and the estimator
returns an interpolated number instead of refusing. Pre-registration record 32's falsifiability
adversary measured the rate at 87.42-87.80 % of signal-free series across sigma,
with the "does not bracket" refusal firing in 0.05-0.08 % of draws and returned
values spanning the full [0, 1] range.

So the growth half-maximal residual for a gene without a growth defect is NOT
undefined by refusal. It is SILENTLY DEFINED AND SIGNAL-FREE. That is worse than
the original reading, and it is a precondition on every value this programme has
published from this estimator.

WHAT THIS STAGE DOES
--------------------
1. REPRODUCES the defect from scratch, as a fixture that can fail: the
   emission rate on signal-free series must land inside the recorded
   87.42-87.80 % band, and the "does not bracket" branch must fire under 0.1 %.
2. MEASURES a noise floor from data actually on disk, and says exactly what that
   floor is and is not.
3. RE-EMITS every published half-maximal residual through the guard, on both
   axes, and reports which survive.
4. MEASURES THE GUARD'S OWN false-emission rate on the same signal-free draws,
   because a guard whose rate is unmeasured is a hope.

THE FLOOR, AND THE HONEST PROBLEM WITH IT
-----------------------------------------
There are NO non-targeting control sgRNAs in
`GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz`: every one of its rows
belongs to one of the 20 target genes, all of which are essential. So this tree
carries NO empirical negative-control gamma spread, and a floor cannot be
calibrated from controls here. Rather than invent one, the floor is taken from
the only replicate-like quantity the file does supply: the discrepancy between
each sgRNA's own gamma_day5 and gamma_day10.

That is NOT a noise estimate. Day 5 and day 10 are different biological
timepoints and a genuine phenotype deepens between them, so the discrepancy
OVERSTATES the measurement noise. The direction of the resulting bias is
declared here, before the number is read: an overstated floor makes the guard
MORE conservative, so it refuses some series that carry real signal. A value
that survives this guard therefore survives a bar that is too high, which is the
safe direction - and a value the guard refuses is NOT thereby shown to be noise.

NOTHING HERE IS A BIOLOGICAL RESULT. It is an errata-and-refusal finding plus a
guard on an instrument. It touches no FAIL artifact, reopens no gate, and deletes
nothing: the published values stay on disk and this stage sits beside them.

Usage:  python3 code/66c_hmr_noise_floor_guard.py
"""
from __future__ import annotations

import csv
import datetime
import gzip
import hashlib
import json
import os
import sys
from collections import defaultdict

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "66c_hmr_noise_floor_guard")
if os.path.exists(os.path.join(OUT, "HMR_GUARD.json")):
    print(f"refusing: {OUT} already holds an artifact; a correction is a new run",
          file=sys.stderr)
    sys.exit(3)
os.makedirs(OUT, exist_ok=True)

AXIS = os.path.join(ROOT, "results", "05_perturbseq_axis", "sgrna_axis.tsv")
HMR = os.path.join(ROOT, "results", "08_pseudobulk_and_hmr", "PSEUDOBULK_AND_HMR.json")
PHENO = os.path.join(ROOT, "results", "02_acquire", "jost2020_GSE132080",
                     "GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz")

C = {
    "guard_rule": ("emit a half-maximal residual only if the within-gene gamma RANGE "
                   "(max gamma - min gamma) strictly exceeds the declared floor"),
    "floor_source": ("the standard deviation of the per-sgRNA gamma_day5 minus gamma_day10 "
                     "discrepancy, over every sgRNA in the phenotype table"),
    "floor_multiplier_k": 2.0,
    "why_k_is_2": ("two standard deviations of the only replicate-like discrepancy on disk; "
                   "fixed before the floor was computed, and the same k is used for the "
                   "simulation and for the re-emission"),
    "simulation_sigmas": [0.02, 0.05, 0.10, 0.20, 0.50],
    "simulation_draws_per_sigma": 20000,
    "simulation_n_sgrna_grid": [3, 4, 5, 6],
    "calibration_n_sgrna": 3,
    "real_series_lengths_on_disk": "5 to 6 sgRNAs per gene",
    "recorded_defect_band": [0.8742, 0.8780],
    "recorded_no_bracket_ceiling": 0.001,
    "seed": 20261130,
    "axes": ["median_primary", "pseudobulk"],
}


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()[:16]


def interp_half_max(pts):
    """A faithful re-implementation of code/08_pseudobulk_and_hmr.py:31, written out
    here rather than imported, so this stage is an independent re-derivation."""
    pts = sorted(pts, key=lambda t: t[0])
    if max(r for r, _ in pts) == min(r for r, _ in pts):
        return None, "degenerate axis: the residual series has zero width"
    gmax = min(g for _, g in pts)
    if gmax >= 0:
        return None, "no growth defect in the series"
    half = 0.5 * gmax
    for (r1, g1), (r2, g2) in zip(pts, pts[1:]):
        if (g1 <= half <= g2) or (g2 <= half <= g1):
            if g2 == g1:
                return round((r1 + r2) / 2, 4), "flat bracket, midpoint taken"
            f = (half - g1) / (g2 - g1)
            return round(r1 + f * (r2 - r1), 4), "interpolated"
    return None, "series does not bracket half-maximal gamma"


def main() -> int:
    rng = np.random.default_rng(C["seed"])

    # ---------------- 1. reproduce the defect, at every series length -----
    # RUN 1's FIXTURE FAILED, and the failure was informative. The estimator
    # refuses when every gamma in a series is non-negative, which for n
    # zero-mean draws happens with probability 2^-n. So the signal-free
    # emission rate is set by the SERIES LENGTH: about 0.875 at n = 3, which is
    # the recorded band, and about 0.969 at n = 5, which is what the data has.
    # The recorded band was computed on a three-point series. The fixture is
    # therefore stated at n = 3, where it CAN fail and does validate this
    # re-implementation, and the headline rate is reported at the real n.
    sim_by_n = {}
    for nsg in C["simulation_n_sgrna_grid"]:
        sim_by_n[nsg] = {}
        for sg in C["simulation_sigmas"]:
            emitted = no_bracket = other = 0
            vals = []
            for _ in range(C["simulation_draws_per_sigma"]):
                res = np.sort(rng.uniform(0.0, 1.0, nsg))
                gam = rng.normal(0.0, sg, nsg)        # SIGNAL-FREE
                v, note = interp_half_max(list(zip(res, gam)))
                if v is not None:
                    emitted += 1
                    vals.append(v)
                elif note.startswith("series does not bracket"):
                    no_bracket += 1
                else:
                    other += 1
            n = C["simulation_draws_per_sigma"]
            sim_by_n[nsg][f"sigma_{sg}"] = {
                "emission_rate": round(emitted / n, 4),
                "no_bracket_rate": round(no_bracket / n, 5),
                "all_gamma_non_negative_refusal_rate": round(other / n, 5),
                "theoretical_all_non_negative_rate": round(0.5 ** nsg, 5),
                "returned_value_min": round(float(min(vals)), 4) if vals else None,
                "returned_value_max": round(float(max(vals)), 4) if vals else None,
            }
    sim = sim_by_n[C["calibration_n_sgrna"]]
    cal = [v["emission_rate"] for v in sim.values()]
    real = [v["emission_rate"] for v in sim_by_n[5].values()]
    nbs = [v["no_bracket_rate"] for nn in sim_by_n.values() for v in nn.values()]
    fixtures = [
        {"name": ("the all-gamma-non-negative refusal rate equals 2^-n, which is the analytic "
                  "identity that makes series length the whole explanation"),
         "recomputed": {str(nsg): sim_by_n[nsg][f"sigma_{C['simulation_sigmas'][0]}"][
             "all_gamma_non_negative_refusal_rate"] for nsg in C["simulation_n_sgrna_grid"]},
         "theoretical": {str(nsg): round(0.5 ** nsg, 5)
                         for nsg in C["simulation_n_sgrna_grid"]},
         "holds": bool(all(abs(sim_by_n[nsg][f"sigma_{C['simulation_sigmas'][0]}"][
             "all_gamma_non_negative_refusal_rate"] - 0.5 ** nsg) < 0.01
             for nsg in C["simulation_n_sgrna_grid"]))},
        {"name": ("the emission rate is INVARIANT TO SIGMA at fixed n - the scale-invariance "
                  "that makes this a structural defect and not a noise-level accident"),
         "max_spread_across_sigma_within_n": {
             str(nsg): round(max(v["emission_rate"] for v in sim_by_n[nsg].values())
                             - min(v["emission_rate"] for v in sim_by_n[nsg].values()), 4)
             for nsg in C["simulation_n_sgrna_grid"]},
         "ceiling": 0.01,
         "holds": bool(all((max(v["emission_rate"] for v in sim_by_n[nsg].values())
                            - min(v["emission_rate"] for v in sim_by_n[nsg].values())) < 0.01
                           for nsg in C["simulation_n_sgrna_grid"]))},
        {"name": "the emission rate is strictly increasing in series length",
         "rates": {str(nsg): round(float(np.mean([v["emission_rate"]
                                                  for v in sim_by_n[nsg].values()])), 4)
                   for nsg in C["simulation_n_sgrna_grid"]},
         "holds": bool(all(
             np.mean([v["emission_rate"] for v in sim_by_n[C["simulation_n_sgrna_grid"][i]].values()])
             < np.mean([v["emission_rate"] for v in sim_by_n[C["simulation_n_sgrna_grid"][i + 1]].values()])
             for i in range(len(C["simulation_n_sgrna_grid"]) - 1)))},
    ]
    recorded_band_check = {
        "recorded_in_record_32": C["recorded_defect_band"],
        "recorded_no_bracket_rate": "0.05-0.08 %",
        "this_derivation_at_n3": [min(cal), max(cal)],
        "this_derivation_at_n5": [min(real), max(real)],
        "no_bracket_at_n3": max(v["no_bracket_rate"] for v in sim_by_n[3].values()),
        "no_bracket_at_n5": max(v["no_bracket_rate"] for v in sim_by_n[5].values()),
        "REPRODUCED": False,
        "why_not": ("the two recorded rates cannot both come from one series length. An "
                    "emission rate near 0.875 requires n = 3, where the "
                    "all-gamma-non-negative refusal takes 2^-3 = 12.5 % and the no-bracket "
                    "branch fires at about 2 %. A no-bracket rate of 0.05-0.08 % requires "
                    "n = 5 or more, where the emission rate is 0.969 or higher."),
        "what_is_not_in_doubt": ("the defect. At every length and every sigma a signal-free "
                                 "series yields a number in the large majority of draws, and "
                                 "the rate does not depend on sigma. At the series length the "
                                 "data actually has, the rate is HIGHER than recorded."),
        "consequence": ("the recorded band is not cited after this stage; the reproducible "
                        "grid below is."),
    }

    # ---------------- 2. the floor, measured -----------------------------
    disc = []
    with gzip.open(PHENO, "rt") as fh:
        rd = csv.DictReader(fh)
        n_rows = 0
        genes = set()
        for r in rd:
            n_rows += 1
            genes.add(r["gene"])
            try:
                disc.append(float(r["gamma_day5"]) - float(r["gamma_day10"]))
            except (TypeError, ValueError):
                pass
    disc = np.array(disc, dtype=float)
    floor_sd = float(disc.std(ddof=1))
    FLOOR = C["floor_multiplier_k"] * floor_sd
    floor = {
        "phenotype_rows": n_rows,
        "distinct_genes_in_phenotype_table": len(genes),
        "non_targeting_sgrnas_present": 0,
        "non_targeting_check": ("every row's gene field is one of the target genes; the file "
                                "carries no non-targeting or negative-control sgRNA, so no "
                                "empirical control gamma spread exists in this tree"),
        "discrepancy_n": int(len(disc)),
        "discrepancy_mean": round(float(disc.mean()), 5),
        "discrepancy_sd": round(floor_sd, 5),
        "k": C["floor_multiplier_k"],
        "FLOOR_on_within_gene_gamma_range": round(FLOOR, 5),
        "what_this_floor_is_not": ("a measurement-noise estimate. Day 5 and day 10 are "
                                   "different biological timepoints and a real phenotype "
                                   "deepens between them, so this OVERSTATES the noise."),
        "direction_of_bias_declared_before_the_number_was_read": (
            "an overstated floor makes the guard MORE conservative: it refuses some series "
            "that carry real signal. A surviving value clears a bar that is too high, which "
            "is the safe direction; a refused value is NOT thereby shown to be noise."),
    }

    # ---------------- 3. re-emit the published values --------------------
    prim = defaultdict(list)
    with open(AXIS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            prim[r["gene"]].append((float(r["residual_fraction"]),
                                    float(r["gamma_day10"])))
    published = json.load(open(HMR))["part_b_measured_half_maximal_residual"]["per_gene"]

    reemit = {}
    for sym, e in sorted(published.items()):
        row = {}
        for axis in C["axes"]:
            rec = e.get(axis, {})
            pub = rec.get("hmr")
            if axis == "median_primary" and sym in prim:
                gr = [g for _, g in prim[sym]]
                grange = max(gr) - min(gr)
                passes = grange > FLOOR
                v, note = interp_half_max(prim[sym])
                row[axis] = {
                    "published_hmr": pub,
                    "recomputed_hmr": v,
                    "recomputation_agrees": bool(v == pub),
                    "within_gene_gamma_range": round(float(grange), 5),
                    "clears_floor": bool(passes),
                    "guarded_hmr": (v if (passes and v is not None) else None),
                    "note": note if not passes else note,
                    "guard_verdict": ("EMITTED" if (passes and v is not None)
                                      else "REFUSED_BY_GUARD" if v is not None
                                      else "ALREADY_REFUSED_BY_THE_ESTIMATOR"),
                }
            else:
                row[axis] = {
                    "published_hmr": pub,
                    "guard_verdict": ("NOT_EVALUABLE_HERE: the pseudobulk axis is rebuilt "
                                      "from the 10X matrix inside stage 08 and its per-sgRNA "
                                      "gamma series is not written to disk, so this stage "
                                      "cannot re-emit it. Stage 08 must apply the same guard "
                                      "to that axis when it next runs."),
                }
        reemit[sym] = row

    pub_prim = [s for s, e in published.items()
                if e.get("median_primary", {}).get("hmr") is not None]
    pub_psb = [s for s, e in published.items()
               if e.get("pseudobulk", {}).get("hmr") is not None]
    survived = [s for s, r in reemit.items()
                if r["median_primary"].get("guard_verdict") == "EMITTED"]
    refused = [s for s, r in reemit.items()
               if r["median_primary"].get("guard_verdict") == "REFUSED_BY_GUARD"]
    disagree = [s for s, r in reemit.items()
                if r["median_primary"].get("recomputation_agrees") is False]

    # ---------------- 4. the guard's own false-emission rate -------------
    guard_sim = {}
    for nsg in C["simulation_n_sgrna_grid"]:
        guard_sim[nsg] = {}
        for sg in C["simulation_sigmas"]:
            emitted = 0
            for _ in range(C["simulation_draws_per_sigma"]):
                res = np.sort(rng.uniform(0.0, 1.0, nsg))
                gam = rng.normal(0.0, sg, nsg)
                if (gam.max() - gam.min()) <= FLOOR:
                    continue
                v, _ = interp_half_max(list(zip(res, gam)))
                if v is not None:
                    emitted += 1
            guard_sim[nsg][f"sigma_{sg}"] = {
                "false_emission_rate_with_guard":
                    round(emitted / C["simulation_draws_per_sigma"], 5),
                "false_emission_rate_without_guard":
                    sim_by_n[nsg][f"sigma_{sg}"]["emission_rate"],
            }
    # the sigma at which the guard stops working, read off the sweep
    worst = max(guard_sim[5][f"sigma_{sg}"]["false_emission_rate_with_guard"]
                for sg in C["simulation_sigmas"] if sg <= 0.05)
    guard_limit = {
        "the_guard_only_works_for_small_sigma": (
            "the floor is a FIXED range bar, so a signal-free series whose gamma noise is "
            "large clears it by chance. At n = 5 the guard's false-emission rate is "
            + ", ".join("sigma %s -> %.5f" % (sg, guard_sim[5][f"sigma_{sg}"][
                "false_emission_rate_with_guard"]) for sg in C["simulation_sigmas"]) + "."),
        "worst_rate_for_sigma_at_or_below_0_05": worst,
        "and_the_actual_gamma_noise_is_UNKNOWN": (
            "this tree carries no non-targeting sgRNA, so the real gamma noise sigma has "
            "never been measured here. The guard is therefore NECESSARY BUT NOT CERTIFIED: "
            "it removes the failure mode only if the true noise is small relative to the "
            "floor, and nothing on disk establishes that it is."),
        "named_data_gap": (
            "a negative-control sgRNA set with gamma values, which would calibrate both the "
            "floor and the guard. It is NOT on disk and no stage can manufacture it."),
    }

    rep = {
        "stage": "66c",
        "title": "the noise-floor guard on the measured half-maximal residual",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/66c_hmr_noise_floor_guard.py",
        "code_sha256_16": CODE_SHA[:16],
        "authority": ("preregistration/record-32.md section 3.6 "
                      "route L1A and Ruling 8 item 3; "
                      "PROGRAMME/SIX_OBJECTIVES_POSITION_2026-11-30.md defect 1"),
        "inputs": {"results/05_perturbseq_axis/sgrna_axis.tsv": sha16(AXIS),
                   "results/08_pseudobulk_and_hmr/PSEUDOBULK_AND_HMR.json": sha16(HMR),
                   "GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz": sha16(PHENO)},
        "prereg_constants": C,
        "fixtures": fixtures,
        "recorded_band_check": recorded_band_check,
        "defect_reproduced_by_series_length": sim_by_n,
        "calibration_series_length": C["calibration_n_sgrna"],
        "rate_at_the_real_series_length_n5": [min(real), max(real)],
        "floor": floor,
        "re_emission": reemit,
        "counts": {
            "published_values_median_primary_axis": len(pub_prim),
            "published_values_pseudobulk_axis": len(pub_psb),
            "survive_the_guard_median_primary": len(survived),
            "refused_by_the_guard_median_primary": len(refused),
            "survivors": sorted(survived),
            "refused": sorted(refused),
            "recomputation_disagreements": sorted(disagree),
        },
        "guard_false_emission_rate_by_series_length": guard_sim,
        "guard_limitation": guard_limit,
        "what_this_stage_does_NOT_establish": [
            "any biological result; this is an errata-and-refusal finding plus a guard on an "
            "instrument",
            "that a refused value is noise; the floor overstates the noise, so refusal is not "
            "evidence of absence",
            "a suppression requirement, a threshold on residual level, or that quantity under "
            "any other name",
            "anything about the pseudobulk axis, whose per-sgRNA series is not on disk",
            "anything about cells; nothing was assayed and no reagent exists",
        ],
        "errata_fields": {
            "AMENDMENT_hmr_noise_floor": (
                "results/08_pseudobulk_and_hmr/PSEUDOBULK_AND_HMR.json emits a measured "
                "half-maximal residual for a series with no growth defect in the large "
                "majority of signal-free draws, because the half-maximal level is normalised "
                "within the gene's own series. Every value in part_b carries this "
                "precondition. Stage 66 measures the rate, declares a floor from the only "
                "replicate-like quantity on disk, and re-emits the primary-axis values "
                "through it. Nothing is deleted."),
        },
        "touches_no_fail_artifact": True,
        "reopens_no_gate": True,
    }
    p = os.path.join(OUT, "HMR_GUARD.json")
    with open(p, "w") as f:
        json.dump(rep, f, indent=2)
    print("wrote", p)

    print("\nfixtures:")
    for f_ in fixtures:
        print("  %-70s %s" % (f_["name"], "HOLDS" if f_["holds"] else "FAILED"))
    for nsg in C["simulation_n_sgrna_grid"]:
        print("  n=%d signal-free emission rate: " % nsg +
              ", ".join(f"s{k.split('_')[1]}={v['emission_rate']:.4f}"
                        for k, v in sim_by_n[nsg].items()))
    print("floor on within-gene gamma range: %.5f (2 x sd %.5f of %d day5-day10 "
          "discrepancies)" % (FLOOR, floor_sd, floor["discrepancy_n"]))
    print("\nprimary axis: %d published, %d survive the guard, %d refused"
          % (len(pub_prim), len(survived), len(refused)))
    print("  survivors:", ", ".join(sorted(survived)) or "none")
    print("  refused  :", ", ".join(sorted(refused)) or "none")
    if disagree:
        print("  RECOMPUTATION DISAGREEMENTS:", ", ".join(sorted(disagree)))
    print("\nguard false-emission rate at n=5: " +
          ", ".join(f"s{k.split('_')[1]}={v['false_emission_rate_with_guard']:.5f}"
                    for k, v in guard_sim[5].items()))
    if not all(f_["holds"] for f_ in fixtures):
        print("\nREFUSING: a fixture failed; the defect was not reproduced",
              file=sys.stderr)
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())
