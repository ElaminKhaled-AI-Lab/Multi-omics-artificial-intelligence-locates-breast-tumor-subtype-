#!/usr/bin/env python3
"""
Project 2, stage 85 - THE NOISE AT WHICH THE HALF-MAXIMAL GUARD STOPS HOLDING.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md as revised by
docs/STAGES_80_86_PREREG_AMENDMENT_2_2026-12-01.md, written after reading
stage 66c's artifact and before any code here ran.

WHY THE DESIGN CHANGED, STATED PLAINLY. The original design was to build
signal-free inputs and measure the guard's false-emission rate. Stage 66c
already did that, at five noise scales and four series lengths, 20,000 draws
per cell. Repeating it would have produced a second copy of an existing number
and presented it as a new experiment. The limitation v7.0 names is not that no
synthetic control exists; it is that the guard's false-emission rate depends on
the true per-sgRNA gamma noise and that noise has never been measured in this
corpus, because the phenotype table carries no non-targeting sgRNA.

WHAT THIS STAGE MEASURES INSTEAD. The largest gamma noise at which the guard
still holds a false-emission rate below 0.05 at the real series length of five
sgRNAs per gene - call it sigma-star - and then compares it with the only upper
bound on the true noise that exists on disk.

THE REVISED BAR, quoted from amendment 2:

  "The guard is certified if sigma-star is greater than or equal to the
   available upper bound on the true gamma noise. If sigma-star is below that
   bound, the guard is NOT certified, the manuscript reports the two numbers
   and says the guard holds only if the true noise is below sigma-star."

THE SIMULATION IS STAGE 66c's, REPRODUCED BEFORE IT IS EXTENDED. The emission
rule and the guard rule are re-implemented here and checked against stage 66c's
published rates at the five sigmas it used, at the same series lengths, before
the finer grid is run. If the reproduction disagrees, this stage refuses: a
sigma-star computed by a different implementation is not stage 66c's
sigma-star.

WHAT THIS STAGE CANNOT ESTABLISH. A false-positive rate for the instrument on
real measurements; pre-registration refusal 65 is binding. That the noise model is the
noise of the assay - it is a zero-mean Gaussian on the per-sgRNA gamma, which
is stage 66c's model and not a measurement. That the guard should be used; this
stage measures the condition under which it works.

Usage:  python3 code/85_guard_certification.py
"""
from __future__ import annotations

import datetime
import hashlib
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "85_guard_certification")
P66 = os.path.join(ROOT, "results", "66c_hmr_noise_floor_guard",
                   "HMR_GUARD.json")

PRE = {
    "n_sgrna_headline": 5,
    "n_sgrna_grid_for_reproduction": [3, 4, 5, 6],
    "reproduction_sigmas": [0.02, 0.05, 0.10, 0.20, 0.50],
    "reproduction_draws_per_cell": 20000,
    "reproduction_seed": 20261130,
    "reproduction_tolerance_absolute": 0.01,
    "why_a_tolerance_and_not_equality": (
        "stage 66c draws its guarded simulation from a generator that has "
        "already been advanced by its unguarded simulation and its other "
        "draws, so the exact stream cannot be reproduced without rerunning "
        "stage 66c's whole main function. The rate is a Monte Carlo estimate "
        "over 20,000 draws, whose standard error is at most 0.0036, so a "
        "0.01 absolute tolerance is about three standard errors and a "
        "disagreement larger than that is an implementation difference, not "
        "Monte Carlo noise."),
    "target_false_emission_rate": 0.05,
    "draws_per_sigma_on_the_fine_grid": 40000,
    "fine_grid_seed": 20261201,
    "bisection_tolerance_on_sigma": 0.001,
    "bisection_bracket": [0.0, 0.5],
    "interval": "Wilson score, 95 percent, upper limit",
    "why_wilson": (
        "an exact Clopper-Pearson limit needs a beta quantile and no such "
        "routine is available in this environment; the Wilson score upper "
        "limit is closed form and is slightly conservative for the small "
        "rates that matter here, which is the safe direction for a "
        "certification"),
    "judged_on": "the Wilson upper limit, not the point estimate, so a "
                 "certification is not granted by a lucky draw",
}


def interp_half_max(res, gam):
    """Stage 66c's emission rule, re-implemented, vectorised over draws.

    res  (n_draws, n) sorted residual positions
    gam  (n_draws, n) per-sgRNA gamma
    Returns a boolean array: True where a half-maximal residual is emitted.
    """
    gmax = gam.min(axis=1)
    live = (gmax < 0) & (res.max(axis=1) != res.min(axis=1))
    half = 0.5 * gmax
    br = np.zeros(gam.shape[0], dtype=bool)
    for i in range(gam.shape[1] - 1):
        g1, g2 = gam[:, i], gam[:, i + 1]
        br |= (((g1 <= half) & (half <= g2))
               | ((g2 <= half) & (half <= g1)))
    return live & br


def wilson_upper(k, n, z=1.959963984540054):
    if n == 0:
        return 1.0
    p = k / n
    d = 1.0 + z * z / n
    c = p + z * z / (2 * n)
    r = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return min(1.0, (c + r) / d)


def rate(rng, nsg, sigma, draws, floor):
    """Guarded false-emission rate on signal-free draws, and its Wilson limit."""
    res = np.sort(rng.uniform(0.0, 1.0, (draws, nsg)), axis=1)
    gam = rng.normal(0.0, sigma, (draws, nsg))
    passes_guard = (gam.max(axis=1) - gam.min(axis=1)) > floor
    emit = interp_half_max(res, gam) & passes_guard
    k = int(emit.sum())
    return k, draws, k / draws, wilson_upper(k, draws)


def main() -> int:
    if os.path.exists(os.path.join(OUT, "GUARD_CERTIFICATION.json")):
        print("refusing: artifact exists; a correction is a new run",
              file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)
    if not os.path.exists(P66):
        print("refusing: %s absent" % P66, file=sys.stderr)
        return 2

    g66 = json.load(open(P66))
    FLOOR = g66["floor"]["FLOOR_on_within_gene_gamma_range"]
    UPPER_BOUND = g66["floor"]["discrepancy_sd"]
    published = g66["guard_false_emission_rate_by_series_length"]

    # --------------------------------- 1. reproduce stage 66c's five points
    rng = np.random.default_rng(PRE["reproduction_seed"])
    repro, worst_gap = {}, 0.0
    for nsg in PRE["n_sgrna_grid_for_reproduction"]:
        for sg in PRE["reproduction_sigmas"]:
            k, n, p, _ = rate(rng, nsg, sg, PRE["reproduction_draws_per_cell"],
                              FLOOR)
            ref = published[str(nsg)]["sigma_%s" % sg][
                "false_emission_rate_with_guard"]
            gap = abs(p - ref)
            worst_gap = max(worst_gap, gap)
            repro["n%d|sigma_%s" % (nsg, sg)] = {
                "stage_66c": ref, "reproduced_here": round(p, 5),
                "absolute_gap": round(gap, 5),
                "within_tolerance": gap <= PRE[
                    "reproduction_tolerance_absolute"]}
    bad = [k for k, v in repro.items() if not v["within_tolerance"]]
    if bad:
        print("refusing: the guard rule re-implemented here does not reproduce "
              "stage 66c's published rates within %.3f at %d of %d cells (%s); "
              "a certification computed by a different implementation is not "
              "a certification of the guard on record"
              % (PRE["reproduction_tolerance_absolute"], len(bad),
                 len(repro), bad[:4]), file=sys.stderr)
        json.dump({"reproduction": repro, "worst_gap": worst_gap},
                  open(os.path.join(OUT, "REPRODUCTION_FAILURE.json"), "w"),
                  indent=2)
        return 4
    print("  reproduced stage 66c at %d cells, worst gap %.5f"
          % (len(repro), worst_gap), flush=True)

    # --------------------------------------------- 2. find sigma-star by
    # bisection on the Wilson upper limit, at the real series length.
    rng2 = np.random.default_rng(PRE["fine_grid_seed"])
    nsg = PRE["n_sgrna_headline"]
    draws = PRE["draws_per_sigma_on_the_fine_grid"]
    target = PRE["target_false_emission_rate"]
    probes = {}

    def upper_at(s):
        k, n, p, u = rate(rng2, nsg, s, draws, FLOOR)
        probes["sigma_%.4f" % s] = {"k": k, "n": n, "point": round(p, 5),
                                    "wilson_upper_95": round(u, 5)}
        return u

    lo, hi = PRE["bisection_bracket"]
    u_lo, u_hi = upper_at(max(lo, 1e-6)), upper_at(hi)
    if u_lo >= target:
        print("refusing: the guard's false-emission rate is already at or "
              "above %.2f at the bottom of the bracket, so there is no "
              "sigma-star to find" % target, file=sys.stderr)
        return 4
    if u_hi < target:
        sigma_star = hi
        bracketed = False
    else:
        bracketed = True
        while hi - lo > PRE["bisection_tolerance_on_sigma"]:
            mid = 0.5 * (lo + hi)
            if upper_at(mid) < target:
                lo = mid
            else:
                hi = mid
        sigma_star = lo

    certified = sigma_star >= UPPER_BOUND
    verdict = "CERTIFIED" if certified else "NOT_CERTIFIED"

    # A reading a reviewer will want: the guard's rate AT the upper bound.
    k_ub, n_ub, p_ub, u_ub = rate(rng2, nsg, UPPER_BOUND, draws, FLOOR)

    rep = {
        "stage": 85,
        "title": "the gamma noise at which the half-maximal guard stops "
                 "holding, against the only bound on that noise on disk",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/85_guard_certification.py",
        "code_sha256_16": hashlib.sha256(
            open(SELF, "rb").read()).hexdigest()[:16],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "amendment": "docs/STAGES_80_86_PREREG_AMENDMENT_2_2026-12-01.md",
            "preregistration": "preregistration/record-34.md",
            "the_design_changed_and_why": (
                "the original design would have repeated stage 66c's "
                "simulation; amendment 2 records that, and the revised design "
                "and bar were written before any code here ran"),
        },
        "revised_bar_verbatim": (
            "The guard is certified if sigma-star is greater than or equal to "
            "the available upper bound on the true gamma noise. If sigma-star "
            "is below that bound, the guard is NOT certified, the manuscript "
            "reports the two numbers and says the guard holds only if the true "
            "noise is below sigma-star."),
        "prereg_constants": PRE,
        "inputs": {
            "results/66c_hmr_noise_floor_guard/HMR_GUARD.json":
                hashlib.sha256(open(P66, "rb").read()).hexdigest()[:16],
        },
        "guard_floor_used": FLOOR,
        # floor_source lives under prereg_constants, not under floor. The
        # first version of this line read g66["floor"]["floor_source"] and
        # raised, which is the behaviour wanted: a default would have put an
        # empty provenance string into the artifact.
        "guard_floor_provenance": g66["prereg_constants"]["floor_source"],
        "reproduction_of_stage_66c": {
            "n_cells": len(repro), "worst_absolute_gap": round(worst_gap, 5),
            "tolerance": PRE["reproduction_tolerance_absolute"],
            "all_within_tolerance": not bad, "cells": repro,
        },
        "sigma_star": {
            "value": round(sigma_star, 4),
            "definition": "the largest per-sgRNA gamma noise standard "
                          "deviation at which the guarded false-emission rate "
                          "on signal-free inputs has a 95 percent Wilson "
                          "upper limit below %.2f, at %d sgRNAs per gene"
                          % (target, nsg),
            "bracketed": bracketed,
            "if_not_bracketed": ("the rate stayed below the target across the "
                                 "whole bracket, so sigma-star is reported at "
                                 "the bracket's top and is a lower bound"),
            "probes": probes,
        },
        "upper_bound_on_the_true_gamma_noise": {
            "value": UPPER_BOUND,
            "what_it_is": "the standard deviation of the per-sgRNA day-5 minus "
                          "day-10 gamma discrepancy over every sgRNA in the "
                          "phenotype table",
            "why_it_is_an_upper_bound_and_not_an_estimate": (
                "day 5 and day 10 are different biological timepoints, so the "
                "discrepancy carries real phenotype deepening as well as "
                "measurement noise and therefore exceeds the noise"),
            "the_measurement_that_would_replace_it": "a non-targeting sgRNA "
                                                     "set with gamma values, "
                                                     "which this corpus does "
                                                     "not contain",
            "guard_rate_at_this_noise": {
                "false_emissions": k_ub, "draws": n_ub,
                "point": round(p_ub, 5), "wilson_upper_95": round(u_ub, 5)},
        },
        "verdict": verdict,
        "verdict_meaning": (
            "CERTIFIED: every noise level the data permits leaves the guard "
            "below a %.2f false-emission rate, and the guard's conditionality "
            "is discharged. NOT_CERTIFIED: the guard holds only if the true "
            "per-sgRNA gamma noise is below sigma-star, which is below the "
            "only bound available, so the conditionality stands and the named "
            "data gap stays open." % target),
        "what_this_stage_does_NOT_establish": [
            "a false-positive rate for the instrument on real measurements; "
            "pre-registration refusal 65 is binding",
            "that the noise model is the noise of the assay; it is stage 66c's "
            "zero-mean Gaussian on the per-sgRNA gamma and is not a "
            "measurement",
            "that the guard should or should not be used; this stage measures "
            "the condition under which it works",
            "anything about the pseudobulk axis, whose per-sgRNA gamma series "
            "is not written to disk",
        ],
    }
    with open(os.path.join(OUT, "GUARD_CERTIFICATION.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("\nstage 85 verdict: %s" % verdict)
    print("  sigma-star = %.4f  (guarded false-emission rate stays below "
          "%.2f up to this noise)" % (sigma_star, target))
    print("  upper bound on the true gamma noise = %.5f" % UPPER_BOUND)
    print("  at that noise the guard's rate is %.5f (Wilson upper %.5f)"
          % (p_ub, u_ub))
    return 0


if __name__ == "__main__":
    sys.exit(main())
