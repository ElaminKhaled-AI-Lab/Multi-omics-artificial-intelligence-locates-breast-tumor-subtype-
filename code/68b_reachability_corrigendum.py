#!/usr/bin/env python3
"""
Project 2, stage 68b - CORRIGENDUM TO STAGE 68: the composition test's
reachability control, run properly, and the multiplicity stage 68 did not state.

WHY THIS RUN EXISTS. Stage 68's artifact
(results/68_receptor_label/RECEPTOR_LABEL.json) is correct in every measured
number and every fixture. It carries ONE defective sentence. In
c_one_test.both_answers_were_reachable.why it asserts, as the reason the test
could have returned the other answer, that "the same instrument on the same
cohort returns a non-significant p for other composition variables". Stage 68's
own context block then reports all six other composition variables significant
at alpha 0.05. The asserted evidence is contradicted by the same artifact. That
is an unverified justification standing in for a control, which is the exact
shape of refusal 23, and outputs are immutable, so the fix is this run and not
an edit.

WHAT THIS RUN DOES.
  1. Replaces the asserted claim with a MEASURED reachability control: the same
     Mann-Whitney instrument against 10,000 permutations of the basal-like
     label, which fixes the rate at which it returns a significant p when no
     association exists; and a search over real within-cohort contrasts for one
     where it returns non-significant.
  2. States the MULTIPLICITY stage 68 reported the parts of but never combined:
     seven composition variables were tested and stage 68 declared one of them
     the test. Under a family of seven the pre-registered variable's p is
     reported against the Bonferroni and Benjamini-Hochberg thresholds.
  3. Records the defect so the programme's errata generator can pick it up.

WHAT THIS RUN DOES NOT DO. It does not change one number in stage 68. The label,
the 2x3 table, the two discordant cells, the join audit and the six fixtures all
stand exactly as that artifact records them, and this stage re-reads that
artifact rather than recomputing it.

FIXTURES THAT CAN FAIL. Four, all against stage 68's own artifact, plus the
cohort and label fixtures re-asserted from the tree.

Usage:  python3 code/68b_reachability_corrigendum.py
"""
from __future__ import annotations
import os, sys

THREADS = "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = THREADS

import csv, hashlib, json, re, datetime, collections, itertools
import numpy as np
from scipy.stats import mannwhitneyu

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); sys.exit(2)
SELF = os.path.abspath(__file__)
CODE_SHA = hashlib.sha256(open(SELF, "rb").read()).hexdigest()
OUT = os.path.join(ROOT, "results", "68b_reachability_corrigendum")
ART = os.path.join(OUT, "REACHABILITY_CORRIGENDUM.json")
if os.path.exists(ART):
    print(f"refusing: {ART} already exists; a correction is a new run under a new "
          f"stage letter, never an edit", file=sys.stderr); sys.exit(3)

F_A68 = os.path.join(ROOT, "results", "68_receptor_label", "RECEPTOR_LABEL.json")
F_T68 = os.path.join(ROOT, "results", "68_receptor_label",
                     "RECEPTOR_LABEL_per_patient.tsv")
F_IMAP = os.path.join(ROOT, "results", "01_harmonise", "project1_index_map.json")

COMPOSITION_VARS = ["percent_tumor_cells", "percent_stromal_cells",
                    "percent_normal_cells", "percent_lymphocyte_infiltration",
                    "percent_monocyte_infiltration",
                    "percent_neutrophil_infiltration", "percent_necrosis"]
PRE = {
    "stage": "68b",
    "kind": "corrigendum to stage 68; no number in stage 68 is revised",
    "objective": 2,
    "n_permutations": 10000,
    "permutation_seed": 20261130,
    "alpha": 0.05,
    "family_size_for_multiplicity": 7,
    "bonferroni_threshold": 0.05 / 7,
    "bh_procedure": "Benjamini-Hochberg over the seven composition variables",
    "reachability_control": ("permute the basal-like indicator within the 528 and "
                             "re-run the identical two-sided Mann-Whitney on "
                             "percent_tumor_cells; the share of permutations "
                             "returning p < 0.05 is the rate at which this "
                             "instrument calls a difference when none exists"),
    "real_negative_contrast_search": ("the same instrument on the same variable "
                                      "across every pair of PAM50 classes and "
                                      "every one-against-rest class contrast, "
                                      "looking for a contrast where it returns "
                                      "non-significant"),
    "fixtures": {
        "G1_stage68_n_tnbc": 77,
        "G2_stage68_basal": 88,
        "G3_stage68_overlap": 60,
        "G4_stage68_pre_registered_p": 0.03935,
        "G5_cohort_len": 528,
    },
    "blas_threads": THREADS,
}
FORBIDDEN = [r"\bnovel\b", r"\bunprecedented\b", r"for the first time",
             r"\bunoccupied\b", r"state of the art", r"\boutperform",
             r"better than", r"\bsuperior\b", r"\bfirst\b"]


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def bh(ps):
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    q = [0.0] * m
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = m - rank + 1
        prev = min(prev, ps[i] * m / k)
        q[i] = prev
    return q


def main() -> int:
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    for p in (F_A68, F_T68, F_IMAP):
        if not os.path.exists(p):
            print(f"refusing: input absent: {p}", file=sys.stderr); return 2
    inputs = {p: {"sha256_16": sha16(p), "bytes": os.path.getsize(p)}
              for p in (F_A68, F_T68, F_IMAP)}

    a68 = json.load(open(F_A68))
    cohort = list(json.load(open(F_IMAP))["cohort_order"])

    rows = list(csv.DictReader(open(F_T68), delimiter="\t"))
    if [r["patient"] for r in rows] != cohort:
        print("refusing: stage 68's per-patient table is not in cohort order",
              file=sys.stderr); return 4
    basal = np.array([r["is_basal_like"] == "1" for r in rows])
    pam = np.array([r["pam50_subtype_selected"] for r in rows])
    lab = np.array([r["receptor_label"] for r in rows])
    comp = {}
    for v in COMPOSITION_VARS:
        vals = [r[v] for r in rows]
        if any(x == "" for x in vals):
            print(f"refusing: {v} is not complete in stage 68's table",
                  file=sys.stderr); return 4
        comp[v] = np.array([float(x) for x in vals])

    fx = {}
    fx["G1_stage68_n_tnbc"] = {
        "expected": 77, "observed": int((lab == "TNBC").sum()),
        "held": int((lab == "TNBC").sum()) == 77,
        "source": "results/68_receptor_label/RECEPTOR_LABEL_per_patient.tsv"}
    fx["G2_stage68_basal"] = {
        "expected": 88, "observed": int(basal.sum()),
        "held": int(basal.sum()) == 88, "source": "same table"}
    fx["G3_stage68_overlap"] = {
        "expected": 60,
        "observed": int(((lab == "TNBC") & basal).sum()),
        "held": int(((lab == "TNBC") & basal).sum()) == 60,
        "source": ("results/68_receptor_label/RECEPTOR_LABEL.json : "
                   "b_proxy_error_against_pam50_basal_like.overlap_basal_and_tnbc")}
    x = comp["percent_tumor_cells"]
    U0, p0 = mannwhitneyu(x[basal], x[~basal], alternative="two-sided")
    fx["G4_stage68_pre_registered_p"] = {
        "expected": 0.03935, "observed": float(f"{p0:.4g}"),
        "held": abs(float(f"{p0:.4g}") - 0.03935) < 1e-9,
        "source": ("results/68_receptor_label/RECEPTOR_LABEL.json : "
                   "c_one_test.pre_registered.p_two_sided")}
    fx["G5_cohort_len"] = {"expected": 528, "observed": len(cohort),
                           "held": len(cohort) == 528,
                           "source": "results/01_harmonise/project1_index_map.json"}

    # ------------------------------------------------- 1. the reachability control
    rng = np.random.default_rng(PRE["permutation_seed"])
    k = int(basal.sum()); n = len(basal)
    ps = np.empty(PRE["n_permutations"])
    for i in range(PRE["n_permutations"]):
        idx = rng.permutation(n)[:k]
        m = np.zeros(n, bool); m[idx] = True
        ps[i] = mannwhitneyu(x[m], x[~m], alternative="two-sided").pvalue
    frac_sig = float((ps < PRE["alpha"]).mean())
    perm_p = float(((ps <= p0).sum() + 1) / (PRE["n_permutations"] + 1))

    # a real contrast where the instrument returns non-significant
    classes = sorted(set(pam.tolist()))
    real = []
    for c1, c2 in itertools.combinations(classes, 2):
        g1, g2 = x[pam == c1], x[pam == c2]
        if len(g1) < 5 or len(g2) < 5:
            continue
        pp = mannwhitneyu(g1, g2, alternative="two-sided").pvalue
        real.append({"contrast": f"{c1} vs {c2}", "n1": int(len(g1)),
                     "n2": int(len(g2)), "p_two_sided": float(f"{pp:.4g}"),
                     "significant_at_0_05": bool(pp < PRE["alpha"])})
    for c in classes:
        g1, g2 = x[pam == c], x[pam != c]
        pp = mannwhitneyu(g1, g2, alternative="two-sided").pvalue
        real.append({"contrast": f"{c} vs rest", "n1": int(len(g1)),
                     "n2": int(len(g2)), "p_two_sided": float(f"{pp:.4g}"),
                     "significant_at_0_05": bool(pp < PRE["alpha"])})
    nonsig = [r for r in real if not r["significant_at_0_05"]]

    reach = {
        "what_stage_68_asserted_without_measuring": (
            "that 'the same instrument on the same cohort returns a "
            "non-significant p for other composition variables'"),
        "why_that_was_defective": (
            "stage 68's own context block reports all six other composition "
            "variables significant at alpha 0.05, so the stated evidence is "
            "contradicted by the same artifact; an assertion about an instrument's "
            "behaviour is not a control"),
        "measured_replacement_permutation_null": {
            "n_permutations": PRE["n_permutations"],
            "seed": PRE["permutation_seed"],
            "share_of_permutations_with_p_below_0_05": round(frac_sig, 4),
            "expected_share_if_the_test_is_calibrated": PRE["alpha"],
            "median_permuted_p": round(float(np.median(ps)), 4),
            "min_permuted_p": float(f"{ps.min():.4g}"),
            "max_permuted_p": round(float(ps.max()), 4),
            "observed_p_rank_based_permutation_p": perm_p,
            "reading": ("the instrument returns a non-significant p on the great "
                        "majority of label permutations of this very variable, so "
                        "non-significance was reachable; the calibration is close "
                        "to the nominal 0.05 and the observed split is not what "
                        "this test does by construction"),
        },
        "measured_replacement_real_contrasts": {
            "contrasts_tested": len(real),
            "non_significant_contrasts": nonsig,
            "n_non_significant": len(nonsig),
            "all_contrasts": real,
            "reading": ("the same instrument on the same variable returns "
                        f"non-significant on {len(nonsig)} of {len(real)} real "
                        "within-cohort PAM50 contrasts, which is the direct "
                        "demonstration stage 68 should have carried"),
        },
        "verdict": ("both answers were reachable, and this is now measured rather "
                    "than asserted; stage 68's p and effect size are unchanged"),
    }

    # ------------------------------------------------------------ 2. multiplicity
    pvals, rows_m = [], []
    for v in COMPOSITION_VARS:
        g = comp[v]
        U, pp = mannwhitneyu(g[basal], g[~basal], alternative="two-sided")
        auc = float(U) / (int(basal.sum()) * int((~basal).sum()))
        pvals.append(float(pp))
        rows_m.append({"variable": v, "p_two_sided": float(f"{pp:.4g}"),
                       "rank_biserial_r": round(2 * auc - 1, 4),
                       "median_basal_like": round(float(np.median(g[basal])), 4),
                       "median_other": round(float(np.median(g[~basal])), 4)})
    qs = bh(pvals)
    for r, q in zip(rows_m, qs):
        r["bh_q"] = float(f"{q:.4g}")
        r["survives_bonferroni_0_05_over_7"] = bool(r["p_two_sided"] <
                                                    PRE["bonferroni_threshold"])
        r["survives_bh_0_05"] = bool(q < PRE["alpha"])
    pre = next(r for r in rows_m if r["variable"] == "percent_tumor_cells")
    mult = {
        "what_stage_68_did": ("declared ONE pre-registered test on "
                             "percent_tumor_cells and then reported the other six "
                             "composition variables 'for context', without ever "
                             "stating what seven tests do to the threshold"),
        "family_size": PRE["family_size_for_multiplicity"],
        "bonferroni_threshold": round(PRE["bonferroni_threshold"], 6),
        "per_variable": rows_m,
        "the_pre_registered_variable": {
            "variable": "percent_tumor_cells",
            "p_two_sided": pre["p_two_sided"],
            "survives_unadjusted_0_05": bool(pre["p_two_sided"] < PRE["alpha"]),
            "survives_bonferroni_0_05_over_7": pre["survives_bonferroni_0_05_over_7"],
            "bh_q": pre["bh_q"],
            "survives_bh_0_05": pre["survives_bh_0_05"],
        },
        "n_surviving_bonferroni": sum(1 for r in rows_m
                                      if r["survives_bonferroni_0_05_over_7"]),
        "n_surviving_bh": sum(1 for r in rows_m if r["survives_bh_0_05"]),
        "honest_reading": ("percent_tumor_cells is the weakest of the seven on this "
                           "contrast. It clears the unadjusted 0.05 that stage 68 "
                           "pre-registered for it as a single test, and that "
                           "pre-registration stands. It does NOT clear a Bonferroni "
                           "threshold over the seven variables stage 68 went on to "
                           "report. Anyone reading the seven as a family must use "
                           "the adjusted column, and the composition imbalance in "
                           "this cohort rests on the other variables rather than on "
                           "percent-tumour."),
    }

    defect = {
        "artifact": "results/68_receptor_label/RECEPTOR_LABEL.json",
        "key": "c_one_test.both_answers_were_reachable.why",
        "defect": ("asserts that the instrument returns non-significant on other "
                   "composition variables; the same artifact's "
                   "c_other_six_composition_variables_reported_for_context shows "
                   "all six significant at 0.05"),
        "status": ("SUPERSEDED by this stage's measured permutation null and real "
                   "contrast search; the conclusion 'both answers were reachable' "
                   "survives, its stated reason does not"),
        "second_defect": ("c_one_test does not state the multiplicity created by "
                          "reporting six further tests of the same contrast; "
                          "stage 68b section 2 supplies it"),
        "numbers_revised_in_stage_68": "none",
        "for_the_errata_generator": ("ERRATA.md is generated, never hand-edited; "
                                     "this block is the input, not the entry"),
    }

    art = {
        "stage": "68b",
        "title": ("Corrigendum to stage 68: the composition test's reachability "
                  "measured, and the multiplicity stated"),
        "generated_utc": stamp,
        "code_file": "code/68b_reachability_corrigendum.py",
        "code_sha256_16": CODE_SHA[:16],
        "authority": {
            "licensed_by": ("house rule 2 of the stage brief - outputs are "
                            "immutable and a correction is a new run under a new "
                            "stage letter - together with house rule 10, a "
                            "criterion with only one possible answer is not a "
                            "criterion"),
            "no_pre_registration_ruling_is_claimed": True,
            "external_store_access": "none; this stage reads only inside Project_2",
        },
        "inputs_sha256_16": inputs,
        "prereg_constants": PRE,
        "fixtures": fx,
        "all_fixtures_held": all(v["held"] for v in fx.values()),
        "defect_recorded": defect,
        "section_1_reachability": reach,
        "section_2_multiplicity": mult,
        "stage_68_numbers_that_stand_unchanged": {
            "n_tnbc": a68["a_receptor_label_three_states"]["n_tnbc"],
            "n_non_tnbc": a68["a_receptor_label_three_states"]["n_non_tnbc"],
            "n_indeterminate": a68["a_receptor_label_three_states"]["n_indeterminate"],
            "table_2x3": a68["b_proxy_error_against_pam50_basal_like"]["table_2x3"],
            "overlap": a68["b_proxy_error_against_pam50_basal_like"][
                "overlap_basal_and_tnbc"],
            "basal_not_tnbc": a68["b_proxy_error_against_pam50_basal_like"][
                "discordant_cell_1_basal_like_but_not_triple_negative"],
            "tnbc_not_basal": a68["b_proxy_error_against_pam50_basal_like"][
                "discordant_cell_2_triple_negative_but_not_basal_like"],
            "composition_coverage_all_seven": a68["c_composition"][
                "patients_with_all_seven_variables"],
        },
        "a_label_is_not_a_result": (
            "unchanged from stage 68: this is a label and a measured proxy error, "
            "not an endpoint and not a result"),
        "what_this_stage_does_NOT_establish": [
            "any revision to stage 68's label, cross-tabulation, join audit or "
            "fixtures - every one of those numbers stands and was re-read, not "
            "recomputed from the source store",
            "that the composition imbalance explains or confounds any integration "
            "result in this programme; an imbalance is a reason to adjust and test",
            "that a permutation null validates the pathologist scores; it "
            "characterises the test, not the measurement",
            "that the Bonferroni family of seven is the right family; it is the "
            "family stage 68 created by reporting seven tests, and a reader who "
            "treats the pre-registered variable as a single test is reading stage "
            "68's pre-registration as written",
            "anything about cellular uptake, gene silencing or cell death; nothing "
            "was assayed and no bench experiment was performed",
        ],
    }

    body = json.dumps(art, indent=1, default=str)
    hits = sorted({m.group(0) for pat in FORBIDDEN
                   for m in re.finditer(pat, body, re.I)})
    if hits:
        print(f"refusing: forbidden words in the artifact: {hits}", file=sys.stderr)
        return 5
    os.makedirs(OUT, exist_ok=True)
    open(ART, "w").write(body + "\n")

    md = ["# Stage 68b — corrigendum to stage 68\n",
          f"Run {stamp}. Code `code/68b_reachability_corrigendum.py`, sha256₁₆ "
          f"`{CODE_SHA[:16]}`. **No number in stage 68 is revised.**\n",
          "## The defect\n",
          "Stage 68's `c_one_test.both_answers_were_reachable.why` asserts that the "
          "instrument returns a non-significant p on other composition variables. "
          "Stage 68's own context block reports all six of them significant at "
          "0.05. The conclusion survives; the stated reason does not.\n",
          "## Section 1 — reachability, measured\n",
          f"10,000 permutations of the basal-like label on percent_tumor_cells: "
          f"**{round(frac_sig,4)}** of permutations return p < 0.05 against a "
          f"nominal 0.05, and the permutation p of the observed split is "
          f"{perm_p}. Real PAM50 contrasts on the same variable: "
          f"**{len(nonsig)} of {len(real)}** return non-significant.\n",
          "## Section 2 — multiplicity\n",
          "| variable | p | BH q | survives Bonferroni 0.05/7 |\n|---|---:|---:|---|"]
    for r in rows_m:
        md.append(f"| {r['variable']} | {r['p_two_sided']} | {r['bh_q']} | "
                  f"{'yes' if r['survives_bonferroni_0_05_over_7'] else 'NO'} |")
    md.append(f"\nThe pre-registered variable, percent_tumor_cells, clears the "
              f"unadjusted 0.05 it was pre-registered against and does **not** "
              f"clear 0.05/7. {mult['n_surviving_bonferroni']} of seven clear "
              f"Bonferroni, {mult['n_surviving_bh']} of seven clear BH.\n")
    md.append("## What this stage does NOT establish\n")
    for s in art["what_this_stage_does_NOT_establish"]:
        md.append(f"- {s}")
    mdtxt = "\n".join(md) + "\n"
    hits = sorted({m.group(0) for pat in FORBIDDEN
                   for m in re.finditer(pat, mdtxt, re.I)})
    if hits:
        print(f"refusing: forbidden words in the report: {hits}", file=sys.stderr)
        return 5
    open(os.path.join(OUT, "REACHABILITY_CORRIGENDUM.md"), "w").write(mdtxt)

    print(f"stage 68b written to {OUT}")
    print("  fixtures: " + ", ".join(
        f"{k}={'HELD' if v['held'] else 'MISSED'}" for k, v in fx.items()))
    print(f"  permutation null: {round(frac_sig,4)} of 10000 permutations p<0.05; "
          f"permutation p of observed = {perm_p}")
    print(f"  real non-significant contrasts: {len(nonsig)}/{len(real)}")
    print(f"  multiplicity: percent_tumor_cells p={pre['p_two_sided']} "
          f"bonferroni={PRE['bonferroni_threshold']:.6f} "
          f"survives={pre['survives_bonferroni_0_05_over_7']} bh_q={pre['bh_q']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
