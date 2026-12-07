#!/usr/bin/env python3
"""Project 2, stage 23b - render Gate C-S's verdict artifact as a readable report.
Reads only; writes results/23_gate_cs/GATE_CS.md. No computation, no judgement."""
import json, os, sys

def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    d = os.path.join(root, "results", "23_gate_cs")
    r = json.load(open(os.path.join(d, "GATE_CS_VERDICT.json")))
    L = []
    A = L.append
    A("# Gate C-S — the model-class gate on survival as time-to-event\n")
    A(f"Run {r['generated']}. Criteria fixed by {r['criteria_fixed_by']}.\n")
    A(f"**Verdict: {r['gate_C_S']['verdict']}**\n")
    c = r["cohort"]
    A(f"Cohort {c['evaluable']} of {c['harmonised']} harmonised patients evaluable for "
      f"time-to-event, **{c['events']} events**, {c['censored']} censored. "
      f"Five folds grouped by tissue source site, whole sites held out.\n")
    A("Bars, each read at runtime from the p99 of the no-signal null computed at its own "
      "covariate width and selection rule:\n")
    A("| width | bar |")
    A("|---|---:|")
    for k, v in r["cs_bars"].items(): A(f"| {k} | {v} |")
    A(f"\n{r['bar_rule']} {r['bar_provenance']}\n")
    A("## CS-0 admissibility\n")
    a0 = r["CS_0_admissibility"]
    A(f"{a0['established_by']}\n")
    A("Supporting diagnostic — each modality's unsupervised leading axis, scored directly "
      "against the outcome:\n")
    A("| modality | leading-axis Harrell's C |")
    A("|---|---:|")
    for k, v in a0["leading_axis_harrell_c"].items(): A(f"| {k} | {v} |")
    A(f"\n{a0['reading']}\n")
    A(f"**{a0['verdict']}**\n")
    A("## CS-1 resolution — the positive control\n")
    a1 = r["CS_1_resolution"]
    A(f"{a1['control']}; both present for {a1['patients_with_both']} patients.\n")
    A(f"Pooled out-of-fold Harrell's C **{a1['harrell_c']}** against the bar {a1['bar']} → "
      f"**{a1['verdict']}**.\n")
    A(f"{a1['bar_source']}\n")
    A(f"{a1['consequence']}\n")
    A("## CS-2 the model-class question\n")
    a2 = r["CS_2_model_class"]
    A(f"{a2['criterion']}\n")
    A("| baseline | Harrell's C | its bar | status |")
    A("|---|---:|---:|---|")
    bars = a2.get("bar_applied_to_each", {})
    st = a2.get("status_of_each", {})
    for k, v in a2["baselines"].items():
        b = bars.get(k)
        A(f"| {k} | {v if v is not None else 'no value'} | "
          f"{b if b is not None else '—'} | {st.get(k, '—')} |")
    A(f"\nBest **estimable** simple omics baseline "
      f"**{a2.get('best_estimable_simple_omics_baseline')} = "
      f"{a2.get('best_harrell_c')}**. Above their own bar: "
      f"{', '.join(a2['baselines_above_their_bar']) or 'none'}. Not estimable: "
      f"{', '.join(a2.get('baselines_not_estimable', [])) or 'none'}.\n")
    A(f"{a2['estimability_rule']}\n")
    fd = a2.get("fit_diagnostics", {})
    bad = {k: v for k, v in fd.items() if v.get("non_converged")}
    if bad:
        A("Fits that did not converge, with the diagnostics that say so:\n")
        A("| baseline | folds not converged | max abs coefficient | max gradient norm | patients scored |")
        A("|---|---:|---:|---:|---:|")
        for k, v in bad.items():
            A(f"| {k} | {v['non_converged']}/{v['folds_fitted']} | {v['max_abs_coef']} | "
              f"{v['max_gradient_norm']:.3g} | {v['patients_scored']} |")
        A("")
    A(f"**CS-2: {a2['verdict']}**\n")
    A("## CS-3 power declaration\n")
    a3 = r["CS_3_power_declaration"]
    A("| null | draws | mean | sd | p95 | p99 | max |")
    A("|---|---:|---:|---:|---:|---:|---:|")
    for k, v in a3["no_signal_null_screened_single"].items():
        A(f"| no signal, {k} (10 screened from 5000) | {v['draws']} | {v['mean']} | {v['sd']} | "
          f"{v['p95']} | {v['p99']} | {v['max']} |")
    for k, v in a3["no_signal_null_concatenation_fixed_optimiser"].items():
        A(f"| no signal, {k} ({v['events_per_variable']} events/variable) | {v['draws']} | "
          f"{v['mean']} | {v['sd']} | {v['p95']} | {v['p99']} | {v['max']} |")
    for k, v in a3["no_signal_null_fixed_width"].items():
        A(f"| no signal, {k} | {v['draws']} | {v['mean']} | {v['sd']} | {v['p95']} | "
          f"{v['p99']} | {v['max']} |")
    p = a3["outcome_permutation_null"]
    A(f"| outcome permutation, real expression | {p['draws']} | {p['mean']} | {p['sd']} | "
      f"{p['p95']} | {p['p99']} | {p['max']} |")
    A(f"\n{a3['stage22c_concatenation_null_superseded']}\n")
    A(f"Every bar is the p99 of its own null: **{a3['bars_are_the_nulls_own_p99']}**. The "
      f"concatenation bar sits at or above the outcome-permutation p99: "
      f"**{a3['concat_bar_at_or_above_permutation_p99']}**.\n")
    ic = a3.get("instrument_validation_in_this_run", {})
    inu = a3.get("instrument_validation_in_the_null_run", {})
    A(f"Estimators validated before use, in this run and in the null run. Our own first-order "
      f"condition: gradient norm **{ic.get('our_gradient_norm')}** against a tolerance of "
      f"{ic.get('gradient_tolerance')} — evidence that depends on no other software. Agreement "
      f"with {ic.get('reference')}: coefficients {ic.get('max_abs_coef_difference')}, "
      f"concordance {ic.get('max_abs_concordance_difference')}. Verdict "
      f"**{ic.get('verdict')}**; in the null run, **{inu.get('verdict')}**.\n")
    A("## CS-4 leakage diagnostic\n")
    a4 = r["CS_4_leakage"]
    A(f"Random split {a4['random_split_c']} against site-grouped {a4['site_grouped_c']} "
      f"(gap {a4['gap']:+}). Fold membership alone **{a4['fold_membership_alone_c']}**.\n")
    A(f"{a4['reading']}\n")
    A("## CS-5 arithmetic\n")
    a5 = r["CS_5_arithmetic"]
    A("| fold | n | events |")
    A("|---|---:|---:|")
    for k, v in a5["events_per_fold"].items(): A(f"| {k} | {v['n']} | {v['events']} |")
    A(f"\n{a5['events']} events in total. Events per variable: single modality "
      f"**{a5['events_per_variable_single']}**, concatenation "
      f"**{a5['events_per_variable_concat']}**. k was set from {a5['k_set_from']}.\n")
    A("## What this verdict permits\n")
    g = r["gate_C_S"]
    A(f"{g['meaning']}\n")
    if "condition_on_any_PASS" in g: A(f"{g['condition_on_any_PASS']}\n")
    A("Not permitted:\n")
    for x in g["not_permitted"]: A(f"- {x}")
    A(f"\n{r['imputation']}\n")
    A(f"{r['rppa_caveat']} {r['null_pipeline_note']}\n")
    am = {k: v for k, v in r.items() if k.startswith("AMENDMENT_")}
    if am:
        A("## Amendments to this artifact\n")
        A("Additive only. Nothing above is edited away; each entry says what was wrong and what "
          "the correct value is.\n")
        for k, v in am.items():
            A(f"**{k}**\n")
            for kk, vv in v.items():
                A(f"- *{kk}*: {vv}")
            A("")
    p = os.path.join(d, "GATE_CS.md")
    open(p, "w").write("\n".join(L) + "\n")
    print("written:", p)
    return 0

if __name__ == "__main__":
    sys.exit(main())
