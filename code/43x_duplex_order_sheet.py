#!/usr/bin/env python3
"""
Stage 43x - render a stage 43 duplex artifact as a synthesis order sheet.

Usage: python3 code/43x_duplex_order_sheet.py <DUPLEX_ARM0.json> [out.md]

Emits one row per strand, in the form an oligonucleotide synthesis order takes,
with the caveats that must travel with it. It adds nothing: every field is read
from the artifact. A duplex whose gene is recorded as a design failure is NOT
rendered, and the sheet says so.
"""
import json
import os
import re
import sys

FORBIDDEN_FIELD = re.compile(
    r"(efficacy|potency|ic50|ec50|predicted|probability|expected_knockdown)", re.I)

HEADER = """# siRNA synthesis order sheet — G8 Arm 0 calibration

**Read before ordering.**

- These sequences are **designed candidates**. Nothing here has been synthesised,
  transfected or assayed, and **no activity is predicted** for any of them: the
  published design rules were applied as filters, not as a model (refusal 56).
- **Novelty is not claimed.** No sequence-level search and no patent search has been
  performed in this programme. The only available statement is *we did not search*
  (refusal 54, gap G13).
- **Specificity is partial.** The checks behind this sheet are **exact-match only**
  over the GENCODE transcriptome: the full 19-mer and its four 16-nt windows. An
  alignment-based off-target screen admitting mismatches and gaps has **not** been
  run (gap G16), and seed-level partial complementarity — the dominant off-target
  mechanism in RNA interference — is invisible to an exact-match check.
- Any **non-coding locus** listed against a duplex shares at least 16 contiguous
  nucleotides with it. Those loci are not excluded, and whether they are transcribed
  in HCC1937 has **not** been measured (gap G17).
- The **non-targeting control below is designed, not validated.** A commercially
  validated non-targeting control must be run beside it, never instead of it.
- Chemistry is deliberately plain: unmodified ribonucleotides, 2'-deoxythymidine 3'
  overhangs, no 2'-O-methyl or 2'-fluoro patterning. The reason is in the artifact.
"""


def main(path, out=None):
    a = json.load(open(path))
    L = [HEADER, f"Artifact: `{path}`", f"Filter stack: **{a['stack']}**"
         + ("  (post-hoc; see the amendments in the artifact)"
            if a.get("stack_is_post_hoc") else "  (pre-registered)"), ""]
    rows = []
    skipped = []
    for g in a["genes"]:
        if not g["duplexes"]:
            skipped.append(f"{g['gene_symbol']} — {g['status']}")
            continue
        for d in g["duplexes"]:
            mc = d.get("measured_isoform_coverage")
            rows.append((d, g, mc))
    if rows:
        L += ["## Strands to synthesise", "",
              "| duplex | role | strand | sequence 5'→3' | 3' overhang | nt |",
              "|---|---|---|---|---|---:|"]
        for d, g, mc in rows:
            for nm, seq, ov in (("sense", d["sense_rna_19_5to3"],
                                 d["sense_overhang_3p"]),
                                ("guide (antisense)", d["guide_rna_19_5to3"],
                                 d["guide_overhang_3p"])):
                L.append(f"| {d['duplex_id']} | {d['role']} | {nm} | "
                         f"`{seq}` | {ov} | {len(seq) + 2} |")
        L += ["", "## What is known about each duplex", "",
              "| duplex | gene | site on scaffold | GC | isoform coverage | "
              "other coding genes | non-coding loci sharing 16+ nt |",
              "|---|---|---|---:|---:|---|---|"]
        for d, g, mc in rows:
            L.append(
                f"| {d['duplex_id']} | {d['gene_symbol']} "
                f"(`{d['scaffold_transcript']}`) | "
                f"{d['target_site_1based_on_scaffold'][0]}–"
                f"{d['target_site_1based_on_scaffold'][1]} | "
                f"{d['gc_fraction']:.3f} | "
                f"{(str(mc[0]) + ' of ' + str(mc[1])) if mc else 'not recorded'}"
                f" | {', '.join(d['other_protein_coding_genes_matched']) or 'none'}"
                f" | {', '.join(d['noncoding_locus_matches']) or 'none'} |")
        _m = min(len(r[0]["noncoding_locus_matches"]) for r in rows)
        cleanest_all = [r for r in rows
                        if len(r[0]["noncoding_locus_matches"]) == _m]
        cleanest = cleanest_all[0]
        full = [r for r in rows if r[2] and r[2][0] == r[2][1]]
        # If stage 43t has split the matches, show WHICH matter: a perfect
        # 19-nt complement implies cleavage of that transcript; a 16-of-19
        # partial match does not. The design artifact records both in one
        # field, which hides the distinction.
        msp = os.path.join(os.path.dirname(os.path.abspath(path)),
                           "MATCH_SPLIT.json")
        split = None
        if os.path.isfile(msp):
            split = json.load(open(msp))
            L += ["", "## Which matches imply cleavage", "",
                  "A **perfect 19-nt complement** to a transcript implies "
                  "slicer-mediated cleavage of it, so that locus is a "
                  "presumptive **second target**. A 16-of-19 partial match "
                  "does not imply cleavage. Of the "
                  f"{split['n_union_perfect_19nt'] + split['n_union_partial_16nt_only']}"
                  f" loci this set matches, **{split['n_union_perfect_19nt']} "
                  "are perfect complements** and "
                  f"{split['n_union_partial_16nt_only']} are partial.", "",
                  "| duplex | perfect 19-nt | 16-nt only |",
                  "|---|---:|---:|"]
            for d, _g, _mc in rows:
                e = split["per_duplex"].get(d["duplex_id"], {})
                L.append(f"| {d['duplex_id']} | {e.get('n_perfect_19nt','?')} "
                         f"| {e.get('n_partial_16nt_only','?')} |")
            zero = [k for k, v in split["per_duplex"].items()
                    if not v["n_perfect_19nt"] and not v["n_partial_16nt_only"]]
            L += ["", f"**{len(zero)} duplexes match nothing at all**: "
                  + ", ".join(f"`{z}`" for z in zero)
                  + ". If gap G17 cannot be discharged before a plate is run, "
                    "these are the duplexes whose interpretation does not "
                    "depend on it.", ""]
        L += ["", "## The trade-off to weigh before ordering", "",
              "Isoform coverage and other-locus promiscuity pull against each "
              "other, because the stretches of a transcript shared by all its "
              "isoforms are also the stretches its processed pseudogenes "
              "reproduce. In this set:", ""]
        for d, g, mc in rows:
            L.append(f"- `{d['duplex_id']}`: coverage "
                     f"{(str(mc[0]) + '/' + str(mc[1])) if mc else '?'}, "
                     f"{len(d['noncoding_locus_matches'])} other loci "
                     f"sharing 16+ nt")
        L += ["",
              f"**Coverage is measured. Whether those loci are transcribed in "
              f"HCC1937 is not** (gap G17), and it cannot be measured with the "
              f"expression table currently in hand, which covers "
              f"protein-coding genes only. So this set trades a measured "
              f"deficiency for an unmeasured risk, which is the right "
              f"direction only if G17 is discharged first.", "",
              "**Cleanest reagents here** (fewest other-locus matches): "
              + ", ".join(f"`{r[0]['duplex_id']}`" for r in cleanest_all)
              + f" — {_m} other loci sharing 16 or more nucleotides"
              f". {len(full)} of {len(rows)} duplexes occur in **every** "
              "protein-coding isoform of their gene.", "",
              "Read that last count per gene, not absolutely: a gene with no "
              "window shared by all its isoforms cannot reach full coverage at "
              "all, and for ALDOA the measured maximum anywhere in the "
              "transcript is **12 of 13** "
              "(`results/43_coverage_profile/`). A duplex at its gene's "
              "measured maximum is at the ceiling the sequence allows, not "
              "short of one.", "",
              "## What is NOT known about each duplex", ""]
        # Refusal 53's consumer rule, RUN here rather than asserted: every
        # duplex is checked, not the first, and a value where an empty field
        # belongs - or a missing _source - stops the sheet being written.
        EMPTY = ("expected_activity", "measured_knockdown",
                 "required_suppression_depth")
        viol = []
        for d, _g, _mc in rows:
            for k in EMPTY:
                if d.get(k) is not None:
                    viol.append(f"{d['duplex_id']}.{k} = {d[k]!r}")
                if k + "_source" not in d:
                    viol.append(f"{d['duplex_id']}.{k}_source ABSENT")
            if d.get("novelty_status") != "not searched":
                viol.append(f"{d['duplex_id']}.novelty_status = "
                            f"{d.get('novelty_status')!r}")
            for k in d:
                if FORBIDDEN_FIELD.search(k):
                    viol.append(f"{d['duplex_id']}: forbidden field name {k}")
        if viol:
            sys.stderr.write(
                "REFUSED (exit 4): this artifact does not satisfy the "
                "empty-field contract, so no order sheet is written:\n  "
                + "\n  ".join(viol) + "\n")
            sys.exit(4)
        L += [f"Checked on **all {len(rows)}** duplexes above, not on one: "
              "each carries these fields empty, by name, with its source "
              "stated.", ""]
        d0 = rows[0][0]
        for k in EMPTY:
            L.append(f"- `{k}`: **null** on every duplex — {d0[k + '_source']}")
        L.append(f"- `novelty_status`: **{d0['novelty_status']}** on every "
                 "duplex")
        L.append("")
    n = a.get("non_targeting_control")
    if n:
        L += ["## Non-targeting control", "",
              "| duplex | strand | sequence 5'→3' | 3' overhang |",
              "|---|---|---|---|",
              f"| {n['duplex_id']} | sense | `{n['sense_rna_19_5to3']}` | "
              f"{n['sense_overhang_3p']} |",
              f"| {n['duplex_id']} | guide | `{n['guide_rna_19_5to3']}` | "
              f"{n['guide_overhang_3p']} |", "",
              f"- {n['caveat']}", ""]
    if skipped:
        L += ["## Genes with nothing to order", ""]
        L += [f"- {s}" for s in skipped]
        L.append("")
    L += ["## Controls that must be on the plate, and are not oligonucleotides", ""]
    L += [f"- {c}" for c in a["controls_still_required"]]
    L += ["", "## Before any bench work", ""]
    L += [f"- {c}" for c in a["before_any_bench_work"]]
    L.append("")
    text = "\n".join(L)
    if out:
        with open(out, "w") as fh:
            fh.write(text)
        print(f"wrote {out}")
    else:
        print(text)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.stderr.write("usage: 43x_duplex_order_sheet.py <json> [out.md]\n")
        sys.exit(2)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
