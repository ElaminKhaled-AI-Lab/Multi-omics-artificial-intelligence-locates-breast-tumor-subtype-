#!/usr/bin/env python3
"""
Stage 43u - re-derive the PRE-REGISTERED stack's per-rule attrition, so the
figures quoted for it are reproducible from this repository.

Why this exists. The pre-registered artifact,
`results/43_duplex_arm0/DUPLEX_ARM0.json`, records only `candidate_sites_examined`
and `admissible_candidates`. The per-rule attrition table was added to the
instrument at stack a2. So the figures 457 of 483, 350 of 360 and 989 of 999 -
quoted in ARCHITECTURE.md refusal 59, in DECISION_LOG.md and in the version-line
narrative - came from a scratch re-derivation that never entered the repository.
A number quoted in a governing document and recoverable from nothing in the
repository is a dangling figure, which is the same defect refusal 60 names for a
dangling code digest. An adversarial review of this stage caught it.

This script re-derives those counts by importing the FROZEN pre-registered
instrument, `code/_frozen/43_duplex_design.prereg.py`, and applying its own rule
functions and constants in its own order. It writes an ADDITIVE file beside the
artifact; it does not touch the artifact, whose digest stays 5e54a80befbc9891.

It also records the contradiction the review found: that artifact's rule table
says the seed-complement count "is used only to rank candidates within this run",
while the run it describes used it as an ADMISSION CUT.

Exit 2 on a missing input, 3 if the output exists.
"""

import hashlib
import importlib.util
import json
import os
import re
import shutil
import sys
from collections import OrderedDict

STAGE_DIR = "results/43_duplex_arm0"
FROZEN = "code/_frozen/43_duplex_design.prereg.py"


def die(code, msg):
    sys.stderr.write(f"REFUSED (exit {code}): {msg}\n")
    sys.exit(code)


def main():
    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT is unset or not a directory")
    me = os.path.abspath(__file__)
    frozen = os.path.join(root, FROZEN)
    art = os.path.join(root, STAGE_DIR, "DUPLEX_ARM0.json")
    for p in (frozen, art):
        if not os.path.isfile(p):
            die(2, f"required input absent: {p}")
    out_p = os.path.join(root, STAGE_DIR, "PREREG_ATTRITION.json")
    if os.path.exists(out_p):
        die(3, f"{out_p} already exists")

    spec = importlib.util.spec_from_file_location("prereg", frozen)
    d = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d)

    ref = os.path.join(os.path.dirname(root.rstrip("/")), "reference")
    names, genes, symbols, biotypes, seqs = d.load_transcriptome(
        os.path.join(ref, "transcriptome.fa.gz"))
    tx = {"names": names, "genes": genes, "symbols": symbols,
          "biotypes": biotypes, "seqs": seqs}
    uniprot = d.load_uniprot(os.path.join(ref, "human_proteome.fasta.gz"),
                             set(d.ARM0_GENES))
    bg = d.Background(seqs, symbols)
    counts = d.hexamer_counts(bg.big)
    import numpy as np
    med = float(np.median(counts))

    per_gene = {}
    for sym, ensg in d.ARM0_GENES.items():
        idx = [i for i in range(len(genes)) if genes[i] == ensg]
        pc = [i for i in idx if biotypes[i] == "protein_coding"]
        up = {a: s for a, s in uniprot[sym]}
        agree = []
        for i in pc:
            o = d.longest_orf(seqs[i])
            if o and o[2] in up.values():
                agree.append((len(seqs[i]), i, o))
        agree.sort(key=lambda r: -r[0])
        _, sc_i, orf = agree[0]
        scaf = seqs[sc_i]
        lo = orf[0] + d.CDS_OFFSET_NT
        hi = orf[1] - 3 - d.DUPLEX_LEN + 1
        sites = list(range(lo, hi))
        pc_names = [names[i] for i in pc]
        pc_seqs = {names[i]: seqs[i] for i in pc}
        longest = max(len(s) for s in pc_seqs.values())
        tier2 = [n for n in pc_names
                 if len(pc_seqs[n]) >= d.TIER2_LENGTH_FRACTION * longest]

        def attempt(iso_set):
            att = OrderedDict()
            reached_spec = 0
            adm = 0

            def bump(k):
                att[k] = att.get(k, 0) + 1

            for p in sites:
                t = scaf[p:p + d.DUPLEX_LEN]
                if "N" in t:
                    bump("has_ambiguous_base")
                    continue
                rules, _m = d.compositional_rules(t)
                dead = None
                for k in ("gc_window", "no_homopolymer_run",
                          "no_inverted_repeat", "asym_guide_5p_weak",
                          "asym_sense_5p_strong", "asym_differential_au"):
                    if not rules[k]:
                        dead = k
                        break
                if dead:
                    bump(dead)
                    continue
                if [n for n in iso_set if t not in pc_seqs[n]]:
                    bump("isoform_complete")
                    continue
                if counts[d.hex_code(t[12:18])] >= med:
                    bump("scf_below_median")
                    continue
                reached_spec += 1
                g19 = bg.genes_matching(t, stop_after=1)
                if g19 != {sym}:
                    bump("unique_19mer")
                    continue
                oth = set()
                for a in range(d.DUPLEX_LEN - 16 + 1):
                    oth |= bg.genes_matching(t[a:a + 16], stop_after=1)
                oth.discard(sym)
                if oth:
                    bump("no_16mer_other_gene")
                    continue
                adm += 1
            comp = sum(att.get(k, 0) for k in
                       ("gc_window", "no_homopolymer_run",
                        "no_inverted_repeat", "asym_guide_5p_weak",
                        "asym_sense_5p_strong", "asym_differential_au"))
            return {"sites_examined": len(sites),
                    "removed_by_the_six_compositional_rules": comp,
                    "sites_that_reached_the_specificity_stage": reached_spec,
                    "admissible": adm,
                    "attrition_in_rule_order": dict(att)}

        per_gene[sym] = {"scaffold": names[sc_i],
                         "isoform_tier_1": attempt(pc_names),
                         "isoform_tier_2": attempt(tier2)}
        sys.stderr.write(f"  {sym}: {per_gene[sym]['isoform_tier_2']}\n")

    out = {
        "stage": "43u_prereg_attrition",
        "what_this_is":
            "the per-rule attrition of the PRE-REGISTERED stack, re-derived "
            "from its frozen instrument because the artifact it describes "
            "records only examined and admissible counts. Additive: "
            "DUPLEX_ARM0.json in this directory is untouched and its digest "
            "remains 5e54a80befbc9891.",
        "frozen_instrument": {"path": FROZEN,
                              "sha256_16": hashlib.sha256(
                                  open(frozen, "rb").read()
                              ).hexdigest()[:16]},
        "figures_this_makes_reproducible":
            "the counts 457 of 483 (RPL9), 350 of 360 (RPS14) and 989 of 999 "
            "(ALDOA) quoted in ARCHITECTURE.md refusal 59, in DECISION_LOG.md "
            "and in the version-line narrative are the "
            "`removed_by_the_six_compositional_rules` entries below. Before "
            "this file they were recoverable from nothing in the repository.",
        "contradiction_recorded_in_the_artifact_this_describes":
            "DUPLEX_ARM0.json's rule table says of scf_below_median that the "
            "count 'is used only to rank candidates within this run'. The "
            "run it describes used it as an ADMISSION CUT, and the "
            "`scf_below_median` entries below are the sites it removed. The "
            "artifact is immutable, so the correction lives here and in "
            "INSTRUMENT.txt beside it.",
        "per_gene": per_gene,
    }
    body = json.dumps(out, indent=2)
    with open(out_p, "w") as fh:
        fh.write(body + "\n")
    shutil.copy2(me, os.path.join(root, STAGE_DIR, os.path.basename(me)))
    print(json.dumps({"artifact": out_p,
                      "sha256_16": hashlib.sha256(
                          body.encode()).hexdigest()[:16],
                      "compositional_removals": {
                          k: v["isoform_tier_2"][
                              "removed_by_the_six_compositional_rules"]
                          for k, v in per_gene.items()},
                      "reached_specificity": {
                          k: v["isoform_tier_2"][
                              "sites_that_reached_the_specificity_stage"]
                          for k, v in per_gene.items()}}, indent=2))


if __name__ == "__main__":
    main()
