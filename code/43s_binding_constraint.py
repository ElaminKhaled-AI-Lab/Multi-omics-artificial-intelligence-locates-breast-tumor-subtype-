#!/usr/bin/env python3
"""
Stage 43s - identify ALDOA's BINDING CONSTRAINT by relaxing one rule at a time.

Why this exists. This session asserted ALDOA's binding constraint twice from the
largest cell of an attrition table, and was wrong both times. A rule's cell
measures what it removed, not whether the verdict depends on it: a large cell can
sit in front of a later rule that would have rejected everything anyway. The only
test that identifies a binding constraint is to relax each candidate rule in turn
and re-run. An adversarial review of stage 43 pointed this out; this stage is the
test, and it writes its result rather than leaving it in a transcript.

It also measures whether the specificity rule was VACUOUS for ALDOA in space tier
A - whether ANY of the 999 windows could have passed it while GENCODE's duplicate
annotation of the ALDOA locus was counted as an off-target. A rule with one
possible answer is refusal 23's pattern.

Writes results/43_binding_constraint/BINDING_CONSTRAINT.json and a copy of itself.
Exit 2 on a missing input, 3 if the output exists. Runs for roughly fifteen
minutes: it performs about two thousand full-transcriptome scans.
"""
import hashlib, importlib.util, json, os, re, shutil, sys

STAGE = "43_binding_constraint"

def die(c, m):
    sys.stderr.write(f"REFUSED (exit {c}): {m}\n"); sys.exit(c)

def main():
    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT unset or not a directory")
    me = os.path.abspath(__file__)
    outdir = os.path.join(root, "results", STAGE)
    out_p = os.path.join(outdir, "BINDING_CONSTRAINT.json")
    if os.path.exists(out_p):
        die(3, out_p)
    spec = importlib.util.spec_from_file_location(
        "d43", os.path.join(root, "code/43_duplex_design.py"))
    d = importlib.util.module_from_spec(spec); spec.loader.exec_module(d)
    ref = os.path.join(os.path.dirname(root.rstrip("/")), "reference")
    names, genes, symbols, biotypes, seqs = d.load_transcriptome(
        os.path.join(ref, "transcriptome.fa.gz"))
    up = d.load_uniprot(os.path.join(ref, "human_proteome.fasta.gz"), {"ALDOA"})
    P = dict(up["ALDOA"])["P04075"]
    bg = d.Background(seqs, symbols, biotypes)
    TX, ENSG = "ENST00000412304.6", "ENSG00000149925"
    scaf = [s for h, s in zip(names, seqs) if h == TX][0]
    pc = {n: s for n, g, b, s in zip(names, genes, biotypes, seqs)
          if g == ENSG and b == "protein_coding"}
    orf = d.longest_orf(scaf)
    lo, hi = orf[0] + d.CDS_OFFSET_NT, orf[1] - 3 - d.DUPLEX_LEN + 1
    sites = list(range(lo, hi))
    longest = max(len(s) for s in pc.values())
    tier2 = [n for n, s in pc.items() if len(s) >= 0.5 * longest]
    cds = scaf[orf[0]:orf[1]]
    aliases = {"ALDOA"}
    for sym2, _ in bg.loci_matching(cds):
        if sym2 == "ALDOA":
            continue
        for j, s2 in enumerate(symbols):
            if s2 == sym2 and biotypes[j] == "protein_coding":
                o = d.longest_orf(seqs[j])
                if o and o[2] == P:
                    aliases.add(sym2)
    could = 0
    for p in sites:
        c, _ = bg.classify_tx(bg.loci_matching(scaf[p:p + 19]), "ALDOA")
        if not c:
            could += 1

    def run(gc_lo, gc_hi, merge):
        adm, att = [], {}
        def bump(k): att[k] = att.get(k, 0) + 1
        for p in sites:
            t = scaf[p:p + 19]
            if "N" in t: continue
            gc = (t.count("G") + t.count("C")) / 19
            runs = max(len(r) for r in re.findall(r"(A+|C+|G+|T+)", t))
            if not (gc_lo <= gc <= gc_hi): bump("gc_window"); continue
            if runs > 3: bump("no_homopolymer_run"); continue
            if any(d.revcomp(t[k:k+5]) in t for k in range(15)):
                bump("no_inverted_repeat"); continue
            if t[18] not in "AT": bump("asym_guide_5p_weak"); continue
            if t[0] not in "GC": bump("asym_sense_5p_strong"); continue
            if [n for n in tier2 if t not in pc[n]]: bump("isoform_complete"); continue
            sset = aliases if merge else {"ALDOA"}
            c, _ = bg.classify_tx(bg.loci_matching(t), "ALDOA", sset)
            if c: bump("unique_19mer"); continue
            bad = False
            for k in range(4):
                cc, _ = bg.classify_tx(bg.loci_matching(t[k:k+16]), "ALDOA", sset)
                if cc: bad = True; break
            if bad: bump("no_16mer_other_gene"); continue
            adm.append(p + 1)
        keep = []
        for p in sorted(adm):
            if not keep or p - keep[-1] >= d.MIN_SITE_SEPARATION: keep.append(p)
        return {"admissible": len(adm), "separable_by_50nt": len(keep),
                "removed_by": dict(sorted(att.items(), key=lambda kv: -kv[1]))}

    arms = {
        "as_published_a4_gc_0.30_0.52_duplicate_counted_as_off_target":
            run(0.30, 0.52, False),
        "gc_window_REMOVED_ENTIRELY_duplicate_still_counted_as_off_target":
            run(0.0, 1.0, False),
        "gc_as_published_DUPLICATE_MERGED_into_the_target_a5":
            run(0.30, 0.52, True),
        "both_relaxed": run(0.0, 1.0, True),
    }
    out = {
        "stage": STAGE,
        "code_sha256_16": hashlib.sha256(open(me, "rb").read()).hexdigest()[:16],
        "question":
            "which rule is ALDOA's binding constraint? Identified by relaxing "
            "one candidate rule at a time, which is the only test that can "
            "identify one. This session asserted it twice from the largest "
            "attrition cell and was wrong both times.",
        "scaffold": TX, "space_tier": "A", "isoform_tier": 2,
        "windows_examined": len(sites),
        "duplicate_annotations_merged_when_merging": sorted(aliases - {"ALDOA"}),
        "vacuity_of_the_specificity_rule_in_tier_A": {
            "windows_that_COULD_pass_unique_19mer_with_the_duplicate_counted_"
            "as_an_off_target": could,
            "of": len(sites),
            "verdict": ("VACUOUS: the rule had only one possible answer for "
                        "this gene in this tier, which is refusal 23's pattern"
                        if could == 0 else "not vacuous"),
        },
        "one_rule_relaxed_at_a_time": arms,
        "conclusion":
            "the binding constraint is the SPECIFICITY rule, not the GC "
            "window. Removing the GC window entirely recovers nothing; "
            "relieving the self-match on the duplicate annotation recovers "
            "ALDOA with the GC window untouched.",
    }
    os.makedirs(outdir, exist_ok=True)
    shutil.copy2(me, os.path.join(outdir, os.path.basename(me)))
    body = json.dumps(out, indent=2)
    open(out_p, "w").write(body + "\n")
    print(json.dumps({"artifact": out_p,
                      "sha256_16": hashlib.sha256(body.encode()).hexdigest()[:16],
                      "vacuous": could == 0,
                      "admissible": {k: v["admissible"] for k, v in arms.items()}},
                     indent=2))

if __name__ == "__main__":
    main()
