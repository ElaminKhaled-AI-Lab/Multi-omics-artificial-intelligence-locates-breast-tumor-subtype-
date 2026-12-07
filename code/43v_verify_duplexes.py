#!/usr/bin/env python3
"""
Stage 43v - independent verification of a stage 43 duplex artifact.

Deliberately does NOT import code/43_duplex_design.py. It re-derives every
sequence-level claim from the GENCODE FASTA directly, so a shared bug in the
designer cannot pass both. Usage:

    python3 code/43v_verify_duplexes.py results/43_duplex_arm0_a2/DUPLEX_ARM0.json

Exit 0 if every check passes, 1 otherwise. For each duplex it also reports
whether the site would satisfy the ORIGINAL pre-registered specificity rule -
no other locus at all, coding or not - which stack a1's amendment A1.3
relaxed.

History, kept because two of three defects found by this verifier were in the
verifier itself and the third was not.

1. It compared a GC fraction the artifact rounds to four decimal places
   against a 1e-9 tolerance. Its own defect.
2. It asserted the pre-registered uniqueness rule against an artifact from a
   stack whose rule is biotype-split. Its own defect. The prereg rule is now
   reported separately instead of asserted.
3. It asserted presence in ALL protein-coding isoforms against an artifact
   recording isoform tier 2, and the RPL9 duplexes failed. Naming the tier
   fixes the check, but the finding underneath is real and belongs to the
   designer: for RPL9 the tier-2 requirement set contains only the scaffold
   transcript itself, because no other protein-coding isoform reaches half
   the scaffold's length, so the criterion reduces to a tautology and
   `isoform_complete: true` records a test with no content. This verifier
   therefore reports measured isoform COVERAGE for every duplex and flags a
   vacuous criterion in capitals, whatever the artifact claims.

4. It attributed biotype at GENE level, so it failed stack a4 on TIPIN and
   SNHG14 - the same coarse-attribution error that amendment A4.1 had just
   repaired in the designer, made independently in this file. Two instruments
   written in one session, the same mistake in both, which is why refusal 61
   is a general rule and not a note about one bug. Its own defect.
5. It computed each duplex's isoform coverage, printed it, and never compared
   it to the recorded value, so a deliberately misreported coverage passed 96
   of 96 checks. Found by the tamper test, not by reading. Its own defect.

6. Having added check 5, it counted that check as a PASS on artifacts from
   stacks that predate the field it reads, so stack a2 scored "117 of 117"
   with one check per duplex that could not fail. Refusal 23's pattern, in
   this verifier, found by reading its own output. A check whose precondition
   is absent is now reported as NOT APPLICABLE and excluded from the
   denominator. Its own defect.

7. It was taught about duplicate annotations in the coding-hit check and NOT
   in the bookkeeping check that compares the recorded non-coding match list
   against what it finds, so all four ALDOA duplexes failed on AC093512.2 -
   the locus the artifact correctly excludes as the target itself. The same
   alias blindness in two places in one file, one of them fixed. Its own
   defect.

So of seven defects this verifier has surfaced, SIX were its own. That is the
expected ratio for an instrument pointed at a careful artifact, and it is the
reason the tamper test below is not optional: an instrument that cannot be
shown to fail is indistinguishable from one that always passes.

A verifier that reports the wrong rule is worse than none, so the rule under
test is named in every check.

TAMPER TEST. Run it after any edit to this file:
  one base of a guide mutated, coordinates shifted by one, a non-coding match
  dropped from the record, an efficacy value filled into the empty field, a
  misreported isoform coverage, and a novelty claim. Each must fire its own
  specific check and nothing else.
"""
import bisect
import gzip
import json
import sys

FA = ("/path/to/project1/reference/"
      "transcriptome.fa.gz")
RC = str.maketrans("ACGU", "UGCA")
_C = ("TTT F TTC F TTA L TTG L CTT L CTC L CTA L CTG L ATT I ATC I ATA I ATG M "
      "GTT V GTC V GTA V GTG V TCT S TCC S TCA S TCG S CCT P CCC P CCA P CCG P "
      "ACT T ACC T ACA T ACG T GCT A GCC A GCA A GCG A TAT Y TAC Y TAA * TAG * "
      "CAT H CAC H CAA Q CAG Q AAT N AAC N AAA K AAG K GAT D GAC D GAA E GAG E "
      "TGT C TGC C TGA * TGG W CGT R CGC R CGA R CGG R AGT S AGC S AGA R AGG R "
      "GGT G GGC G GGA G GGG G").split()
CODON = dict(zip(_C[0::2], _C[1::2]))
assert len(CODON) == 64


def longest_orf(seq):
    """Translated protein of the longest ATG..stop open reading frame.
    Written out here rather than imported, because this verifier must not
    share code with the instrument it checks."""
    best = None
    for frame in range(3):
        i = frame
        while i + 3 <= len(seq):
            if seq[i:i + 3] == "ATG":
                aa = []
                j = i
                while j + 3 <= len(seq):
                    a = CODON.get(seq[j:j + 3])
                    if a is None:
                        aa = []
                        break
                    if a == "*":
                        if best is None or len(aa) > len(best):
                            best = "".join(aa)
                        break
                    aa.append(a)
                    j += 3
            i += 3
    return best
NEAR = 16
DL = 19


def main(path):
    art = json.load(open(path))
    recs, cur, buf = [], None, []
    with gzip.open(FA, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if cur:
                    recs.append((cur, "".join(buf).upper()))
                cur, buf = line[1:].rstrip().split("|"), []
            else:
                buf.append(line.strip())
    recs.append((cur, "".join(buf).upper()))

    byname = {h[0]: s for h, s in recs}
    big = "\x00".join(s for _, s in recs)
    sym = [h[5] for h, _ in recs]
    bio = [h[7] for h, _ in recs]
    txid = [h[0] for h, _ in recs]
    starts, p = [], 0
    for _, s in recs:
        starts.append(p)
        p += len(s) + 1

    def hits_of(pat):
        """Gene symbols only, for the coverage and bookkeeping checks."""
        return {sym[i] for i in idx_of(pat)}

    def idx_of(pat):
        out, i = set(), big.find(pat)
        while i != -1:
            out.add(bisect.bisect_right(starts, i) - 1)
            i = big.find(pat, i + 1)
        return out

    def coding_hits_of(pat, target, aliases=()):
        """Genes hit IN A PROTEIN-CODING TRANSCRIPT, with the transcript named.

        Attributing biotype at gene level was this verifier's FOURTH own
        defect, and the same coarse-attribution error that amendment A4.1
        repaired in the designer. The two instruments were written in the same
        session and made the same mistake independently, which is why refusal
        61 is stated as a general rule rather than as a note about one bug.
        """
        me = set(aliases) | {target}
        out = {}
        for i in idx_of(pat):
            if sym[i] in me or bio[i] != "protein_coding":
                continue
            out.setdefault(sym[i], []).append(f"{txid[i]} ({bio[i]})")
        return out

    def verify_alias(target_protein, sym2):
        """Independently confirm that a locus the artifact calls a duplicate
        annotation really does encode the target's reviewed protein. The
        verifier must not take the artifact's word for the one thing that
        reversed this stage's conclusion."""
        for i, s in enumerate(sym):
            if s == sym2 and bio[i] == "protein_coding":
                p = longest_orf(recs[i][1])
                if p and p == target_protein:
                    return txid[i]
        return None

    # The pre-registered artifact predates the `stack` field and carries `tag`
    # instead, so reading it must not raise. It holds no duplexes, but a
    # verifier that cannot open an artifact cannot report that fact either.
    stack = art.get("stack") or art.get("tag") or "unknown"
    print(f"artifact {path}\nstack {stack}, post-hoc "
          f"{art.get('stack_is_post_hoc', False)}")
    fails = total = 0
    prereg_clean = []
    for g in art["genes"]:
        ensg = g["ensembl_gene"]
        iso = [(h[0], s) for h, s in recs
               if h[1].split(".")[0] == ensg and h[7] == "protein_coding"]
        scaf = byname[g["scaffold_transcript"]]
        tier = g.get("isoform_tier_applied", 1)
        dup = g.get("duplicate_annotations_of_the_target") or {}
        aliases, alias_ok = set(), {}
        if dup:
            tgt_prot = longest_orf(scaf)
            for sym2 in dup:
                tx_found = verify_alias(tgt_prot, sym2)
                alias_ok[sym2] = tx_found
                if tx_found:
                    aliases.add(sym2)
            print(f"   duplicate annotations the artifact merges into the "
                  f"target: {dict(alias_ok)}")
            for sym2, ok in alias_ok.items():
                if not ok:
                    print(f"   *** {sym2} is NOT independently confirmed to "
                          "encode the target's protein; its merge is not "
                          "accepted ***")
        longest = max(len(s) for _, s in iso)
        required = ([n for n, _ in iso] if tier == 1 else
                    [n for n, s in iso if len(s) >= 0.5 * longest])
        vacuous = set(required) <= {g["scaffold_transcript"]}
        print(f"\n## {g['gene_symbol']}  status {g['status']}  "
              f"{len(iso)} protein-coding isoforms  "
              f"scaffold {g['scaffold_transcript']} ({len(scaf)} nt)")
        print(f"   isoform tier {tier} requires presence in "
              f"{len(required)} of {len(iso)} protein-coding isoforms")
        if vacuous:
            print("   *** VACUOUS CRITERION: the tier's requirement set is "
                  "the scaffold transcript alone, so isoform_complete is a "
                  "tautology for this gene and records nothing ***")
        for d in g["duplexes"]:
            t = d["target_site_dna_19"]
            a, b = d["target_site_1based_on_scaffold"]
            gd = d["guide_rna_19_5to3"]
            h19 = hits_of(t)
            h16 = set()
            for k in range(DL - NEAR + 1):
                h16 |= hits_of(t[k:k + NEAR])
            # Subtract the ALIASES too, not just the gene symbol. Teaching
            # this verifier about duplicate annotations in the coding-hit
            # check but not here was its SEVENTH own defect: all four ALDOA
            # duplexes failed the bookkeeping check on AC093512.2, which the
            # artifact correctly excludes as the target itself.
            other = (h19 | h16) - {g["gene_symbol"]} - aliases
            c19 = coding_hits_of(t, g["gene_symbol"], aliases)
            c16 = {}
            for k in range(DL - NEAR + 1):
                for s2, txs in coding_hits_of(t[k:k + NEAR],
                                              g["gene_symbol"],
                                              aliases).items():
                    c16.setdefault(s2, []).extend(txs)
            gc = (t.count("G") + t.count("C")) / DL
            checks = {
                "site matches the recorded coordinates":
                    scaf[a - 1:b] == t,
                "sense RNA is the target with T to U":
                    d["sense_rna_19_5to3"] == t.replace("T", "U"),
                "guide is the exact reverse complement of the sense":
                    gd == d["sense_rna_19_5to3"].translate(RC)[::-1],
                "seed hexamer is guide positions 2 to 7":
                    d["guide_seed_hexamer_positions_2_7"] == gd[1:7],
                f"present in the {len(required)} isoform(s) required at "
                f"tier {tier}":
                    all(t in s for n, s in iso if n in required),
                "no match in another gene's PROTEIN-CODING TRANSCRIPT at "
                "19 nt": not c19,
                f"no match in another gene's PROTEIN-CODING TRANSCRIPT at "
                f"{NEAR} nt": not c16,
                "the recorded non-coding match list is what I find":
                    sorted(other) == sorted(d["noncoding_locus_matches"]),
                "GC fraction as recorded, to four decimal places":
                    abs(gc - d["gc_fraction"]) < 5e-5,
                "guide 5' base is A or U": gd[0] in "AU",
                "sense 5' base is G or C": d["sense_rna_19_5to3"][0] in "GC",
                "no efficacy value is present":
                    d["expected_activity"] is None
                    and d["required_suppression_depth"] is None,
                "novelty is recorded as not searched":
                    d["novelty_status"] == "not searched",
            }
            # Added after a tamper test showed the verifier computed coverage,
            # printed it, and never compared it to the recorded value.
            # Conditional, and NOT counted when the field is absent: a check
            # that cannot fail on an artifact must not be counted as a pass on
            # it, which is refusal 23's pattern and was this verifier's SIXTH
            # own defect, found while reading its own 117/117 on stack a2.
            skipped = []
            if "measured_isoform_coverage" in d:
                checks["measured isoform coverage as recorded"] = (
                    d["measured_isoform_coverage"]
                    == [sum(1 for _, s in iso if t in s), len(iso)])
            else:
                skipped.append("measured isoform coverage as recorded "
                               "(field absent from this artifact)")
            bad = [k for k, v in checks.items() if not v]
            fails += len(bad)
            total += len(checks)
            if not other:
                prereg_clean.append(d["duplex_id"])
            print(f"  {d['duplex_id']:18s} {len(checks) - len(bad)}/"
                  f"{len(checks)} pass" + (f"  FAILED {bad}" if bad else "")
                  + (f"   [{len(skipped)} not applicable: {skipped}]"
                     if skipped else ""))
            print(f"     sense 5'-{d['sense_rna_19_5to3']}-"
                  f"{d['sense_overhang_3p']}-3'")
            print(f"     guide 5'-{gd}-{d['guide_overhang_3p']}-3'"
                  f"   GC {gc:.4f}   site {a}-{b}")
            cov = sum(1 for _, s in iso if t in s)
            print(f"     MEASURED isoform coverage: {cov} of {len(iso)} "
                  "protein-coding isoforms contain this site"
                  + ("   <-- the criterion in force required only "
                     f"{len(required)}" if cov < len(iso) else ""))
            print(f"     other loci sharing {NEAR}+ nt: "
                  f"{sorted(other) or 'NONE'}")
            merged = {}
            for k, v in list(c19.items()) + list(c16.items()):
                merged.setdefault(k, set()).update(v)
            if merged:
                for k in sorted(merged):
                    print(f"       CODING-TRANSCRIPT hit: {k} in "
                          f"{sorted(merged[k])[:3]}")
            elif other:
                print(f"       {len(other)} loci, and NONE of them is hit in "
                      "a protein-coding transcript, which is the only thing "
                      "the specificity rule protects (refusal 61)")
            print("     satisfies the ORIGINAL prereg specificity rule "
                  f"(no other locus at all)? {'YES' if not other else 'no'}")
    n = art.get("non_targeting_control")
    if n:
        dna = n["sense_rna_19_5to3"].replace("U", "T")
        longest = 0
        for L in range(8, DL + 1):
            if any(big.count(dna[k:k + L]) > 0 for k in range(DL - L + 1)):
                longest = L
        nc = {
            "guide is the exact reverse complement of the sense":
                n["guide_rna_19_5to3"]
                == n["sense_rna_19_5to3"].translate(RC)[::-1],
            f"zero {DL}-nt matches anywhere in the transcriptome":
                big.count(dna) == 0,
            f"zero {NEAR}-nt matches anywhere in the transcriptome":
                all(big.count(dna[k:k + NEAR]) == 0
                    for k in range(DL - NEAR + 1)),
            "GC fraction as recorded, to four decimal places":
                abs((dna.count("G") + dna.count("C")) / DL
                    - n["gc_fraction"]) < 5e-5,
            "no efficacy value is present": n["expected_activity"] is None,
        }
        bad = [k for k, v in nc.items() if not v]
        fails += len(bad)
        total += len(nc)
        print(f"\n## non-targeting control {n['duplex_id']}  "
              f"{len(nc) - len(bad)}/{len(nc)} pass"
              + (f"  FAILED {bad}" if bad else ""))
        print(f"     sense 5'-{n['sense_rna_19_5to3']}-"
              f"{n['sense_overhang_3p']}-3'")
        print(f"     guide 5'-{n['guide_rna_19_5to3']}-"
              f"{n['guide_overhang_3p']}-3'")
        print(f"     longest window of it occurring anywhere: {longest} nt")
        print("     NOTE: zero exact matches is not zero off-target activity, "
              "and a designed control is not a validated one.")

    print(f"\n{total - fails}/{total} checks pass across "
          f"{sum(len(g['duplexes']) for g in art['genes'])} duplexes"
          + (" and the non-targeting control" if n else ""))
    print("duplexes clean under the ORIGINAL prereg rule: "
          f"{prereg_clean or 'none'}")
    return 1 if fails else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.stderr.write("usage: 43v_verify_duplexes.py <DUPLEX_ARM0.json>\n")
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
