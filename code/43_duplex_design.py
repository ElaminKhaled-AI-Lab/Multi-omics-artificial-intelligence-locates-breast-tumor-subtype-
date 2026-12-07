#!/usr/bin/env python3
"""
Stage 43 - Arm 0 calibration duplex design.

Designs siRNA duplexes against the three G8 Arm 0 CALIBRATION genes (RPL9,
RPS14, ALDOA). Arm 0 is licensed to run before Gate M because these are
calibration genes, not candidates (docs/G8_TITRATION_DESIGN.md section 9).

TWO FILTER STACKS, selected by --stack, both kept in this file so that each
artifact remains reproducible from one instrument.

  prereg  The stack fixed before the first run. It returned ZERO admissible
          sites for all three genes. That FAIL is a measurement of the design
          space and it stands: results/43_duplex_arm0/.
  a1      Amendment 1, written AFTER reading the prereg attrition table. Two
          of its four changes repair defects in the stack that are wrong
          independently of the outcome; two are relaxations and are labelled
          post-hoc. See AMENDMENTS below and refusal 59.

WHAT THIS STAGE IS NOT
----------------------
Not a potency prediction. The published rule sets are applied as FILTERS that
emit per-rule pass/fail, never as an aggregate functionality value, and no
emitted duplex is described as expected to silence its target. Whether these
duplexes work is what G8 Arm 0 would measure, so a prediction here would make
the experiment circular (refusals 55, 56).

Not a novelty claim. No sequence search and no patent search has been run in
this programme (gap G13). The only permitted sentence is "we did not search"
(refusal 54).

Not a reagent. Nothing here has been synthesised, transfected or assayed.

INPUTS (read-only, Project 1 reference directory; never written to)
  reference/transcriptome.fa.gz      GENCODE human transcript FASTA
  reference/tx2gene.tsv              transcript -> gene -> symbol
  reference/human_proteome.fasta.gz  UniProt human proteome

OUTPUT (immutable)
  results/43_duplex_arm0[_<stack>]/DUPLEX_ARM0.json  and  .md

EXIT CODES (each gate must be able to fire)
  0  success
  2  PROJECT2_ROOT unset, or a required input file absent
  3  output already exists (immutability; a correction is a new stack tag)
  4  the requested gene set is not exactly the G8 Arm 0 calibration set
  5  no protein-coding isoform of a gene translates to its reviewed UniProt
     sequence, so no scaffold can be chosen for a stated reason
  6  an emitted duplex matches another protein-coding gene at 19 nt
  7  the output record carries a forbidden field name (an efficacy quantity)
  8  unknown --stack
"""

import gzip
import hashlib
import json
import os
import re
import shutil
import sys
from bisect import bisect_right
from collections import OrderedDict
from datetime import datetime, timezone

import numpy as np

# ----------------------------------------------------------------------------
# PRE-REGISTERED CONSTANTS. Fixed before the first run of this stage.
# ----------------------------------------------------------------------------

STAGE_BASE = "43_duplex_arm0"

ARM0_GENES = OrderedDict([
    ("RPL9", "ENSG00000163682"),
    ("RPS14", "ENSG00000164587"),
    ("ALDOA", "ENSG00000149925"),
])

DUPLEX_LEN = 19
OVERHANG = "dTdT"
CDS_OFFSET_NT = 75
GC_LO, GC_HI = 0.30, 0.52
HOMOPOLYMER_MAX = 3
INVREP_LEN = 5
NEAR_MATCH_LEN = 16
MIN_SITE_SEPARATION = 50
N_PRIMARY = 3
N_RESERVE = 2
SEED_START, SEED_END = 2, 7
NTC_SEED = 43
NTC_TRIES = 200000
TIER2_LENGTH_FRACTION = 0.5

FORBIDDEN_FIELD = re.compile(
    r"(score|efficacy|potency|ic50|ec50|predicted|probability)", re.I
)

# ----------------------------------------------------------------------------
# AMENDMENT 1, written after reading the prereg attrition table.
# ----------------------------------------------------------------------------

AMENDMENTS = [
    {
        "id": "A1.1",
        "kind": "defect repair, correct independently of the outcome",
        "change": "the seed-complement count stops being an admission rule "
                  "and becomes a ranking key only",
        "reason":
            "Anderson 2008 (PMID 18367722) establishes that a LOW seed "
            "complement frequency yields fewer off-targets - an ordering, not "
            "a threshold - and refusal 58 already forbids comparing this "
            "background's counts to any published threshold or percentile, "
            "because the count here runs over whole transcripts rather than "
            "3' untranslated regions. There was therefore never a licensed "
            "cut to impose, and the median of this background is an "
            "arbitrary line. It removed 20 of 26, 9 of 10 and 4 of 5 of the "
            "sites that had survived everything else.",
    },
    {
        "id": "A1.2",
        "kind": "RELAXATION, post-hoc (RE-LABELLED 2026-11-25: it was first "
                "called a defect repair on a premise the artifacts refute)",
        "change": "the differential-AU proxy stops being an admission rule "
                  "and becomes a reported metric",
        "reason":
            "The three rules are proxies for ONE biological requirement, "
            "the 5'-antisense asymmetry of Schwarz 2003 and Khvorova 2003, so "
            "admitting on all three applies that requirement as a conjunction "
            "of three tests rather than as one. The ground for dropping the "
            "AU-excess proxy is gap G14: no nearest-neighbour table is on "
            "disk, so it is not the quantity Khvorova measured. "
            "RE-LABELLED, and the original justification WITHDRAWN: this "
            "entry first said the AU proxy 'carries no independent "
            "information' and called it refusal 23's pattern. Both are FALSE "
            "on this stage's own artifacts. The five other compositional "
            "rules remove 440 of RPL9's 483 sites, 342 of RPS14's 360 and "
            "981 of ALDOA's 999, while the pre-registered figures are 457, "
            "350 and 989 - the differences of 17, 8 and 8 are the AU rule "
            "alone, 33 of the 79 sites that survived everything else, 41.8 "
            "per cent. Three of the designated set's eleven duplexes fail it "
            "while passing the other two asymmetry rules, ARM0-RPS14-01 "
            "among them. A criterion that rejects 42 per cent of the "
            "eligible set and half the emitted duplexes returns both "
            "answers, so it is not refusal 23's pattern; and removing it "
            "after a zero-yield result raised the yield, which refusal 59 "
            "requires be called a relaxation and labelled post-hoc. The GC "
            "window, an equally unsourced convention with far larger "
            "attrition, was kept in admission and its distribution published "
            "instead (A2.2) - the inconsistency was that only the "
            "yield-raising removal was called a repair.",
    },
    {
        "id": "A1.3",
        "kind": "RELAXATION, post-hoc",
        "change": "the specificity rules are split by the biotype of the "
                  "matched locus: admission requires zero OTHER "
                  "protein-coding genes, while matches to pseudogene, "
                  "lncRNA and other non-coding loci are recorded by name, "
                  "biotype and count instead of excluding the site",
        "reason":
            "Each of the three calibration genes carries processed "
            "pseudogenes with near-identical sequence, and in the prereg run "
            "those matches removed every site that reached the specificity "
            "stage for RPL9. A match to a processed pseudogene is a "
            "different kind of risk from a match to a second protein-coding "
            "locus: it cannot produce a protein-level off-target, and "
            "whether it can consume RISC at all depends on whether that "
            "pseudogene is transcribed in HCC1937, which is measurable and "
            "has NOT been measured. This is a genuine loosening of the "
            "pre-registered rule, it is labelled post-hoc, and it converts "
            "an exclusion into an obligation: every recorded non-coding "
            "match must be checked against HCC1937 expression before a "
            "plate is run.",
    },
    {
        "id": "A1.4",
        "kind": "RELAXATION, post-hoc",
        "change": "the search space gains a second tier: if the coding "
                  "sequence window yields fewer than N_PRIMARY admissible "
                  "sites, the whole scaffold transcript is searched, and the "
                  "tier reached is recorded",
        "reason":
            "The coding-sequence restriction follows the sequence-space "
            "conventions of Birmingham 2007 (PMID 17853862), whose body was "
            "not read, so its strength here is a convention (refusal 57). "
            "The isoform-completeness requirement is unchanged in DEFINITION "
            "in either tier - but QUALIFIED 2026-11-25: it is not a "
            "protection wherever the tier's requirement set reduces to the "
            "scaffold alone, which is exactly RPL9's case at isoform tier 2, "
            "the tier this relaxation is entered with. So the reassurance "
            "offered here was hollow precisely where it was invoked, and "
            "stack a2's five RPL9 duplexes - all at isoform coverage 1 of 7 - "
            "are what that hollowness produced. Amendment A3.1 reports the "
            "vacuity and A3.2 ranks on measured coverage instead. This is a "
            "relaxation and is labelled post-hoc.",
    },
]

AMENDMENTS_A2 = AMENDMENTS + [
    {
        "id": "A2.1",
        "kind": "defect repair, correct independently of the outcome",
        "change": "the tier-escalation test and the site selector both now "
                  "work on the number of candidates separated by at least "
                  f"{MIN_SITE_SEPARATION} nt, which is the stated "
                  "requirement, instead of the raw admissible count",
        "reason":
            "Stacks prereg and a1 escalated the search space when the raw "
            "admissible count fell below N_PRIMARY, and selected by walking "
            "the rank order. For RPL9 stack a1 found 7 admissible sites, so "
            "no escalation was triggered, and then the rank-ordered walk "
            "returned only 2 that were far enough apart - a FAIL produced by "
            "testing a different quantity from the one required, not by the "
            "sequence. The selector is also replaced: scanning in position "
            "order is optimal for a one-dimensional minimum-gap constraint, "
            "so the maximum number of separable sites is now computed, "
            "reported as `max_separated_sites_available`, and used when the "
            "rank-ordered walk returns fewer. Which rule was used is "
            "recorded per gene. No admission criterion changes.",
    },
    {
        "id": "A2.2",
        "kind": "reporting addition, no criterion changes",
        "change": "every attempt records the GC-fraction distribution of the "
                  "sites it examined, with the count inside the window",
        "reason":
            "The GC window removed 878 of 999 sites for ALDOA in space tier "
            "A and 1370 of 1585 in tier B - 86 % of the whole search space, "
            "and the largest single first-failure cell for ALDOA. "
            "CORRECTED 2026-11-25: this entry first called it 'the sole "
            "reason ALDOA is undesignable', which is false twice over - "
            "ALDOA is NOT undesignable, since amendment A5.1 designs it with "
            "this window unchanged, and a rule's cell in an attrition table "
            "measures what it removed, not whether the verdict depends on "
            "it. That window is an "
            "unsourced convention (refusal 57): retrieval of the body of "
            "Reynolds 2004 (PMID 14758366) and Birmingham 2007 (PMID "
            "17853862) was ATTEMPTED on 2026-11-25 and PubMed Central holds "
            "full text for neither. A gene excluded by a convention must be "
            "excluded visibly, so the distribution is published rather than "
            "the window being widened to an equally unsourced number.",
    },
]

AMENDMENTS_A5_EXTRA = [
    {
        "id": "A5.1",
        "kind": "defect repair; it reverses a published conclusion of this "
                "stage",
        "change": "a locus is treated as the TARGET ITSELF, not as an "
                  "off-target, when it both contains the target's entire "
                  "coding sequence and carries a protein-coding transcript "
                  "whose longest open reading frame translates exactly to the "
                  "target's reviewed UniProt protein. Such loci are listed as "
                  "`duplicate_annotations_of_the_target`.",
        "reason":
            "Found by an adversarial review of this stage and then verified "
            "directly. ALDOA's sites were being excluded on the locus "
            "AC093512.2 (ENSG00000285043), which carries TWO protein-coding "
            "transcripts - ENST00000338110.10 and ENST00000566897.6 - whose "
            "longest ORF translates EXACTLY to ALDOA's reviewed entry P04075, "
            "364 aa. It is a duplicate annotation of the same protein, so the "
            "specificity rule was excluding the target on itself: a rule that "
            "could only ever reject, which is refusal 23's pattern a FIFTH "
            "time in this stage. Silencing a duplicate annotation of the "
            "target is not an off-target effect; it is the intended effect, "
            "recorded twice by the annotation. The repair is correct whatever "
            "it does to the yield, and what it does is reverse this stage's "
            "published claim that ALDOA is undesignable.",
    },
]

AMENDMENTS_A4_EXTRA = [
    {
        "id": "A4.1",
        "kind": "defect repair, correct independently of the outcome",
        "change": "a matched locus counts as a protein-coding hit only when "
                  "the match occurs in one of its PROTEIN_CODING TRANSCRIPTS, "
                  "instead of whenever the gene has any protein-coding "
                  "transcript anywhere",
        "reason":
            "Amendment A1.3 split the specificity rule by biotype so that a "
            "processed-pseudogene match would be recorded rather than exclude "
            "a site. The implementation attributed the biotype at GENE level "
            "while the match is a TRANSCRIPT-level fact, so a match inside a "
            "non-coding transcript of a gene that happens also to have coding "
            "transcripts was treated as a second coding target. The "
            "consequence was measured and is large: ALL 18 of RPL9's "
            "full-coverage sites that survive the compositional rules were "
            "rejected, every one of them on the single gene TIPIN, and the "
            "match sits in `ENST00000561773.1`, biotype processed_transcript "
            "- an RPL9 processed-pseudogene sequence inside the TIPIN locus's "
            "annotation. That is exactly the case A1.3 was written to "
            "tolerate, defeated by attributing the biotype one level too "
            "high. Silencing a non-coding transcript of TIPIN cannot lower "
            "TIPIN protein, which is what the rule exists to prevent, so the "
            "repair is correct whatever it does to the yield. Such matches "
            "remain RECORDED and still carry gap G17's obligation.",
    },
]

AMENDMENTS_A3 = AMENDMENTS_A2 + [
    {
        "id": "A3.1",
        "kind": "defect repair, correct independently of the outcome",
        "change": "where the isoform tier's requirement set reduces to the "
                  "scaffold transcript alone, `isoform_complete` records "
                  "NOT_APPLIED_vacuous_at_this_tier instead of true, and "
                  "every duplex carries its measured isoform coverage",
        "reason":
            "For RPL9 no protein-coding isoform other than the scaffold "
            "reaches half the scaffold's 2420 nt, so at isoform tier 2 the "
            "requirement set is the scaffold itself and the criterion is a "
            "tautology - yet stacks prereg, a1 and a2 all recorded "
            "`isoform_complete: true` for it. That is refusal 23's pattern "
            "for the third time in this stage: a criterion with only one "
            "possible answer, counted as a pass. The danger is concrete, not "
            "formal: stack a2's RPL9 sites all lie beyond the stop codon at "
            "771, in the 3' untranslated region, which the shorter isoforms "
            "need not share, so a tautological criterion could have shipped "
            "a duplex silencing one isoform of seven while the record said "
            "it was isoform-complete.",
    },
    {
        "id": "A3.2",
        "kind": "defect repair; it changes which sites are selected",
        "change": "measured isoform coverage, descending, becomes the first "
                  "ranking key, ahead of the non-coding match count and the "
                  "seed-complement count",
        "reason":
            "The isoform tiers were a proxy for the number of protein-coding "
            "isoforms a site occurs in, and a broken one. Ranking on the "
            "measured number is the direct form of the same requirement. "
            "This changes selection and is recorded as doing so; it admits "
            "nothing that was not already admissible, and it loosens no "
            "criterion.",
    },
    {
        "id": "A3.3",
        "kind": "defect repair, provenance",
        "change": "the code digest is computed once at the start of the run "
                  "rather than when the artifact is written",
        "reason":
            "The digest was taken at write time, so an edit landing mid-run "
            "would record a digest the executed code never had - worse than "
            "the dangling digest refusal 60 was written about, because it "
            "looks resolvable and is wrong.",
    },
    {
        "id": "A3.4",
        "kind": "enforcement of refusal 60",
        "change": "the stage copies its own source into its own output "
                  "directory as it writes the artifact",
        "reason":
            "Stack a1's instrument was lost because freezing it depended on "
            "the operator remembering. Instrument and result are now "
            "inseparable, and the freeze cannot be forgotten.",
    },
]

STACKS = {
    "prereg": {
        "admit_on_scf_median": True,
        "admit_on_differential_au": True,
        "specificity_biotype_split": False,
        "space_tier_b": False,
        "amendments": [],
    },
    "a1": {
        "admit_on_scf_median": False,
        "admit_on_differential_au": False,
        "specificity_biotype_split": True,
        "space_tier_b": True,
        "selection_fix": False,
        "amendments": AMENDMENTS,
    },
    "a2": {
        "admit_on_scf_median": False,
        "admit_on_differential_au": False,
        "specificity_biotype_split": True,
        "space_tier_b": True,
        "selection_fix": True,
        "isoform_coverage_fix": False,
        "amendments": AMENDMENTS_A2,
    },
    "a3": {
        "admit_on_scf_median": False,
        "admit_on_differential_au": False,
        "specificity_biotype_split": True,
        "space_tier_b": True,
        "selection_fix": True,
        "isoform_coverage_fix": True,
        "transcript_level_biotype": False,
        "amendments": AMENDMENTS_A3,
    },
    "a4": {
        "admit_on_scf_median": False,
        "admit_on_differential_au": False,
        "specificity_biotype_split": True,
        "space_tier_b": True,
        "selection_fix": True,
        "isoform_coverage_fix": True,
        "transcript_level_biotype": True,
        "merge_duplicate_annotations": False,
        "amendments": AMENDMENTS_A3 + AMENDMENTS_A4_EXTRA,
    },
    "a5": {
        "admit_on_scf_median": False,
        "admit_on_differential_au": False,
        "specificity_biotype_split": True,
        "space_tier_b": True,
        "selection_fix": True,
        "isoform_coverage_fix": True,
        "transcript_level_biotype": True,
        "merge_duplicate_annotations": True,
        "amendments": (AMENDMENTS_A3 + AMENDMENTS_A4_EXTRA
                       + AMENDMENTS_A5_EXTRA),
    },
}

AMENDED_FROM = {
    "prereg": None,
    "a1": "stack prereg returned ZERO admissible sites for all three genes "
          "(results/43_duplex_arm0/DUPLEX_ARM0.json, sha256[:16] "
          "5e54a80befbc9891). That FAIL is a measurement of the design space "
          "under the pre-registered conjunction and it stands. Two of the "
          "four amendments repair defects in the stack that are wrong "
          "independently of that outcome; two are relaxations and are "
          "labelled as such (refusal 59).",
    "a2": "stack a1 (results/43_duplex_arm0_a1/DUPLEX_ARM0.json, sha256[:16] "
          "d42854a4843cd9d3) designed RPS14 at the strictest isoform tier "
          "and failed RPL9 and ALDOA. The RPL9 failure was an artifact of "
          "this programme's own selector, not of the sequence - amendment "
          "A2.1 - and the ALDOA failure is attributable to the GC window "
          "alone, which amendment A2.2 makes visible rather than widening. "
          "Stack a2 therefore changes NO admission criterion: it repairs a "
          "selector and adds a distribution. Both a1's and prereg's "
          "artifacts stand.",
    "a3": "stack a2 (results/43_duplex_arm0_a2/DUPLEX_ARM0.json, sha256[:16] "
          "be35ceaa2ad8d6b7) designed RPL9 and RPS14 and failed ALDOA, and "
          "independent re-derivation then measured something a2's own record "
          "concealed: ALL FIVE of its RPL9 duplexes occur in exactly 1 of "
          "that gene's 7 protein-coding isoforms, because every one of them "
          "lies beyond the stop codon at 771 in the 3' untranslated region, "
          "while the artifact recorded `isoform_complete: true` for each. "
          "The criterion was a tautology at isoform tier 2, where RPL9's "
          "requirement set is the scaffold itself. a2's RPL9 duplexes are "
          "therefore NOT USABLE: a duplex silencing one isoform of seven is "
          "not a knockdown reagent for the gene. a2's artifact stands as the "
          "record of that, and a3 reports measured coverage and ranks on it.",
    "a4": "stack a3 (results/43_duplex_arm0_a3/DUPLEX_ARM0.json, sha256[:16] "
          "549dd5298917362d) designed RPL9 at isoform coverage 6 of 7 and "
          "RPS14 at 5 of 5, and 109 of 109 independent checks passed. "
          "Investigating WHY RPL9 reached only 6 of 7 exposed a defect in "
          "amendment A1.3's implementation rather than a property of the "
          "sequence: all 18 of RPL9's full-coverage, compositionally "
          "admissible sites were rejected on the single gene TIPIN, whose "
          "match lies in `ENST00000561773.1`, a processed_transcript, and not "
          "in any of TIPIN's protein-coding transcripts. Amendment A4.1 "
          "attributes biotype at transcript level, where it is annotated. "
          "a3's artifact stands and its duplexes remain usable - each primary "
          "misses exactly one short isoform and NOT THE SAME ONE, so no "
          "isoform escapes all three - and a4 supersedes its RPL9 selection.",
    "a5": "stack a4 (results/43_duplex_arm0_a4/DUPLEX_ARM0.json, sha256[:16] "
          "7d20f8da54f0cab2) designed RPL9 and RPS14 at full isoform coverage "
          "and reported ALDOA as undesignable, a conclusion this stage had "
          "published twice. An adversarial review of the stage found, and "
          "direct verification confirmed, that ALDOA's surviving sites were "
          "being excluded on AC093512.2 (ENSG00000285043) - a locus whose "
          "transcripts ENST00000338110.10 and ENST00000566897.6 translate "
          "EXACTLY to ALDOA's own reviewed entry P04075, 364 aa. The "
          "specificity rule was excluding the target on itself, so for "
          "ALDOA's conserved coding sequence it could only ever reject: "
          "refusal 23's pattern a fifth time in this stage. Amendment A5.1 "
          "and refusal 62 repair it, and the repair REVERSES the published "
          "conclusion - ALDOA designs, in the coding window, under the "
          "pre-registered GC convention. a4's artifact stands as the record "
          "of the error; a5 is the designated set.",
}

RULES = [
    ("in_space_tier",
     "the site lies in the search space tier in force: tier A is the longest "
     f"open reading frame of the scaffold, beginning at least {CDS_OFFSET_NT} "
     "nt after the start codon and ending before the stop codon; tier B, "
     "reached only when tier A is exhausted and only in stack a1, is the "
     "whole scaffold transcript",
     "convention, following the sequence-space restrictions of Birmingham "
     "2007 (PMID 17853862, DOI 10.1038/nprot.2007.278), whose body was not "
     "read. The CDS is derived here as the longest ORF, because no CDS "
     "annotation is on disk."),
    ("gc_window",
     f"GC fraction of the 19-mer lies in [{GC_LO:.2f}, {GC_HI:.2f}]",
     "CONVENTION, NOT A VERIFIED CITATION. Reynolds 2004 (PMID 14758366, "
     "DOI 10.1038/nbt936) reports the direction only - low G/C content - in "
     "the text that was read. The numeric window was not read from the paper "
     "body and must not be attributed to it (refusal 57)."),
    ("no_homopolymer_run",
     f"no run of more than {HOMOPOLYMER_MAX} identical nucleotides",
     "convention"),
    ("no_inverted_repeat",
     f"no {INVREP_LEN}-mer whose reverse complement also occurs in the 19-mer",
     "Reynolds 2004 (PMID 14758366) lists lack of inverted repeats among the "
     f"eight associated features; the length {INVREP_LEN} is a convention."),
    ("asym_guide_5p_weak",
     "target position 19 is A or U, so the base pair at the guide 5' end is "
     "the weak one",
     "Schwarz 2003 (PMID 14567917, DOI 10.1016/s0092-8674(03)00759-1) and "
     "Khvorova 2003 (PMID 14567918, DOI 10.1016/s0092-8674(03)00801-8)."),
    ("asym_sense_5p_strong",
     "target position 1 is G or C, so the base pair at the sense 5' end is "
     "the strong one",
     "Schwarz 2003 (PMID 14567917)."),
    ("asym_differential_au",
     "the AU count in target positions 15-19 exceeds the AU count in "
     "positions 1-5 by at least 1",
     "COMPOSITIONAL PROXY for the internal-stability difference at the "
     "5'-antisense end reported by Khvorova 2003 (PMID 14567918). No "
     "nearest-neighbour free energy was computed, because no nearest-"
     "neighbour parameter table is on disk (gap G14). ADMISSION RULE in "
     "stack prereg; REPORTED METRIC ONLY from stack a1 onward, per amendment "
     "A1.2, which is a RELAXATION: this rule rejects 33 of the 79 sites that "
     "survive the other five compositional rules across the three genes, and "
     "three of the designated set's eleven duplexes fail it, so it DOES "
     "carry independent rejection power. The earlier claim that it carries "
     "none is withdrawn."),
    ("isoform_complete",
     "the 19-nt site occurs in every protein-coding isoform admitted by the "
     "isoform tier in force",
     "programme-defined. This is the rule that protects against silencing "
     "only some isoforms, and it is identical in both stacks and both space "
     "tiers."),
    ("unique_19mer",
     "stack prereg: the 19-mer occurs in transcripts of exactly one gene, "
     "the target. Stack a1: no OTHER protein-coding gene contains it; "
     "matches to non-coding loci are recorded, not excluded",
     "programme-defined; the split is amendment A1.3 and is a relaxation."),
    ("no_16mer_other_gene",
     f"stack prereg: no {NEAR_MATCH_LEN}-nt window of the 19-mer occurs in a "
     "transcript of any other gene. Stack a1: in no other protein-coding "
     "gene; non-coding matches are recorded",
     "programme-defined. WEAKER than an alignment-based off-target screen "
     "allowing mismatches and gaps, which is module M10's job and has not "
     "been run (gap G16)."),
    ("scf_below_median",
     "the seed-complement hexamer count is below the median count over all "
     "4096 hexamers in this background",
     "Anderson 2008 (PMID 18367722, DOI 10.1261/rna.704708) showed a low "
     "seed complement frequency yields fewer off-targets. DEVIATION: the "
     "published statistic counts complements in 3' untranslated regions; no "
     "UTR annotation is on disk (gap G15), so this count is over whole "
     "transcripts, is NOT the published seed complement frequency, and may "
     "not be compared to its distribution (refusal 58). ADMISSION RULE in "
     "stack prereg; RANKING KEY ONLY in stack a1, per amendment A1.1."),
]

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
assert len(CODON) == 64, "the standard genetic code has 64 codons"

CHEMISTRY_NOTE = (
    "Unmodified ribonucleotides, with 2'-deoxythymidine 3' overhangs. No "
    "2'-O-methyl or 2'-fluoro patterning is specified. Arm 0's job is to "
    "estimate the residual standard deviation of the phenotype assay; a "
    "modification pattern is a second factor and would be confounded with "
    "sequence identity in an arm this size, which is the defect pre-registration record "
    "session 26 found in Arm A. Chemistry patterning is deferred to the arm "
    "that can vary it against a fixed sequence set."
)

# ----------------------------------------------------------------------------


def die(code, msg):
    sys.stderr.write(f"REFUSED (exit {code}): {msg}\n")
    sys.exit(code)


def sha16_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def to_rna(s):
    return s.replace("T", "U")


def longest_orf(seq):
    """(start, end, protein) of the longest ATG..stop ORF, 0-based half-open."""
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
                        if best is None or len(aa) > len(best[2]):
                            best = (i, j + 3, "".join(aa))
                        break
                    aa.append(a)
                    j += 3
            i += 3
    return best


def load_transcriptome(fa_path):
    names, genes, symbols, biotypes, seqs = [], [], [], [], []
    cur, buf = None, []
    with gzip.open(fa_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs.append("".join(buf).upper())
                f = line[1:].rstrip("\n").split("|")
                cur = f
                names.append(f[0])
                genes.append(f[1].split(".")[0])
                symbols.append(f[5])
                biotypes.append(f[7])
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs.append("".join(buf).upper())
    return names, genes, symbols, biotypes, seqs


def load_uniprot(fa_path, wanted):
    out, cur_gene, cur_acc, buf = {}, None, None, []

    def flush():
        if cur_gene is not None:
            out.setdefault(cur_gene, []).append((cur_acc, "".join(buf)))

    with gzip.open(fa_path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                buf, cur_gene, cur_acc = [], None, None
                if not line.startswith(">sp|"):
                    continue
                m = re.search(r"GN=(\S+)", line)
                if m and m.group(1) in wanted:
                    cur_gene = m.group(1)
                    cur_acc = line.split("|")[1]
            elif cur_gene is not None:
                buf.append(line.strip())
    flush()
    return out


def hexamer_counts(big):
    arr = np.frombuffer(big, dtype=np.uint8)
    lut = np.full(256, 255, dtype=np.uint8)
    for i, b in enumerate(b"ACGT"):
        lut[b] = i
    code = lut[arr]
    del arr
    k = 6
    m = code.size - k + 1
    acc = np.zeros(m, dtype=np.int32)
    ok = np.ones(m, dtype=bool)
    for j in range(k):
        sl = code[j:j + m]
        good = sl < 4
        acc *= 4
        acc += np.where(good, sl, 0).astype(np.int32)
        ok &= good
    return np.bincount(acc[ok], minlength=4096)


def hex_code(h):
    v = 0
    for ch in h:
        v = v * 4 + "ACGT".index(ch)
    return v


class Background:
    def __init__(self, seqs, symbols, biotypes):
        self.big = b"\x00".join(s.encode() for s in seqs)
        self.starts = []
        self.symbols = symbols
        self.tx_biotypes = biotypes
        pos = 0
        for s in seqs:
            self.starts.append(pos)
            pos += len(s) + 1
        self.coding = set()
        allbio = {}
        for s, b in zip(symbols, biotypes):
            allbio.setdefault(s, set()).add(b)
            if b == "protein_coding":
                self.coding.add(s)
        self.biotypes = allbio

    def _tx_indices(self, pattern):
        pat = pattern.encode()
        found = set()
        pos = self.big.find(pat)
        while pos != -1:
            found.add(bisect_right(self.starts, pos) - 1)
            pos = self.big.find(pat, pos + 1)
        return found

    def genes_matching(self, pattern):
        return {self.symbols[i] for i in self._tx_indices(pattern)}

    def loci_matching(self, pattern):
        """(gene symbol, biotype OF THE TRANSCRIPT THE MATCH IS IN)."""
        return {(self.symbols[i], self.tx_biotypes[i])
                for i in self._tx_indices(pattern)}

    def classify(self, hits, target):
        """GENE-level attribution: a gene counts as coding if ANY of its
        transcripts is. Used by stacks prereg, a1, a2 and a3. Amendment A4.1
        establishes that this is wrong - see classify_tx."""
        other = hits - {target}
        coding = sorted(g for g in other if g in self.coding)
        noncoding = sorted(g for g in other if g not in self.coding)
        return coding, noncoding

    def classify_tx(self, loci, target, selfset=None):
        """TRANSCRIPT-level attribution: a gene counts as a coding hit only if
        the match occurs in one of its protein_coding transcripts, which is
        where the biotype is annotated and where the risk of lowering another
        protein's level actually lives (amendment A4.1)."""
        me = selfset if selfset else {target}
        coding, noncoding = set(), set()
        for sym, bt in loci:
            if sym in me:
                continue
            (coding if bt == "protein_coding" else noncoding).add(sym)
        return sorted(coding), sorted(noncoding - coding)


def compositional_rules(t19):
    gc = (t19.count("G") + t19.count("C")) / len(t19)
    runs = max(len(r) for r in re.findall(r"(A+|C+|G+|T+)", t19))
    inv = any(revcomp(t19[i:i + INVREP_LEN]) in t19
              for i in range(len(t19) - INVREP_LEN + 1))
    au5 = sum(1 for c in t19[14:19] if c in "AT")
    au1 = sum(1 for c in t19[0:5] if c in "AT")
    rules = {
        "gc_window": GC_LO <= gc <= GC_HI,
        "no_homopolymer_run": runs <= HOMOPOLYMER_MAX,
        "no_inverted_repeat": not inv,
        "asym_guide_5p_weak": t19[18] in "AT",
        "asym_sense_5p_strong": t19[0] in "GC",
        "asym_differential_au": (au5 - au1) >= 1,
    }
    metrics = {"gc_fraction": round(gc, 4),
               "longest_homopolymer_run": runs,
               "au_terminal_5_minus_first_5": au5 - au1}
    return rules, metrics


def design_gene(symbol, ensg, tx, uniprot, bg, counts, scf_median, cfg):
    idx = [i for i in range(len(tx["genes"])) if tx["genes"][i] == ensg]
    if not idx:
        die(2, f"{symbol}: no transcripts for {ensg} in the transcriptome")
    pc = [i for i in idx if tx["biotypes"][i] == "protein_coding"]
    if not pc:
        die(5, f"{symbol}: no protein_coding isoform on disk")

    up = uniprot.get(symbol, [])
    if not up:
        die(5, f"{symbol}: no reviewed UniProt entry with GN={symbol}")
    up_seqs = {acc: seq for acc, seq in up}
    agree = []
    for i in pc:
        orf = longest_orf(tx["seqs"][i])
        if orf is None:
            continue
        for acc, seq in up_seqs.items():
            if orf[2] == seq:
                agree.append((len(tx["seqs"][i]), i, orf, acc))
                break
    if not agree:
        die(5, f"{symbol}: no protein_coding isoform translates to a reviewed "
               f"UniProt sequence ({sorted(up_seqs)})")
    agree.sort(key=lambda r: -r[0])
    _, sc_i, sc_orf, sc_acc = agree[0]
    scaffold = tx["names"][sc_i]
    sseq = tx["seqs"][sc_i]
    orf_start, orf_end, protein = sc_orf

    space = {
        "A": list(range(orf_start + CDS_OFFSET_NT,
                        orf_end - 3 - DUPLEX_LEN + 1)),
        "B": list(range(0, len(sseq) - DUPLEX_LEN + 1)),
    }

    # Amendment A5.1. A locus is the TARGET ITSELF, not an off-target, when it
    # both contains the whole coding sequence AND carries a protein-coding
    # transcript whose longest ORF is the target's reviewed protein. Two
    # conditions, because containing the CDS alone would also catch a
    # readthrough, and translating alone would also catch a true paralogue of
    # identical sequence elsewhere.
    aliases = {symbol}
    alias_detail = {}
    if cfg.get("merge_duplicate_annotations"):
        cds_nt = sseq[orf_start:orf_end]
        for sym2, _bt in bg.loci_matching(cds_nt):
            if sym2 == symbol:
                continue
            for j in range(len(tx["symbols"])):
                if (tx["symbols"][j] == sym2
                        and tx["biotypes"][j] == "protein_coding"):
                    o = longest_orf(tx["seqs"][j])
                    if o and o[2] == protein:
                        aliases.add(sym2)
                        alias_detail.setdefault(sym2, []).append(
                            f"{tx['names'][j]} ({len(o[2])} aa, identical to "
                            f"{sc_acc})")
        if alias_detail:
            sys.stderr.write(
                f"  {symbol}: {len(alias_detail)} duplicate annotation(s) "
                f"merged into the target: {sorted(alias_detail)}\n")

    pc_names = [tx["names"][i] for i in pc]
    pc_seqs = {tx["names"][i]: tx["seqs"][i] for i in pc}
    longest_pc = max(len(s) for s in pc_seqs.values())
    tier2_set = [n for n in pc_names
                 if len(pc_seqs[n]) >= TIER2_LENGTH_FRACTION * longest_pc]

    def run(space_tier, iso_tier):
        iso_set = pc_names if iso_tier == 1 else tier2_set
        att = OrderedDict((n, 0) for n, _, _ in RULES)
        att["has_ambiguous_base"] = 0
        out = []
        gcs = []
        for p in space[space_tier]:
            t19 = sseq[p:p + DUPLEX_LEN]
            if "N" in t19:
                att["has_ambiguous_base"] += 1
                continue
            rules, metrics = compositional_rules(t19)
            gcs.append(metrics["gc_fraction"])
            rules["in_space_tier"] = True
            dead = False
            for key in ("gc_window", "no_homopolymer_run",
                        "no_inverted_repeat", "asym_guide_5p_weak",
                        "asym_sense_5p_strong"):
                if not rules[key]:
                    att[key] += 1
                    dead = True
                    break
            if dead:
                continue
            if cfg["admit_on_differential_au"] and \
                    not rules["asym_differential_au"]:
                att["asym_differential_au"] += 1
                continue
            missed = [n for n in iso_set if t19 not in pc_seqs[n]]
            cov = sum(1 for n in pc_names if t19 in pc_seqs[n])
            vacuous = set(iso_set) <= {scaffold}
            if vacuous and cfg.get("isoform_coverage_fix"):
                # The tier's requirement set is the scaffold itself, so the
                # criterion is a tautology. Record that, never a pass.
                rules["isoform_complete"] = "NOT_APPLIED_vacuous_at_this_tier"
            else:
                rules["isoform_complete"] = not missed
            if missed:
                att["isoform_complete"] += 1
                continue
            scomp = t19[12:18]
            scf = int(counts[hex_code(scomp)])
            rules["scf_below_median"] = scf < scf_median
            if cfg["admit_on_scf_median"] and not rules["scf_below_median"]:
                att["scf_below_median"] += 1
                continue
            if cfg.get("transcript_level_biotype"):
                c19, nc19 = bg.classify_tx(bg.loci_matching(t19), symbol,
                                           aliases)
            else:
                c19, nc19 = bg.classify(bg.genes_matching(t19), symbol)
            if cfg["specificity_biotype_split"]:
                rules["unique_19mer"] = not c19
            else:
                rules["unique_19mer"] = not c19 and not nc19
            if not rules["unique_19mer"]:
                att["unique_19mer"] += 1
                continue
            c16, nc16 = set(), set()
            for a in range(DUPLEX_LEN - NEAR_MATCH_LEN + 1):
                win = t19[a:a + NEAR_MATCH_LEN]
                if cfg.get("transcript_level_biotype"):
                    cc, nn = bg.classify_tx(bg.loci_matching(win), symbol,
                                            aliases)
                else:
                    cc, nn = bg.classify(bg.genes_matching(win), symbol)
                c16 |= set(cc)
                nc16 |= set(nn)
            if cfg["specificity_biotype_split"]:
                rules["no_16mer_other_gene"] = not c16
            else:
                rules["no_16mer_other_gene"] = not c16 and not nc16
            if not rules["no_16mer_other_gene"]:
                att["no_16mer_other_gene"] += 1
                continue
            noncoding = sorted(set(nc19) | nc16)
            out.append({
                "start_0based": p, "t19": t19, "rules": rules,
                "metrics": metrics, "scf": scf, "seed_complement": scomp,
                "noncoding_locus_matches": noncoding,
                "coverage": cov,
                "isoform_criterion_vacuous": bool(vacuous),
            })
        return out, att, gcs

    def gc_summary(gcs):
        if not gcs:
            return None
        a = np.array(gcs)
        return {
            "sites_with_a_defined_gc": int(a.size),
            "min": round(float(a.min()), 4),
            "q25": round(float(np.percentile(a, 25)), 4),
            "median": round(float(np.median(a)), 4),
            "q75": round(float(np.percentile(a, 75)), 4),
            "max": round(float(a.max()), 4),
            "inside_the_window": int(((a >= GC_LO) & (a <= GC_HI)).sum()),
            "note": "the window is an unsourced convention (refusal 57). A "
                    "gene excluded by it is excluded visibly, here.",
        }

    def position_greedy(cs):
        """Maximum number of sites pairwise at least MIN_SITE_SEPARATION
        apart. Scanning in position order is optimal for a one-dimensional
        minimum-gap constraint."""
        keep = []
        for c in sorted(cs, key=lambda c: c["start_0based"]):
            if not keep or (c["start_0based"] - keep[-1]["start_0based"]
                            >= MIN_SITE_SEPARATION):
                keep.append(c)
        return keep

    def rank_key(c):
        # Coverage first, where the fix is in force: the isoform tiers were a
        # broken proxy for the number of protein-coding isoforms a site
        # actually occurs in, and that number is the thing worth maximising.
        base = (len(c["noncoding_locus_matches"]), c["scf"], c["start_0based"])
        return (-c["coverage"],) + base if cfg.get("isoform_coverage_fix") \
            else base

    def rank_greedy(cs):
        order = sorted(cs, key=rank_key)
        keep = []
        for c in order:
            if all(abs(c["start_0based"] - d["start_0based"])
                   >= MIN_SITE_SEPARATION for d in keep):
                keep.append(c)
            if len(keep) >= N_PRIMARY + N_RESERVE:
                break
        return keep

    def enough(cs):
        """The stated requirement is N_PRIMARY duplexes at least
        MIN_SITE_SEPARATION apart, so that is the quantity tested. Stacks
        prereg and a1 tested the raw admissible count instead, which is a
        different quantity (amendment A2.1)."""
        if cfg.get("selection_fix"):
            return len(position_greedy(cs)) >= N_PRIMARY
        return len(cs) >= N_PRIMARY

    attempts = []
    cands, att, gcs = run("A", 1)
    attempts.append({"space_tier": "A", "isoform_tier": 1,
                     "sites_examined": len(space["A"]),
                     "admissible": len(cands),
                     "max_separated": len(position_greedy(cands)),
                     "gc_fraction_of_examined_sites": gc_summary(gcs),
                     "attrition": dict(att)})
    iso_tier, space_tier = 1, "A"
    relaxation = None
    if not enough(cands):
        iso_tier = 2
        relaxation = {
            "from_isoform_tier": 1, "to_isoform_tier": 2,
            "reason": f"isoform tier 1 in space tier A yielded {len(cands)} "
                      f"admissible sites, "
                      f"{len(position_greedy(cands))} of them separated by at "
                      f"least {MIN_SITE_SEPARATION} nt, fewer than "
                      f"{N_PRIMARY}",
            "isoforms_dropped_from_the_requirement":
                sorted(set(pc_names) - set(tier2_set)),
        }
        cands, att, gcs = run("A", 2)
        attempts.append({"space_tier": "A", "isoform_tier": 2,
                         "sites_examined": len(space["A"]),
                         "admissible": len(cands),
                         "max_separated": len(position_greedy(cands)),
                         "gc_fraction_of_examined_sites": gc_summary(gcs),
                         "attrition": dict(att)})
    if not enough(cands) and cfg["space_tier_b"]:
        space_tier = "B"
        cands, att, gcs = run("B", iso_tier)
        attempts.append({"space_tier": "B", "isoform_tier": iso_tier,
                         "sites_examined": len(space["B"]),
                         "admissible": len(cands),
                         "max_separated": len(position_greedy(cands)),
                         "gc_fraction_of_examined_sites": gc_summary(gcs),
                         "attrition": dict(att)})

    # Selection. Ranking keys are fewest non-coding locus matches, then the
    # lowest seed-complement count, then position: all counts, never fitted
    # values (refusal 56).
    max_sep = len(position_greedy(cands))
    chosen = rank_greedy(cands)
    selection_rule = "rank_greedy"
    if cfg.get("selection_fix") and len(chosen) < min(
            max_sep, N_PRIMARY + N_RESERVE):
        chosen = position_greedy(cands)[:N_PRIMARY + N_RESERVE]
        selection_rule = "position_greedy_for_cardinality"
    cands.sort(key=rank_key)

    status = ("designed" if len(chosen) >= N_PRIMARY
              else "design_failed_insufficient_admissible_sites")

    duplexes = []
    for k, c in enumerate(chosen):
        t19 = c["t19"]
        guide = revcomp(t19)
        duplexes.append({
            "duplex_id": f"ARM0-{symbol}-{k + 1:02d}",
            "role": "primary" if k < N_PRIMARY else "reserve",
            "gene_symbol": symbol,
            "ensembl_gene": ensg,
            "scaffold_transcript": scaffold,
            "search_space_tier": space_tier,
            "target_site_1based_on_scaffold":
                [c["start_0based"] + 1, c["start_0based"] + DUPLEX_LEN],
            "target_site_dna_19": t19,
            "sense_rna_19_5to3": to_rna(t19),
            "sense_overhang_3p": OVERHANG,
            "guide_rna_19_5to3": to_rna(guide),
            "guide_overhang_3p": OVERHANG,
            "duplex_format":
                f"{DUPLEX_LEN}-bp duplex with 2-nt 3' overhangs on both "
                "strands (Elbashir 2001, PMID 11373684, DOI 10.1038/35078107)",
            "chemistry": CHEMISTRY_NOTE,
            "gc_fraction": c["metrics"]["gc_fraction"],
            "longest_homopolymer_run": c["metrics"]["longest_homopolymer_run"],
            "au_terminal_5_minus_first_5":
                c["metrics"]["au_terminal_5_minus_first_5"],
            "guide_seed_hexamer_positions_2_7": to_rna(guide)[1:7],
            "seed_complement_hexamer_on_target": c["seed_complement"],
            "seed_complement_count_whole_transcriptome": c["scf"],
            "rule_table": c["rules"],
            "isoform_tier": iso_tier,
            "measured_isoform_coverage": [c["coverage"], len(pc_names)],
            "measured_isoform_coverage_note":
                "the number of this gene's protein-coding isoforms that "
                "contain this site, out of all of them. This is the quantity "
                "the isoform tiers approximate, and it is reported whether or "
                "not the tier in force had any content: for a gene whose "
                "shorter isoforms fall below the tier-2 length fraction the "
                "requirement set reduces to the scaffold alone and "
                "`isoform_complete` is a tautology, recorded as "
                "NOT_APPLIED_vacuous_at_this_tier rather than as a pass.",
            "isoform_criterion_vacuous_at_this_tier":
                c["isoform_criterion_vacuous"],
            "other_protein_coding_genes_matched": [],
            "noncoding_locus_matches": c["noncoding_locus_matches"],
            "noncoding_locus_match_biotypes":
                {g: sorted(bg.biotypes.get(g, []))
                 for g in c["noncoding_locus_matches"]},
            "noncoding_locus_matches_obligation":
                "each locus listed above shares at least 16 contiguous "
                "nucleotides with this duplex and is NOT protein-coding. It "
                "is not excluded and it is not dismissed: whether it is "
                "transcribed in HCC1937 has not been measured, and must be "
                "before a plate is run (amendment A1.3).",
            "expected_activity": None,
            "expected_activity_source":
                "no prediction is made. The published rule sets are applied "
                "as filters, not as a model of activity (refusal 56); "
                "measuring activity is what G8 Arm 0 does.",
            "measured_knockdown": None,
            "measured_knockdown_source":
                "not measured. This duplex has never been synthesised, "
                "transfected or assayed.",
            "required_suppression_depth": None,
            "required_suppression_depth_source":
                "not measured. G8 Arm 0 is the experiment that would measure "
                "it; no value may be carried from any model (refusal 55).",
            "novelty_status": "not searched",
            "novelty_source":
                "no sequence search and no patent search has been performed "
                "in this programme (gap G13). The permitted sentence is "
                "'we did not search' (refusal 54).",
        })

    return {
        "gene_symbol": symbol,
        "ensembl_gene": ensg,
        "status": status,
        "scaffold_transcript": scaffold,
        "scaffold_transcript_length": len(sseq),
        "scaffold_choice_reason":
            "the longest protein_coding transcript of this gene whose longest "
            "open reading frame translates EXACTLY to reviewed UniProt entry "
            f"{sc_acc} ({len(protein)} aa). Isoforms that do not reproduce "
            "the reviewed sequence were not used as the scaffold, and a gene "
            "with no such isoform would have stopped this stage (exit 5).",
        "uniprot_accession": sc_acc,
        "uniprot_protein_length": len(protein),
        "orf_1based": [orf_start + 1, orf_end],
        "isoform_census": {
            "transcripts_total": len(idx),
            "protein_coding": len(pc),
            "protein_coding_isoform_ids": pc_names,
            "biotypes": sorted({tx["biotypes"][i] for i in idx}),
        },
        "duplicate_annotations_of_the_target": alias_detail,
        "search_space_tier_applied": space_tier,
        "isoform_tier_applied": iso_tier,
        "isoform_tier_relaxation": relaxation,
        "max_separated_sites_available": max_sep,
        "selection_rule_used": selection_rule,
        "attrition_by_attempt": attempts,
        "candidate_sites_examined": len(space[space_tier]),
        "admissible_candidates": len(cands),
        "duplexes": duplexes,
    }


def design_ntc(bg, counts, cfg):
    import random
    rng = random.Random(NTC_SEED)
    p10 = float(np.percentile(counts, 10))
    for attempt in range(NTC_TRIES):
        t19 = "".join(rng.choice("ACGT") for _ in range(DUPLEX_LEN))
        rules, metrics = compositional_rules(t19)
        core = ["gc_window", "no_homopolymer_run", "no_inverted_repeat",
                "asym_guide_5p_weak", "asym_sense_5p_strong"]
        if not all(rules[k] for k in core):
            continue
        scomp = t19[12:18]
        scf = int(counts[hex_code(scomp)])
        if scf >= p10:
            continue
        if bg.genes_matching(t19):
            continue
        hits = set()
        for a in range(DUPLEX_LEN - NEAR_MATCH_LEN + 1):
            hits |= bg.genes_matching(t19[a:a + NEAR_MATCH_LEN])
        if hits:
            continue
        return {
            "duplex_id": "ARM0-NTC-01",
            "role": "non_targeting_control",
            "sense_rna_19_5to3": to_rna(t19),
            "sense_overhang_3p": OVERHANG,
            "guide_rna_19_5to3": to_rna(revcomp(t19)),
            "guide_overhang_3p": OVERHANG,
            "chemistry": CHEMISTRY_NOTE,
            "gc_fraction": metrics["gc_fraction"],
            "seed_complement_count_whole_transcriptome": scf,
            "seed_complement_10th_percentile_of_background": round(p10, 1),
            "generation":
                f"pseudo-random 19-mers from Python random.Random({NTC_SEED}); "
                f"the first candidate, at attempt {attempt + 1}, satisfying "
                "every compositional rule, a seed-complement count below the "
                "10th percentile of all 4096 hexamers in this background, and "
                f"zero {DUPLEX_LEN}-nt and zero {NEAR_MATCH_LEN}-nt matches "
                "to ANY transcript, coding or not.",
            "verified_zero_19mer_matches": True,
            "verified_zero_16mer_matches": True,
            "caveat":
                "Zero exact matches is not zero off-target activity, and a "
                "designed control is not a validated one. A commercially "
                "validated non-targeting control must be run alongside this "
                "sequence, never instead of it.",
            "expected_activity": None,
            "expected_activity_source": "no prediction is made (refusal 56).",
            "novelty_status": "not searched",
        }
    return None


def check_fields(obj, path="root"):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if FORBIDDEN_FIELD.search(k):
                die(7, f"forbidden field name '{k}' at {path}: this stage may "
                       "not emit an efficacy quantity (refusals 55, 56)")
            check_fields(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_fields(v, f"{path}[{i}]")


def main():
    stack = None
    for i, a in enumerate(sys.argv[1:]):
        if a == "--stack" and i + 2 <= len(sys.argv) - 1:
            stack = sys.argv[i + 2]
    if stack not in STACKS:
        die(8, f"--stack is required and must be one of {sorted(STACKS)}; "
               f"got {stack!r}. There is no default, because the two stacks "
               "answer different questions.")
    cfg = STACKS[stack]

    # Amendment A3.3: taken now, not when the artifact is written, so an edit
    # landing mid-run cannot record a digest the executed code never had.
    me = os.path.abspath(__file__)
    code_digest = sha16_file(me)

    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT is unset or not a directory")
    ref = os.path.join(os.path.dirname(root.rstrip("/")), "reference")
    fa = os.path.join(ref, "transcriptome.fa.gz")
    prot = os.path.join(ref, "human_proteome.fasta.gz")
    t2g = os.path.join(ref, "tx2gene.tsv")
    for p in (fa, prot, t2g):
        if not os.path.isfile(p):
            die(2, f"required input absent: {p}")

    stage = STAGE_BASE if stack == "prereg" else f"{STAGE_BASE}_{stack}"
    outdir = os.path.join(root, "results", stage)
    outjson = os.path.join(outdir, "DUPLEX_ARM0.json")
    outmd = os.path.join(outdir, "DUPLEX_ARM0.md")
    if os.path.exists(outjson) or os.path.exists(outmd):
        die(3, f"{outdir} already holds an artifact; a correction is a new "
               "run under a new stack tag, never an edit in place")

    if set(ARM0_GENES) != {"RPL9", "RPS14", "ALDOA"}:
        die(4, f"the gene set {sorted(ARM0_GENES)} is not the G8 Arm 0 "
               "calibration set. This stage designs calibration duplexes "
               "only; candidate targets wait on Gate M.")

    sys.stderr.write(f"stack {stack}\nreading transcriptome ...\n")
    names, genes, symbols, biotypes, seqs = load_transcriptome(fa)
    tx = {"names": names, "genes": genes, "symbols": symbols,
          "biotypes": biotypes, "seqs": seqs}
    sys.stderr.write(f"  {len(names)} transcripts\n")
    uniprot = load_uniprot(prot, set(ARM0_GENES))
    sys.stderr.write("building background ...\n")
    bg = Background(seqs, symbols, biotypes)
    sys.stderr.write(f"  {len(bg.big)} bases, {len(bg.coding)} coding genes\n")
    sys.stderr.write("counting all 4096 hexamers ...\n")
    counts = hexamer_counts(bg.big)
    scf_median = float(np.median(counts))

    per_gene = []
    for symbol, ensg in ARM0_GENES.items():
        sys.stderr.write(f"designing {symbol} ...\n")
        rec = design_gene(symbol, ensg, tx, uniprot, bg, counts,
                          scf_median, cfg)
        per_gene.append(rec)
        sys.stderr.write(
            f"  {rec['status']}, space tier {rec['search_space_tier_applied']}"
            f", {rec['admissible_candidates']} admissible, "
            f"{len(rec['duplexes'])} emitted\n")

    sys.stderr.write("designing non-targeting control ...\n")
    ntc = design_ntc(bg, counts, cfg)

    for rec in per_gene:
        for d in rec["duplexes"]:
            t = d["target_site_dna_19"]
            if cfg.get("transcript_level_biotype"):
                c, _ = bg.classify_tx(
                    bg.loci_matching(t), rec["gene_symbol"],
                    set(rec.get("duplicate_annotations_of_the_target") or {})
                    | {rec["gene_symbol"]})
            else:
                c, _ = bg.classify(bg.genes_matching(t), rec["gene_symbol"])
            if c:
                die(6, f"{d['duplex_id']} matches protein-coding genes "
                       f"{sorted(c)} at {DUPLEX_LEN} nt")

    out = {
        "stage": stage,
        "stack": stack,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "code_sha256_16": code_digest,
        "code_copy_beside_this_artifact": os.path.basename(me),
        "arm": "G8 Arm 0, calibration",
        "licence_to_run_before_gate_m":
            "docs/G8_TITRATION_DESIGN.md section 9: siRNA sequences for RPL9, "
            "RPS14 and ALDOA 'can run now - these are calibration genes, not "
            "candidates, so they do not wait on Gate M'.",
        "what_this_is":
            "designed candidate duplexes carrying every sequence-level "
            "quantity the design rules require, with the quantities that "
            "have not been measured carried as named empty fields.",
        "what_this_is_not": [
            "not a potency prediction: the rule sets are filters and no "
            "aggregate activity value is emitted (refusals 55, 56)",
            "not a novelty claim: no sequence or patent search has been run "
            "(gap G13, refusal 54)",
            "not a therapeutic: no validated systemic route to a basal-like "
            "breast tumour exists in this programme (refusal 7)",
            "not a reagent: nothing here has been synthesised or assayed",
        ],
        "stack_is_post_hoc": stack != "prereg",
        "amendments": cfg["amendments"],
        "prereg_result_this_stack_amends": AMENDED_FROM[stack],
        "gc_window_source_retrieval": {
            "attempted_utc": "2026-11-25",
            "sources_sought": ["PMID 14758366 (Reynolds 2004)",
                               "PMID 17853862 (Birmingham 2007)"],
            "outcome": "PubMed Central holds no full text for either record, "
                       "so the numeric window remains a convention and is "
                       "labelled one throughout (refusal 57). It is not "
                       "widened to another unsourced number.",
        },
        "inputs": {
            "transcriptome_fa_gz": {"path": fa, "sha256_16": sha16_file(fa),
                                    "n_transcripts": len(names)},
            "human_proteome_fasta_gz": {"path": prot,
                                        "sha256_16": sha16_file(prot)},
            "tx2gene_tsv": {"path": t2g, "sha256_16": sha16_file(t2g)},
            "note": "all three inputs live in Project 1's reference directory "
                    "and were read only; nothing there was written.",
        },
        "design_constants": {
            "duplex_bp": DUPLEX_LEN, "overhang_3p": OVERHANG,
            "cds_offset_nt": CDS_OFFSET_NT, "gc_window": [GC_LO, GC_HI],
            "homopolymer_max_run": HOMOPOLYMER_MAX,
            "inverted_repeat_len": INVREP_LEN,
            "near_match_len": NEAR_MATCH_LEN,
            "min_site_separation_nt": MIN_SITE_SEPARATION,
            "n_primary_per_gene": N_PRIMARY,
            "n_reserve_per_gene": N_RESERVE,
            "seed_positions_guide": [SEED_START, SEED_END],
            "tier2_length_fraction": TIER2_LENGTH_FRACTION,
        },
        "stack_configuration": {k: v for k, v in cfg.items()
                                if k != "amendments"},
        "rules": [{"name": n, "statement": s, "provenance": p}
                  for n, s, p in RULES],
        "background": {
            "concatenated_bases": len(bg.big),
            "transcripts": len(names),
            "protein_coding_gene_symbols": len(bg.coding),
            "median_hexamer_count": scf_median,
            "hexamer_count_definition":
                "occurrences of a hexamer across all transcripts in the "
                "GENCODE FASTA above. NOT the 3'UTR-restricted seed "
                "complement frequency of Anderson 2008 (refusal 58).",
        },
        "genes": per_gene,
        "non_targeting_control": ntc,
        "controls_still_required": [
            "carrier only, at every carrier dose used",
            "untreated",
            "a positive control able to show the assay detects a lethal "
            "phenotype",
            "a target not expressed in HCC1937, to separate siRNA-load "
            "toxicity from target silencing",
            "a commercially validated non-targeting control alongside the "
            "designed one above",
        ],
        "open_gaps_named_by_this_stage": {
            "G13": "no sequence or patent census has ever been run in this "
                   "programme",
            "G14": "no nearest-neighbour thermodynamic parameter table on "
                   "disk, so no duplex free energy was computed; the "
                   "asymmetry rules are compositional proxies",
            "G15": "no UTR annotation on disk, so the seed-complement count "
                   "is over whole transcripts and is not the published "
                   "statistic",
            "G16": "no alignment-based off-target screen (module M10) has "
                   "been run; the exact-match checks here are weaker",
            "G17": "expression of the recorded non-coding matching loci in "
                   "HCC1937 has not been measured, and amendment A1.3 makes "
                   "measuring it a precondition of any plate",
        },
        "before_any_bench_work": [
            "short-tandem-repeat authentication of the working HCC1937 vial",
            "RT-qPCR reference genes validated in HCC1937",
            "a validated immunoblot antibody for each calibration target",
            "expression of every recorded non-coding matching locus in "
            "HCC1937 (gap G17)",
            "the Arm 0 pre-registration of G8 section 7, written and "
            "timestamped before the first plate",
        ],
    }

    check_fields(out)
    os.makedirs(outdir, exist_ok=True)
    # Amendment A3.4, enforcing refusal 60: the instrument ships with its own
    # result, so the freeze cannot depend on anyone remembering.
    shutil.copy2(me, os.path.join(outdir, os.path.basename(me)))
    body = json.dumps(out, indent=2, sort_keys=False)
    with open(outjson, "w") as fh:
        fh.write(body + "\n")
    digest = hashlib.sha256(body.encode()).hexdigest()[:16]

    L = [f"# G8 Arm 0 calibration duplexes — stage {stage}", "",
         f"Artifact digest (sha256[:16] of the JSON body): `{digest}`",
         f"Filter stack: **{stack}**"
         + ("  — amended after reading the pre-registered stack's attrition "
            "table, so this stack is **post-hoc** (refusal 59)."
            if stack != "prereg" else "  — pre-registered."), "",
         "These are **designed candidate duplexes**. Nothing here has been "
         "synthesised, transfected or assayed, no activity is predicted, and "
         "no sequence or patent search has been run — on novelty the only "
         "available sentence is *we did not search*.", ""]
    if cfg["amendments"]:
        L += ["## Amendments in this stack", ""]
        for a in cfg["amendments"]:
            L += [f"**{a['id']} — {a['kind']}**", "",
                  f"- change: {a['change']}", f"- reason: {a['reason']}", ""]
    for rec in per_gene:
        L += [f"## {rec['gene_symbol']} ({rec['ensembl_gene']})", "",
              f"- status: **{rec['status']}**",
              f"- scaffold `{rec['scaffold_transcript']}`, "
              f"{rec['scaffold_transcript_length']} nt; "
              f"{rec['scaffold_choice_reason']}",
              f"- isoforms: {rec['isoform_census']['transcripts_total']} "
              f"total, {rec['isoform_census']['protein_coding']} "
              "protein-coding",
              f"- space tier **{rec['search_space_tier_applied']}**, "
              f"isoform tier **{rec['isoform_tier_applied']}**, "
              f"{rec['admissible_candidates']} admissible of "
              f"{rec['candidate_sites_examined']} examined, of which "
              f"{rec.get('max_separated_sites_available')} can be separated "
              f"by {MIN_SITE_SEPARATION} nt "
              f"(selector: {rec.get('selection_rule_used')})", ""]
        L += ["### Attrition, in the order the rules are applied", "",
              "| space | isoform | examined | admissible | separable | "
              "GC median (in window) | removed by |",
              "|---|---|---:|---:|---:|---|---|"]
        for at in rec["attrition_by_attempt"]:
            top = ", ".join(f"{k} {v}" for k, v in
                            sorted(at["attrition"].items(),
                                   key=lambda kv: -kv[1]) if v)
            g = at.get("gc_fraction_of_examined_sites")
            gtxt = (f"{g['median']:.3f} ({g['inside_the_window']}/"
                    f"{g['sites_with_a_defined_gc']})" if g else "—")
            L.append(f"| {at['space_tier']} | {at['isoform_tier']} | "
                     f"{at['sites_examined']} | {at['admissible']} | "
                     f"{at.get('max_separated', '—')} | {gtxt} | "
                     f"{top or 'nothing'} |")
        L.append("")
        if rec["duplexes"]:
            L += ["| id | role | site | guide 5'→3' | GC | isoform coverage | "
                  "seed-comp count | non-coding matches |",
                  "|---|---|---|---|---:|---:|---:|---|"]
            for d in rec["duplexes"]:
                mc = d.get("measured_isoform_coverage")
                L.append(
                    f"| {d['duplex_id']} | {d['role']} | "
                    f"{d['target_site_1based_on_scaffold'][0]}–"
                    f"{d['target_site_1based_on_scaffold'][1]} | "
                    f"`{d['guide_rna_19_5to3']}`+{OVERHANG} | "
                    f"{d['gc_fraction']:.3f} | "
                    f"{(str(mc[0]) + ' of ' + str(mc[1])) if mc else '—'} | "
                    f"{d['seed_complement_count_whole_transcriptome']} | "
                    f"{', '.join(d['noncoding_locus_matches']) or 'none'} |")
            L.append("")
    if ntc:
        L += ["## Non-targeting control", "",
              f"- guide `{ntc['guide_rna_19_5to3']}`+{OVERHANG}, "
              f"GC {ntc['gc_fraction']:.3f}", f"- {ntc['generation']}",
              f"- {ntc['caveat']}", ""]
    else:
        L += ["## Non-targeting control", "",
              "**Not found** within the pre-registered search budget. "
              "Recorded as a failure, not relaxed.", ""]
    L += ["## Chemistry", "", CHEMISTRY_NOTE, "",
          "## Before any bench work", ""]
    L += [f"- {x}" for x in out["before_any_bench_work"]]
    L.append("")
    with open(outmd, "w") as fh:
        fh.write("\n".join(L) + "\n")

    print(json.dumps({"artifact": outjson, "sha256_16": digest,
                      "stack": stack,
                      "genes": {r["gene_symbol"]: r["status"]
                                for r in per_gene},
                      "emitted": {r["gene_symbol"]: len(r["duplexes"])
                                  for r in per_gene},
                      "ntc": bool(ntc)}, indent=2))


if __name__ == "__main__":
    main()
