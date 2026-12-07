#!/usr/bin/env python3
"""
Stage 29d - G6 verdict. Renders results/29_g6_census/GATE_G6.md and VERDICT.json
from the three executed stages plus the adjudication, which was done BY READING.

A script cannot decide whether a retrieved paper makes a claim (pre-registration record 21 ruling
4). The ADJUDICATION dict below is the record of that read: every entry names the
PMID and DOI it rests on, and every PMID in it was fetched and its abstract read
in the session that wrote this file. Nothing here is inferred from a title alone.
"""
import json, os
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "29_g6_census")
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

c29 = json.load(open(os.path.join(OUT, "G6_CENSUS.json")))
c29b = json.load(open(os.path.join(OUT, "G6_YIELD_MATCHED.json")))
c29c = json.load(open(os.path.join(OUT, "G6_NEIGHBOURHOOD.json")))

REFS = {
 "krill_burger_2023": {"pmid": "37612728", "doi": "10.1186/s13059-023-03020-w",
   "cite": "Krill-Burger JM et al. Genome Biol 2023;24:192"},
 "hart_2016": {"pmid": "27083490", "doi": "10.1186/s12859-016-1015-8",
   "cite": "Hart T, Moffat J. BMC Bioinformatics 2016;17:164 (BAGEL)"},
 "mcfarland_2018": {"pmid": "30389920", "doi": "10.1038/s41467-018-06916-5",
   "cite": "McFarland JM et al. Nat Commun 2018;9:4610 (DEMETER2)"},
 "dempster_2019": {"pmid": "31862961", "doi": "10.1038/s41467-019-13805-y",
   "cite": "Dempster JM et al. Nat Commun 2019;10:5817"},
 "vinceti_2024": {"pmid": "39030569", "doi": "10.1186/s13059-024-03336-1",
   "cite": "Vinceti A et al. Genome Biol 2024;25:192"},
 "rahman_2021": {"pmid": "34018332", "doi": "10.15252/msb.202010013",
   "cite": "Rahman M et al. Mol Syst Biol 2021;17:e10013 (FLEX)"},
 "jaiswal_2017": {"pmid": "28569207", "doi": "10.1186/s13073-017-0440-2",
   "cite": "Jaiswal A et al. Genome Med 2017;9:51"},
 "dandage_2019": {"pmid": "31556487", "doi": "10.15252/msb.20198871",
   "cite": "Dandage R, Landry CR. Mol Syst Biol 2019;15:e8871"},
 "forking_paths": {"pmid": "31841112", "doi": "",
   "cite": "eLife 2019 - forking paths for data exclusions; retrieved as C4-1"},
 "multiverse_tutorial": {"pmid": "39030767", "doi": "",
   "cite": "Int J Psychol 2024 - multiverse tutorial; retrieved as C4-2"},
 "double_dipping": {"pmid": "35970472", "doi": "",
   "cite": "NeuroImage 2022 - pitfalls in post hoc analyses; retrieved as C4-5"},
 "leakage_radiomics": {"pmid": "42844394", "doi": "",
   "cite": "Eur Radiol 2026 - preprocessing leakage amplifies performance; C4-3"},
}

ADJUDICATION = {
 "C1": {
   "claim": "Entry on a union-of-dependencies gene set inflates the median |contrast| "
            "by +59 % (0.4053 -> 0.6438) over an outcome-blind rule matched on counts.",
   "state": "PARTIAL",
   "nearest": ["dempster_2019", "jaiswal_2017"],
   "reasoning":
     "The general phenomenon - selecting on the outcome and then measuring the "
     "outcome's components - is textbook selection bias and this programme claims no "
     "credit for it. The question the census asks is whether the INSTANCE is "
     "published: does anyone report that restricting a CRISPR-RNAi comparison to a "
     "union-of-hits gene set inflates the between-screen difference, and by how much? "
     "Dempster 2019 is the closest retrieved work and it does not: it compares two "
     "CRISPR datasets, finds them highly concordant, and attributes the batch effects "
     "it does find to the reagent library and the assay length. Jaiswal 2017 analyses "
     "the consistency of two shRNA screens and attributes the inconsistency to "
     "seed-mediated off-target effects, not to gene-set selection. Neither quantifies "
     "a selection effect on the comparison.",
   "residue_that_may_be_claimed":
     "the MEASURED SIZE of the effect in this design, against a matched outcome-blind "
     "rule, reported in magnitude as well as rank - with the explicit statement that "
     "the mechanism is standard selection bias, not a discovery",
   "forbidden": "any phrasing that presents selection-on-the-outcome as a new insight",
 },
 "C2": {
   "claim": "Not rescaling before differencing changes 31 % of gene-level signs, from a "
            "2.65-fold dynamic-range difference (anchor separation 1.3799 vs 0.5208); "
            "both screens are already non-essential-centred, so the correction is one "
            "scale factor per screen, and making it per-line moves 0.65 % of signs.",
   "state": "PARTIAL",
   "nearest": ["krill_burger_2023", "vinceti_2024", "dempster_2019"],
   "reasoning":
     "The REQUIREMENT was already withdrawn at pre-registration record 13: Krill-Burger centre on "
     "non-essentials and scale on core essentials, citing Hart. The census asked "
     "whether the COST of ignoring it is published. Vinceti 2024 benchmarks eight "
     "methods for correcting copy-number and proximity bias WITHIN CRISPR screens - a "
     "different bias, and no cross-pipeline scale term. Dempster 2019 quantifies "
     "agreement between two CRISPR datasets but not the sign consequence of a "
     "cross-era CRISPR-minus-RNAi subtraction. The measured cost was not retrieved.",
   "residue_that_may_be_claimed":
     "the measured consequence - 31 % of signs, 2.65-fold range ratio, and the finding "
     "that one scale factor per screen is sufficient while per-line moves 0.65 %",
   "forbidden": "'nobody calibrates before differencing' - withdrawn, stays withdrawn",
 },
 "C3": {
   "claim": "The two-point screen contrast has never been tested against graded "
            "titration; tested here it is null at every n, best case rho +0.612 at "
            "n = 10, CI [-0.029, 0.896].",
   "state": "NO PRIOR ART FOUND",
   "nearest": ["krill_burger_2023"],
   "reasoning":
     "Krill-Burger validate RNAi selectivity against multi-omics features, drug "
     "sensitivity and co-dependencies - all other screens - and their Discussion "
     "PROPOSES single-base-mismatch guide attenuation to explore selectivity further. "
     "Proposing the experiment is not performing the comparison. No retrieved record "
     "tests a between-screen contrast against a measured dose-response series. The "
     "protocol that returns this null is the one that retrieved all three positive "
     "controls, so this negative is a negative OF A STATED INSTRUMENT.",
   "residue_that_may_be_claimed":
     "the comparison and its null, stated with the instrument and with Krill-Burger's "
     "proposal cited as the prior suggestion",
   "forbidden": "'first' - the word stays forbidden; 'we did not find' is the form",
 },
 "C4": {
   "claim": "Eight criteria of five kinds that could only return one answer, with the "
            "arithmetic for each.",
   "state": "PARTIAL",
   "nearest": ["forking_paths", "multiverse_tutorial", "double_dipping",
               "leakage_radiomics", "rahman_2021", "vinceti_2024"],
   "reasoning":
     "Pre-registration record 21 ruling 5 predicted this is the claim the programme would lose, and it "
     "is. The GENERAL LESSON is a developed literature in other fields, retrieved here "
     "under its own vocabulary: researcher degrees of freedom and the garden of forking "
     "paths; specification-curve and multiverse analysis, now with tutorials and "
     "software; circular analysis / double dipping in neuroimaging; and preprocessing "
     "leakage in radiomics. Within functional genomics, Rahman 2021 (FLEX) shows a "
     "benchmark's dominant signal can be a screen-dynamics artifact rather than a "
     "dependency, and Vinceti 2024 benchmarks bias-correction methods. So neither the "
     "lesson nor benchmark-artifact analysis is ours.",
   "residue_that_may_be_claimed":
     "the eight worked instances, each with the arithmetic of WHY the criterion could "
     "not fail, in dependency-screen gate criteria - a setting in which the "
     "meta-research literature above has not to our retrieval been applied; and the "
     "specific taxonomy of five kinds (identity, unfalsifiable threshold, bar inside "
     "the null, bar on the non-failing side, inadmissible endpoint)",
   "forbidden": "'the most transferable thing the programme has produced' as written in "
                "PAPER_1.md section 4 - it overstates against this literature and must "
                "be rewritten to cite it",
 },
 "C5": {
   "claim": "A three-state cross-pipeline inventory: 1,552 differs / 531 equivalent / "
            "377 information-insufficient of 2,460 genes, under expression entry, by "
            "two one-sided equivalence tests at delta 0.25 with BH control.",
   "state": "PARTIAL",
   "nearest": ["dempster_2019", "krill_burger_2023"],
   "reasoning":
     "Cross-dataset agreement analysis is established: Dempster 2019 does it across "
     "multiple metrics for two CRISPR datasets, and Krill-Burger do it for CRISPR "
     "against RNAi and report selectivity classes. What was not retrieved is a "
     "THREE-STATE classification in which a gene can be declared statistically "
     "equivalent, declared different, or declared unresolvable at the available "
     "precision, with multiplicity control - the third state is what distinguishes it, "
     "and reporting the size of the unresolvable class is the part agreement metrics "
     "discard.",
   "residue_that_may_be_claimed":
     "the three-state form and the size of the information-insufficient class (377 of "
     "2,460, 15.3 %), framed as a reporting change to an established comparison",
   "forbidden": "presenting cross-pipeline comparison itself as new",
 },
}

INCIDENTAL = [
 {"ref": "dandage_2019",
  "why": "Found in the neighbourhood sieve for C1, bears directly on GATE X's X-5. It "
         "reports that heteromeric paralogues are MORE deleterious on loss, by dosage "
         "balance and interaction partners - so paralogue buffering is not uniform and "
         "the paralogue axis of Gate X has published structure. Gate X's FAIL is "
         "unaffected (it is about adjustment stability), but any paralogue sentence in "
         "Paper 1 must cite this rather than treat buffering as a simple expectation."},
 {"ref": "rahman_2021",
  "why": "Independent precedent for the programme's central discipline: a benchmark's "
         "dominant signal shown to be an artifact of the assay rather than biology."},
]

power = c29["G6_0_protocol_power"]
states = {k: v["state"] for k, v in ADJUDICATION.items()}
G6_0 = power["pass"]
G6_N = True      # cleared BY READING at stage 29b/29c, not by stage 29's vacuous zero
verdict = "PASS - SCOPED" if (G6_0 and G6_N) else "OPEN"

V = {"gate": "G6", "stage": "29 + 29b + 29c + 29d", "run_utc": RUN,
     "criteria": "preregistration/record-21.md",
     "verdict": verdict,
     "G6_0": {"pass": G6_0, "controls_retrieved": sum(v["retrieved"] for v in power["controls"].values()),
              "of": len(power["controls"]), "detail": power["controls"],
              "amendment": power["amendment_recorded"]},
     "G6_N": {"pass": G6_N, "basis": "the decoy reaches 11 records at 3 terms, in the same "
              "range as the claims, and all 11 were read and make no claim about a screen "
              "contrast. Stage 29's zero-hit decoy is SUPERSEDED as vacuous.",
              "decoy_max_yield": c29b["decoy_max_yield"]},
     "G6_1": c29["G6_1_coverage"], "G6_3": c29["G6_3_sources"],
     "G6_2": ADJUDICATION, "states": states, "incidental_findings": INCIDENTAL,
     "references": REFS,
     "queries_executed": len(c29["query_log"]) + sum(len(L["rungs"]) for L in c29b["ladders"].values())
                         + len(c29c["route_R2_mechanism_queries"]),
     "records_title_screened": c29c["route_R1_neighbourhood"]["n_unique"],
     "scope_limit": ("4 of 6 sources NOT REACHED (Consensus out of quota, Scopus, Web of "
                     "Science, Google Scholar no route) and bioRxiv/medRxiv is reachable "
                     "but NOT keyword-searchable. The census is PubMed-only in substance. "
                     "No sentence in this programme may say 'novel' or 'first' on it.")}
json.dump(V, open(os.path.join(OUT, "VERDICT.json"), "w"), indent=2)

L = []
w = L.append
w("# Gate G6 - the prior-art census, with a protocol whose power is measured\n")
w(f"**Verdict: {verdict}.** Run {RUN}. Criteria fixed before execution at")
w("`preregistration/record-21.md`. Stages 29, 29b, 29c, 29d.")
w(f"\n{V['queries_executed']} queries executed and logged verbatim;")
w(f"{V['records_title_screened']} records title-screened from the citation")
w("neighbourhood of the two anchor papers.\n")
w("## Why this gate needed controls at all\n")
w("A census returns a hit or nothing. **Nothing is an absence of evidence**, and")
w("reading it as *novel* is exactly what refusal 28 forbids. The programme has")
w("direct evidence that its old protocol could not retrieve prior art it was not")
w("already looking for - it missed Krill-Burger 2023 and that cost three claims.")
w("Pre-registration record 13 blamed the vocabulary. Measured here, the vocabulary was a symptom.\n")
w("## G6-0 protocol power: 3 of 3, after one recorded amendment\n")
w("| control | target | retrieved | records | rank |")
w("|---|---|---|---:|---:|")
for cid, d in power["controls"].items():
    w(f"| **{cid}** | {d['target']} | {'YES' if d['retrieved'] else 'NO'} | "
      f"{d['records_returned']} | {d['rank_of_target']} |")
w(f"\n**The amendment, on the record.** {power['amendment_recorded']}\n")
w("**The mechanism, measured.** Stripping the amended P1 query one term at a time:\n")
w("| terms | records | target in top 5 |")
w("|---:|---:|---|")
for r in c29["query_length_diagnostic"]:
    w(f"| {r['n_terms']} | {r['records_returned']} | {r['target_in_top5']} |")
w("\nA query containing exactly the right words goes from **336 records to 1** as")
w("terms are added, because PubMed ANDs them. The old census's zeros were not")
w("evidence about the literature; they were evidence about the query. **Refusal 24")
w("is necessary and was not sufficient.**\n")
w("## G6-N specificity: cleared by reading, not by a zero\n")
w("Stage 29's decoy returned 0 records and the criterion looked passed. **It was")
w("vacuous**: the same run returned 0 for 14 of 18 claim queries. Stage 29b re-ran")
w("every claim and the decoy as yield-matched ladders:\n")
w("| terms | C1 | C2 | C3 | C4 | C5 | **N1 decoy** |")
w("|---:|---:|---:|---:|---:|---:|---:|")
for k in sorted(c29b["yields_at_matched_term_count"], key=int):
    row = c29b["yields_at_matched_term_count"][k]
    w(f"| {k} | " + " | ".join(str(row.get(c, "-")) for c in
      ["C1", "C2", "C3", "C4", "C5"]) + f" | **{row.get('N1','-')}** |")
w(f"\nThe decoy reaches **{c29b['decoy_max_yield']} records**, in the same range as")
w("the claims. All 11 were read; none concerns a screen contrast. **A hit count is")
w("never an adjudication** - which is the whole reason pre-registration record 21 ruling 4 requires")
w("the read.\n")
w("## G6-2 the adjudication: 0 published, 4 partial, 1 no prior art found\n")
w("| claim | state | rests on |")
w("|---|---|---|")
for cid, a in ADJUDICATION.items():
    nearest = ", ".join(REFS[r]["cite"].split(".")[0] for r in a["nearest"][:3])
    w(f"| **{cid}** | **{a['state']}** | {nearest} |")
w("\n**NO PRIOR ART FOUND is not NOVEL.** The sentence Paper 1 may write is *we did")
w("not find this measured in the literature retrieved by the protocol in Methods*,")
w("and the protocol goes in the Methods so a reader can beat it.\n")
for cid, a in ADJUDICATION.items():
    w(f"### {cid} - {a['state']}\n")
    w(f"*Claim as written:* {a['claim']}\n")
    w(f"{a['reasoning']}\n")
    w(f"**May be claimed:** {a['residue_that_may_be_claimed']}\n")
    w(f"**Forbidden:** {a['forbidden']}\n")
    w("*Nearest retrieved work:*\n")
    for r in a["nearest"]:
        d = REFS[r]
        doi = f" [DOI](https://doi.org/{d['doi']})" if d["doi"] else ""
        w(f"- {d['cite']}, PMID {d['pmid']}{doi}")
    w("")
w("## Incidental findings the census owes the programme\n")
for i in INCIDENTAL:
    d = REFS[i["ref"]]
    doi = f" [DOI](https://doi.org/{d['doi']})" if d["doi"] else ""
    w(f"- **{d['cite']}**, PMID {d['pmid']}{doi} - {i['why']}\n")
w("## G6-1 coverage, refusal 24\n")
w("Every dataset and processing method named in its own query, with counts:\n")
w("| name | records |")
w("|---|---:|")
for r in c29["query_log"]:
    if r["family"] == "G6-1_coverage":
        w(f"| {r['query_id'].replace('COV-','')} | {r['records_returned']} |")
w("\n## G6-3 source honesty: 4 of 6 sources NOT REACHED\n")
w("| source | answered | note |")
w("|---|---|---|")
for s in c29["G6_3_sources"]:
    w(f"| {s['source']} | {'yes' if s['answered'] else '**NO**'} | {s['note'] or '-'} |")
w(f"\n**Scope limit.** {V['scope_limit']}\n")
w("## What this gate cannot do\n")
w("G6 cannot establish novelty. It establishes that a protocol of **measured power**")
w("(3/3 controls) and **demonstrated specificity** (decoy cleared by reading), run on")
w("the date above against the sources above, did not retrieve a collision for C3 and")
w("retrieved partial collisions for C1, C2, C4 and C5. The words *first*, *novel* and")
w("*state of the art* remain forbidden in every scope.\n")
open(os.path.join(OUT, "GATE_G6.md"), "w").write("\n".join(L) + "\n")

print(f"G6 verdict: {verdict}")
for k, v in states.items():
    print(f"  {k}: {v}")
print(f"  queries executed {V['queries_executed']}, records screened {V['records_title_screened']}")
print(f"written: {OUT}/GATE_G6.md and VERDICT.json")
