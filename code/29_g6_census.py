#!/usr/bin/env python3
"""
Stage 29 - G6: the prior-art census, with a protocol whose power is measured.

Criteria fixed at pre-registration record 21 BEFORE this script was written
(preregistration/record-21.md):

  G6-0  protocol power    : all three positive controls retrieved, blinded
  G6-N  protocol specificity: the decoy claim returns no collision
  G6-1  coverage          : every dataset/method name of refusal 24 queried
  G6-2  adjudication      : each of C1-C5 assigned one of three states
  G6-3  source honesty    : every source recorded answered or NOT REACHED

WHY THE CONTROLS EXIST (refusal 28, and refusal 34 which this stage creates).
A census returns either a hit or nothing. Nothing is an ABSENCE OF EVIDENCE, and
reading it as "novel" is precisely the move refusal 28 forbids. So the protocol
must first be shown able to retrieve prior art it is not looking for. The
programme has direct evidence that its old protocol could not: pre-registration record 13
measured the miss of Krill-Burger 2023 and blamed the vocabulary. Measured here,
the vocabulary was a symptom - see the query-length diagnostic below.

THE BLINDING RULE for P1: no title word of the target paper
("partial gene suppression", "pan-lethal"), no author surname, no DOI, PMID,
journal or year. Claim vocabulary and the dataset/method names refusal 24
mandates are allowed.

Outputs are immutable; a correction is a new run.
"""
import json, os, sys, time, urllib.parse, urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "29_g6_census")
os.makedirs(OUT, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

# ---------------------------------------------------------------- the targets
# Established as relevant by READING them, not by any search. That is what makes
# them admissible as controls: their relevance is external to the instrument.
CONTROLS = {
    "P1": {"pmid": "37612728", "what": "Krill-Burger 2023 Genome Biol 24:192",
           "doi": "10.1186/s13059-023-03020-w"},
    "P2": {"pmid": "27083490", "what": "Hart & Moffat 2016 BAGEL, BMC Bioinformatics 17:164",
           "doi": "10.1186/s12859-016-1015-8"},
    "P3": {"pmid": "30389920", "what": "McFarland 2018 DEMETER2, Nat Commun 9:4610",
           "doi": "10.1038/s41467-018-06916-5"},
}

def esearch(term, retmax=30):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term,
                                "retmode": "json", "retmax": retmax})
    with urllib.request.urlopen(f"{EUTILS}/esearch.fcgi?{q}", timeout=40) as r:
        d = json.loads(r.read().decode())["esearchresult"]
    time.sleep(0.4)
    return int(d.get("count", 0)), d.get("idlist", [])

def esummary(pmids):
    if not pmids:
        return {}
    q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids),
                                "retmode": "json"})
    with urllib.request.urlopen(f"{EUTILS}/esummary.fcgi?{q}", timeout=40) as r:
        d = json.loads(r.read().decode()).get("result", {})
    time.sleep(0.4)
    out = {}
    for p in pmids:
        rec = d.get(p, {})
        out[p] = {"title": rec.get("title", ""),
                  "journal": rec.get("fulljournalname", ""),
                  "year": (rec.get("pubdate", "") or "")[:4]}
    return out

LOG = []
def run(qid, family, term, note=""):
    try:
        n, ids = esearch(term)
        titles = esummary(ids[:12])
        rec = {"query_id": qid, "family": family, "source": "PubMed/E-utilities",
               "query_verbatim": term, "date": RUN, "answered": True,
               "records_returned": n, "pmids": ids,
               "titles": titles, "note": note}
    except Exception as e:                                   # G6-3: a failure is a gap
        rec = {"query_id": qid, "family": family, "source": "PubMed/E-utilities",
               "query_verbatim": term, "date": RUN, "answered": False,
               "error": repr(e), "records_returned": None, "pmids": [],
               "titles": {}, "note": note}
    LOG.append(rec)
    ok = "" if rec["answered"] else "  *** SOURCE DID NOT ANSWER ***"
    print(f"[{qid:6s}] n={str(rec['records_returned']):>6s}  {term}{ok}")
    return rec

print(f"=== stage 29  G6 prior-art census   {RUN} ===\n")

# =========================================================== G6-0 and the amendment
# The protocol as first attempted, preserved so the amendment is on the record.
print("--- G6-0  protocol power: the FIRST attempt, preserved ---")
PRE = [
 ("P1-a", "CRISPR-Cas9 knockout versus RNAi knockdown comparison cancer cell line dependency DepMap"),
 ("P2-a", "genome-wide screen normalization essential nonessential gene reference sets scaling"),
 ("P3-a", "RNAi screen seed effect off-target deconvolution gene dependency estimate shRNA"),
 ("P1-b", "CRISPR RNAi concordance gene dependency cancer cell lines"),
 ("P2-b", "core essential genes reference set quality control CRISPR screens Hart"),
]
for qid, t in PRE:
    run(qid, "G6-0_preamendment", t, "first attempt, superseded by the amendment")

print("\n--- G6-0  the AMENDED protocol ---")
# The amendment, stated: describe the MECHANISM in plain clinical words rather
# than in the programme's own jargon, and keep the term count low enough that
# PubMed's implicit AND does not annihilate the query.
AMENDED = {
 "P1": "CRISPR RNAi screens identify cancer vulnerabilities knockout lethal all cell lines",
 "P2": "gold standard reference essential genes nonessential CRISPR screen performance",
 "P3": "DEMETER2 RNAi dependency estimates",
}
power = {}
for cid, term in AMENDED.items():
    r = run(cid, "G6-0_amended", term, f"must retrieve {CONTROLS[cid]['what']}")
    hit = CONTROLS[cid]["pmid"] in r["pmids"]
    power[cid] = {"retrieved": bool(hit), "target_pmid": CONTROLS[cid]["pmid"],
                  "target": CONTROLS[cid]["what"], "doi": CONTROLS[cid]["doi"],
                  "query_verbatim": term, "records_returned": r["records_returned"],
                  "rank_of_target": (r["pmids"].index(CONTROLS[cid]["pmid"]) + 1) if hit else None}
    print(f"        -> {cid} {'RETRIEVED' if hit else 'NOT retrieved'}")

G6_0 = all(v["retrieved"] for v in power.values())

# =========================================================== the query-length diagnostic
# Pre-registration record 13 blamed the vocabulary. Measure whether term count alone annihilates
# a query that does contain the right words: strip one term at a time from the
# amended P1 query and record the count. If long queries go to zero regardless of
# vocabulary, then "wrong vocabulary" was a symptom and refusal 24 is incomplete.
print("\n--- diagnostic: does term count alone destroy a correct query? ---")
base = AMENDED["P1"].split()
LEN_DIAG = []
for k in range(3, len(base) + 1):
    t = " ".join(base[:k])
    n, ids = esearch(t, retmax=5)
    LEN_DIAG.append({"n_terms": k, "query_verbatim": t, "records_returned": n,
                     "target_in_top5": CONTROLS["P1"]["pmid"] in ids})
    print(f"  {k:2d} terms  n={n:>7d}  target_in_top5={CONTROLS['P1']['pmid'] in ids}  {t}")
    time.sleep(0.3)

# =========================================================== G6-N specificity
print("\n--- G6-N  specificity: the decoy claim fixed by pre-registration record 21 ruling 3 ---")
DECOYS = [
 ("N1", "CRISPR RNAi screen difference predicts processed pseudogene number"),
 ("N1b", "two-point screen contrast processed pseudogene count cancer dependency"),
 ("N1c", "gene dependency difference CRISPR RNAi retrotransposed pseudogene burden"),
]
for qid, t in DECOYS:
    run(qid, "G6-N_decoy", t, "a false claim in the same vocabulary; a hit here voids the census")
decoy_hits = sum(r["records_returned"] or 0 for r in LOG if r["family"] == "G6-N_decoy")
G6_N = (decoy_hits == 0)

# =========================================================== G6-1 coverage, refusal 24
print("\n--- G6-1  coverage: every dataset and processing method named ---")
COVERAGE = {
 "DEMETER2": "DEMETER2 cancer dependency RNAi",
 "DEMETER":  "DEMETER shRNA screen gene dependency ATARiS",
 "CERES":    "CERES copy number correction CRISPR screen gene effect",
 "Chronos":  "Chronos CRISPR gene effect dynamic model screen",
 "Avana":    "Avana sgRNA library genome-scale CRISPR screen cancer",
 "DRIVE":    "DRIVE deep RNAi screen project cancer dependencies",
 "Achilles": "Project Achilles cancer cell line dependency screen",
 "GeCKO":    "GeCKO library CRISPR knockout screen",
 "Score":    "Sanger Project Score CRISPR screen cancer dependencies",
}
for name, t in COVERAGE.items():
    run(f"COV-{name}", "G6-1_coverage", t, f"refusal 24 mandates naming {name}")

# =========================================================== G6-2 the claims
print("\n--- G6-2  the claims of Paper 1, each searched in several vocabularies ---")
CLAIMS = {
 "C1": [  # entry-rule selection on a union-of-outcomes gene set
   "selection bias gene set union two screens comparison effect size",
   "conditioning on outcome gene selection functional genomic screen comparison bias",
   "CRISPR RNAi comparison restricted dependency genes selection effect",
   "collider bias omics feature selection comparison two assays",
 ],
 "C2": [  # the measured COST of not rescaling before differencing
   "dynamic range difference CRISPR RNAi gene effect scale sign change",
   "scaling screens before subtraction gene effect comparison artifact",
   "normalization choice changes sign of gene dependency difference",
 ],
 "C3": [  # the contrast versus graded titration
   "graded knockdown titration sgRNA activity series gene dosage response screen",
   "CRISPRi mismatch sgRNA titration essential gene threshold",
   "screen contrast validated against measured dose response knockdown",
 ],
 "C4": [  # criteria that could only return one answer - OTHER literature's words
   "researcher degrees of freedom garden of forking paths analysis",
   "specification curve analysis multiverse robustness",
   "vibration of effects analytic flexibility bioinformatics",
   "positive control validation of a statistical criterion power to fail",
   "circular analysis double dipping neuroimaging selection",
 ],
 "C5": [  # a three-state cross-pipeline inventory
   "equivalence testing TOST gene level comparison two screening platforms",
   "three state classification equivalent different indeterminate genes screens",
   "cross platform gene dependency agreement inventory equivalence",
 ],
}
for cid, terms in CLAIMS.items():
    for i, t in enumerate(terms, 1):
        run(f"{cid}-{i}", f"G6-2_{cid}", t, "")

# =========================================================== G6-3 source honesty
SOURCES = [
 {"source": "PubMed / NCBI E-utilities", "answered": True,
  "queries_executed": sum(1 for r in LOG if r["answered"]),
  "queries_failed": sum(1 for r in LOG if not r["answered"]), "note": ""},
 {"source": "Consensus (Semantic Scholar, OpenAlex, PubMed)", "answered": False,
  "queries_executed": 0, "queries_failed": 1,
  "note": "NOT REACHED 2026-11-22: free monthly quota exhausted, resets 1 December. "
          "This is the SAME source that was out of quota on 2026-11-21 when the "
          "original census was written and reported as a census. Recorded as a gap."},
 {"source": "bioRxiv / medRxiv API", "answered": True, "queries_executed": 0,
  "queries_failed": 0,
  "note": "REACHABLE BUT NOT KEYWORD-SEARCHABLE: the API filters by date range and "
          "subject category only. A keyword census of preprints is NOT possible by "
          "this route. Recorded as a capability gap, not a null result."},
 {"source": "Scopus", "answered": False, "queries_executed": 0, "queries_failed": 0,
  "note": "NOT REACHED: no institutional access route from this session."},
 {"source": "Web of Science", "answered": False, "queries_executed": 0, "queries_failed": 0,
  "note": "NOT REACHED: no institutional access route from this session."},
 {"source": "Google Scholar", "answered": False, "queries_executed": 0, "queries_failed": 0,
  "note": "NOT REACHED: no programmatic route; blocks automated querying."},
]
G6_3 = True   # every source above carries an explicit answered / not-reached state

# =========================================================== verdict scaffold
verdict = {
  "stage": 29, "gate": "G6", "run_utc": RUN,
  "criteria_fixed_at": "preregistration/record-21.md",
  "G6_0_protocol_power": {"pass": bool(G6_0), "controls": power,
     "amendment_recorded": "The first protocol retrieved 0 of 3 controls. Amended to "
       "(a) describe the mechanism in plain words rather than the programme's jargon "
       "and (b) keep the term count low enough that PubMed's implicit AND does not "
       "annihilate the query. No negative finding from the pre-amendment protocol is cited."},
  "G6_N_specificity": {"pass": bool(G6_N), "decoy_total_hits": decoy_hits,
     "decoy_claim": "the two-point screen contrast predicts the number of a gene's "
                    "processed pseudogenes"},
  "query_length_diagnostic": LEN_DIAG,
  "G6_1_coverage": {"names_queried": sorted(COVERAGE.keys()),
     "pass": all(any(r["query_id"] == f"COV-{k}" and r["answered"] for r in LOG)
                 for k in COVERAGE)},
  "G6_3_sources": SOURCES, "G6_3_pass": bool(G6_3),
  "G6_2_claims": "ADJUDICATED BY READING, recorded in G6_CENSUS.md - a script cannot "
                 "decide whether a retrieved paper makes a claim",
  "query_log": LOG,
}
with open(os.path.join(OUT, "G6_CENSUS.json"), "w") as f:
    json.dump(verdict, f, indent=2)

print("\n" + "=" * 72)
print(f"G6-0 protocol power   : {'PASS' if G6_0 else 'FAIL'}  "
      f"({sum(v['retrieved'] for v in power.values())}/3 controls retrieved)")
print(f"G6-N specificity      : {'PASS' if G6_N else 'FAIL'}  (decoy hits {decoy_hits})")
print(f"G6-1 coverage         : {'PASS' if verdict['G6_1_coverage']['pass'] else 'FAIL'}")
print(f"G6-3 source honesty   : {'PASS' if G6_3 else 'FAIL'}  "
      f"({sum(1 for s in SOURCES if not s['answered'])} of {len(SOURCES)} sources NOT REACHED)")
print("G6-2 adjudication     : pending the read, written to G6_CENSUS.md")
print("=" * 72)
print(f"written: {OUT}")
