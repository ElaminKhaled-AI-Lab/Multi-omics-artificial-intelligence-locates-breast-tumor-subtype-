#!/usr/bin/env python3
"""
Stage 62 - G6 amended: the prior-art census for the ALLOCATION claim set.

Criteria fixed BEFORE this script was written, at
  docs/G6_AMENDED_PREREG_2026-11-30.md
which was itself written on the rulings of
  preregistration/record-31.md  (Ruling 7, option A4)
  preregistration/record-33.md  (Ruling 4)

  G6b-0  protocol power        : Q1, Q2, Q3 retrieved under the blinding rule
  G6b-N  protocol specificity  : decoy N2 returns no collision, by reading
  G6b-1  coverage              : A1-A7 queried on PubMed AND arXiv
  G6b-2  adjudication          : three states, by reading (stage 62b)
  G6b-3  source honesty        : every source answered or NOT REACHED
  G6b-4  identifier verification: every arXiv id pre-registration record 33 cites is resolved

WHY THIS RUN EXISTS AND STAGE 29's POWER DOES NOT TRANSFER.
Stage 29 measured 3-of-3 retrieval in DEPENDENCY-SCREEN vocabulary. All 90 of its
logged queries contain zero allocation vocabulary, and one control was retrieved
by its own tool name. A protocol's power is a property of the protocol AND the
literature it is pointed at, so it has to be remeasured here.

Outputs are immutable; a correction is a new run.
"""
import json, os, re, sys, time, urllib.parse, urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "62_g6_census_amended")
os.makedirs(OUT, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ARXIV = "http://export.arxiv.org/api/query"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
UA = {"User-Agent": "prior-art-census/1.0"}

# ------------------------------------------------------------------ controls
# Relevance established by READING them (see the pre-registration), not by any
# search. Retrieved by identifier, which is a fetch and not a search.
CONTROLS = {
    "Q1": {"pmid": "34285775", "what": "Picard 2021 Comput Struct Biotechnol J 19:3735",
           "doi": "10.1016/j.csbj.2021.06.030",
           "blinded_phrases": ["integration strategies"]},
    "Q2": {"pmid": "36199022", "what": "Li 2022 BMC Bioinformatics 23:412",
           "doi": "10.1186/s12859-022-04962-x",
           "blinded_phrases": ["benchmark study"]},
    "Q3": {"pmid": "31992203", "what": "Jagdhuber 2020 BMC Bioinformatics 21:26",
           "doi": "10.1186/s12859-020-3361-9",
           "blinded_phrases": ["cost-constrained", "greedy forward selection",
                               "genetic algorithms"]},
}
BLINDED_SURNAMES = ["picard", "scott-boyer", "bodein", "perin", "droit",
                    "li y", "mansmann", "hornung", "jagdhuber", "lang m",
                    "stenzl", "neuhaus", "rahnenfuhrer", "rahnenführer"]

def check_blinding(term):
    """A query that breaks the blinding rule is refused, not silently run."""
    low = term.lower()
    bad = []
    for c in CONTROLS.values():
        for p in c["blinded_phrases"]:
            if p in low:
                bad.append(p)
        if c["pmid"] in low or c["doi"].lower() in low:
            bad.append(c["pmid"])
    for s in BLINDED_SURNAMES:
        if re.search(r"\b" + re.escape(s), low):
            bad.append(s)
    for j in ["bmc bioinformatics", "computational and structural biotechnology"]:
        if j in low:
            bad.append(j)
    return bad

LOG = []

def _get(url, timeout=45):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")

def pubmed(term, retmax=25):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term,
                                "retmode": "json", "retmax": retmax})
    d = json.loads(_get(f"{EUTILS}/esearch.fcgi?{q}"))["esearchresult"]
    time.sleep(0.4)
    ids = d.get("idlist", [])
    titles = {}
    if ids:
        q2 = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids[:25]),
                                     "retmode": "json"})
        res = json.loads(_get(f"{EUTILS}/esummary.fcgi?{q2}")).get("result", {})
        time.sleep(0.4)
        for p in ids[:25]:
            rec = res.get(p, {})
            titles[p] = {"title": rec.get("title", ""),
                         "journal": rec.get("fulljournalname", ""),
                         "year": (rec.get("pubdate", "") or "")[:4]}
    return int(d.get("count", 0)), ids, titles, d.get("querytranslation", "")

def arxiv(term, retmax=25):
    q = urllib.parse.urlencode({"search_query": f"all:{term}", "start": 0,
                                "max_results": retmax})
    xml = _get(f"{ARXIV}?{q}")
    time.sleep(3.0)                       # arXiv asks for 3 s between calls
    total = re.search(r"opensearch:totalResults[^>]*>(\d+)<", xml)
    ids = re.findall(r"<id>http://arxiv\.org/abs/([^<]+)</id>", xml)
    tits = re.findall(r"<title>(.*?)</title>", xml, re.S)
    tits = [re.sub(r"\s+", " ", t).strip() for t in tits[1:]]   # [0] is the feed
    titles = {i: {"title": t, "journal": "arXiv", "year": i.split(".")[0][:2]}
              for i, t in zip(ids, tits)}
    return int(total.group(1)) if total else len(ids), ids, titles, f"all:{term}"

def epmc(term, retmax=25):
    q = urllib.parse.urlencode({"query": term, "format": "json",
                                "pageSize": retmax, "resultType": "lite"})
    d = json.loads(_get(f"{EPMC}?{q}"))
    time.sleep(0.4)
    res = d.get("resultList", {}).get("result", [])
    ids = [r.get("id", "") for r in res]
    titles = {r.get("id", ""): {"title": r.get("title", ""),
                               "journal": r.get("journalTitle", "") or r.get("source", ""),
                               "year": str(r.get("pubYear", ""))} for r in res}
    return int(d.get("hitCount", 0)), ids, titles, term

ROUTES = {"pubmed": pubmed, "arxiv": arxiv, "epmc": epmc}

def run(qid, family, route, term, note=""):
    bad = check_blinding(term)
    if bad:
        rec = {"query_id": qid, "family": family, "source": route,
               "query_verbatim": term, "date": RUN, "answered": False,
               "refused_blinding_violation": sorted(set(bad)),
               "records_returned": None, "ids": [], "titles": {}, "note": note}
        LOG.append(rec)
        print(f"[{qid:8s}] REFUSED blinding: {sorted(set(bad))}")
        return rec
    try:
        n, ids, titles, trans = ROUTES[route](term)
        rec = {"query_id": qid, "family": family, "source": route,
               "query_verbatim": term, "query_translation": trans, "date": RUN,
               "answered": True, "records_returned": n, "ids": ids,
               "titles": titles, "note": note}
    except Exception as e:
        rec = {"query_id": qid, "family": family, "source": route,
               "query_verbatim": term, "date": RUN, "answered": False,
               "error": repr(e), "records_returned": None, "ids": [],
               "titles": {}, "note": note}
    LOG.append(rec)
    ok = "" if rec["answered"] else "  *** SOURCE DID NOT ANSWER ***"
    print(f"[{qid:8s}] {route:7s} n={str(rec['records_returned']):>7s}  {term[:88]}{ok}")
    return rec

print(f"=== stage 62  G6 amended prior-art census   {RUN} ===\n")

# ====================================================== G6b-0  protocol power
# The ladder is built from the CLAIM's vocabulary, not the targets'. If a
# protocol speaking the claim's language cannot find these three papers, every
# null this census returns is worthless.
print("--- G6b-0  power ladders, built from claim vocabulary ---")
LADDERS = {
 "Q1": [
  "multi-omics integration machine learning",
  "multi-omics integration machine learning concatenation",
  "multi-omics integration machine learning concatenation number of features",
  "multi-omics early fusion concatenation imbalance number of variables per omics",
  "multi-omics early fusion feature selection even out number of features per block",
 ],
 "Q2": [
  "multi-omics feature selection comparison",
  "multi-omics feature selection number of selected features prediction",
  "multi-omics feature selection per data type versus all data types",
  "multi-omics feature selection separately each omics versus pooled all omics cancer",
  "multi-omics feature selection fixed number of variables cancer datasets classification comparison",
 ],
 "Q3": [
  "feature selection budget constraint",
  "feature selection total budget constraint classification biomarker",
  "feature selection feature costs total budget must be met classification",
  "biomarker feature selection cost limit budget binary classification simulation",
  "cost aware feature selection under a total cost limit biomarker panel",
 ],
}
power = {}
for cid, rungs in LADDERS.items():
    hits = []
    for i, term in enumerate(rungs, 1):
        r = run(f"{cid}-p{i}", "G6b-0_power", "pubmed", term,
                f"must retrieve {CONTROLS[cid]['what']}")
        if r["answered"] and CONTROLS[cid]["pmid"] in r["ids"]:
            hits.append({"rung": i, "term": term,
                         "rank": r["ids"].index(CONTROLS[cid]["pmid"]) + 1,
                         "records": r["records_returned"]})
    power[cid] = {"target": CONTROLS[cid]["what"], "pmid": CONTROLS[cid]["pmid"],
                  "retrieved": len(hits) > 0, "hits": hits,
                  "rungs_run": len(rungs)}
    print(f"    -> {cid}: {'RETRIEVED' if hits else 'NOT RETRIEVED'} "
          f"({len(hits)} of {len(rungs)} rungs)\n")

# ================================================== G6b-N  decoy, yield-matched
print("--- G6b-N  the decoy N2, as a yield-matched ladder ---")
DECOY = [
 "feature budget multi-omics",
 "feature budget multi-omics classifier pseudogenes",
 "per-layer feature budget early fusion multi-omics processed pseudogenes",
 "feature budget multi-omics classifier number of processed pseudogenes selected genes",
]
decoy_recs = []
for i, t in enumerate(DECOY, 1):
    decoy_recs.append(run(f"N2-{i}", "G6b-N_decoy", "pubmed", t,
                          "decoy: FALSE claim, must return no collision"))
for i, t in enumerate(DECOY[:3], 1):
    decoy_recs.append(run(f"N2-x{i}", "G6b-N_decoy", "arxiv", t,
                          "decoy on the new CS route"))

# ====================================================== G6b-1  the claim queries
print("\n--- G6b-1  claims A1-A7 on PubMed, arXiv and Europe PMC preprints ---")
CLAIMS = {
 "A1": ["multi-omics concatenation accuracy lower than single omics layer cancer subtype",
        "multi-omics integration does not outperform gene expression alone breast cancer subtype"],
 "A2": ["multi-omics integration matched total number of features single layer baseline",
        "equal total feature budget comparison multi-omics concatenation versus one omics"],
 "A3": ["allocation of a fixed feature budget across omics layers accuracy",
        "per-omics feature quota equal split versus label driven split accuracy"],
 "A4": ["permuted columns preserving dimensionality control multi-omics integration deficit",
        "dimensionality matched permutation control added omics layers classification"],
 "A5": ["pooled global filter selection equals per block top k selection equivalence",
        "ANOVA F filter selection invariance per block quota pooled ranking identity"],
 "A6": ["oracle upper bound achievable gain feature allocation noise floor benchmark",
        "test fold oracle allocation upper bound improvement multi-omics"],
 "A7": ["feature selection gives copy number no features multi-omics composition of selection",
        "composition of selected features by omics layer copy number methylation expression"],
}
for cid, terms in CLAIMS.items():
    for j, t in enumerate(terms, 1):
        run(f"{cid}-{j}p", f"G6b-1_{cid}", "pubmed", t)
        run(f"{cid}-{j}x", f"G6b-1_{cid}", "arxiv", t)
    run(f"{cid}-1e", f"G6b-1_{cid}", "epmc", terms[0] + " AND (SRC:PPR)")

# ============================================ G6b-4  the pre-registration record-33 identifiers
print("\n--- G6b-4  resolving every arXiv identifier pre-registration record 33 cites ---")
c33 = open(os.path.join(ROOT, "preregistration",
      "record-33.md"), encoding="utf-8").read()
ids33 = sorted(set(re.findall(r"arXiv:(\d{4}\.\d{4,5})", c33)))
print(f"    {len(ids33)} distinct identifiers cited: {', '.join(ids33)}")
idcheck = {}
for aid in ids33:
    try:
        q = urllib.parse.urlencode({"id_list": aid, "max_results": 1})
        xml = _get(f"{ARXIV}?{q}")
        time.sleep(3.0)
        if "<entry>" in xml and "Error" not in xml.split("<title>")[1][:40]:
            tit = re.sub(r"\s+", " ",
                  re.findall(r"<title>(.*?)</title>", xml, re.S)[1]).strip()
            idcheck[aid] = {"resolved": True, "title": tit}
            print(f"    [OK  ] {aid}  {tit[:76]}")
        else:
            idcheck[aid] = {"resolved": False, "title": None}
            print(f"    [FAIL] {aid}  DOES NOT RESOLVE")
    except Exception as e:
        idcheck[aid] = {"resolved": None, "error": repr(e)}
        print(f"    [GAP ] {aid}  {e!r}")

# ===================================================================== outputs
answered = sum(1 for r in LOG if r["answered"])
payload = {
 "stage": 62, "gate": "G6_amended", "run_utc": RUN,
 "prereg": "docs/G6_AMENDED_PREREG_2026-11-30.md",
 "criteria_source": ["preregistration/record-31.md Ruling 7",
                     "preregistration/record-33.md Ruling 4"],
 "controls": CONTROLS, "power_G6b_0": power,
 "decoy_claim_N2": ("the per-layer feature budget of an early-fusion multi-omics "
                    "classifier determines the number of processed pseudogenes "
                    "among the genes it selects"),
 "decoy_queries": [r["query_id"] for r in decoy_recs],
 "arxiv_identifier_check_G6b_4": idcheck,
 "sources_answered": {"pubmed": any(r["source"] == "pubmed" and r["answered"] for r in LOG),
                      "arxiv": any(r["source"] == "arxiv" and r["answered"] for r in LOG),
                      "epmc_preprints": any(r["source"] == "epmc" and r["answered"] for r in LOG)},
 "sources_NOT_REACHED": ["Scopus", "Web of Science", "IEEE Xplore",
                         "ACM Digital Library", "DBLP"],
 "queries_total": len(LOG), "queries_answered": answered,
 "queries_gap": len(LOG) - answered,
 "query_log": LOG,
 "what_this_does_not_do": [
   "It does not adjudicate. Adjudication is stage 62b and is done by READING.",
   "It cannot establish novelty. A null is the null of a stated instrument.",
   "Scopus, Web of Science, IEEE Xplore, ACM DL and DBLP were NOT REACHED.",
   "Consensus is run from the session tool, not from this script; its three-record "
   "ceiling is a plan limit and is never evidence of a thin literature.",
 ],
}
p = os.path.join(OUT, "G6_AMENDED_CENSUS.json")
with open(p, "w") as f:
    json.dump(payload, f, indent=2, sort_keys=False)
print(f"\nwrote {p}")
print(f"power: {sum(1 for v in power.values() if v['retrieved'])} of 3 controls retrieved")
print(f"identifiers: {sum(1 for v in idcheck.values() if v.get('resolved'))} of "
      f"{len(idcheck)} resolved")
print(f"queries: {len(LOG)} executed, {answered} answered, {len(LOG)-answered} gap")
