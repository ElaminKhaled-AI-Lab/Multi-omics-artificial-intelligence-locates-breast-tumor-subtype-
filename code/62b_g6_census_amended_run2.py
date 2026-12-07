#!/usr/bin/env python3
"""
Stage 62b - G6 amended, RUN 2, after a recorded protocol amendment.

STAGE 62 FAILED G6b-0: it retrieved 1 of 3 positive controls. Under the
pre-registration (docs/G6_AMENDED_PREREG_2026-11-30.md section 1) and pre-registration record 21
ruling 2, the protocol is amended, the amendment is recorded with what was added,
the controls are re-run, and NO NEGATIVE FINDING FROM THE PRE-AMENDMENT PROTOCOL
IS CITED. Stage 62's claim-query zeros are therefore void as evidence; they are
kept only as the record of a protocol without power.

THE AMENDMENT, in three parts, each with the measurement that forced it.

 (1) The claim's vocabulary does not contain the literature's taxonomy.
     Ladders built only from this programme's words - feature budget, allocation,
     per-layer, concatenation - retrieved 0 of 2 omics controls. Adding the
     field's own standard taxonomy terms retrieves both:
       Q1 "early intermediate late"          (fusion-stage taxonomy)  n=9,  rank 9
       Q2 "filter embedded wrapper"          (selection-method taxonomy) n=1, rank 1
     Neither phrase is a title word, an author, a DOI, a PMID, a journal or a
     year of its target, so the blinding rule holds. This is the stage-29 lesson
     in a new literature: a census conducted in a programme's own words returns
     false nulls, and the false nulls look like findings.

 (2) The arXiv route as first written was not a search.
     `all:<multi word phrase>` is OR-combined by the arXiv API, so stage 62's
     arXiv counts of 0.7-1.6 million are the size of the OR, not of a literature.
     Every arXiv count in stage 62 is void. Run 2 uses quoted field-qualified
     terms joined by AND.

 (3) The Europe PMC route failed on 3 of 7 queries.
     Long unquoted free text with a parenthesised source filter returns an error,
     recorded as a gap. Run 2 quotes each phrase and ANDs `SRC:PPR`.

Criteria unchanged from the pre-registration. Outputs immutable.
"""
import json, os, re, time, urllib.parse, urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "62_g6_census_amended")
os.makedirs(OUT, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ARXIV = "http://export.arxiv.org/api/query"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
UA = {"User-Agent": "prior-art-census/1.0"}

CONTROLS = {
    "Q1": {"pmid": "34285775", "what": "Picard 2021 Comput Struct Biotechnol J 19:3735",
           "doi": "10.1016/j.csbj.2021.06.030", "blinded_phrases": ["integration strategies"]},
    "Q2": {"pmid": "36199022", "what": "Li 2022 BMC Bioinformatics 23:412",
           "doi": "10.1186/s12859-022-04962-x", "blinded_phrases": ["benchmark study"]},
    "Q3": {"pmid": "31992203", "what": "Jagdhuber 2020 BMC Bioinformatics 21:26",
           "doi": "10.1186/s12859-020-3361-9",
           "blinded_phrases": ["cost-constrained", "greedy forward selection", "genetic algorithms"]},
}
BLINDED = ["picard", "scott-boyer", "bodein", "droit", "mansmann", "hornung",
           "jagdhuber", "stenzl", "neuhaus", "rahnenf"]

def blinding_violations(term):
    low = term.lower(); bad = []
    for c in CONTROLS.values():
        bad += [p for p in c["blinded_phrases"] if p in low]
        if c["pmid"] in low or c["doi"].lower() in low:
            bad.append(c["pmid"])
    bad += [s for s in BLINDED if s in low]
    bad += [j for j in ["bmc bioinformatics", "structural biotechnology"] if j in low]
    return sorted(set(bad))

LOG = []
def _get(url, timeout=50):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA),
                                  timeout=timeout).read().decode("utf-8", "replace")

def pubmed(term, retmax=25):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmode": "json",
                                "retmax": retmax})
    d = json.loads(_get(f"{EUTILS}/esearch.fcgi?{q}"))["esearchresult"]
    time.sleep(0.4)
    ids = d.get("idlist", []); titles = {}
    if ids:
        q2 = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids), "retmode": "json"})
        res = json.loads(_get(f"{EUTILS}/esummary.fcgi?{q2}")).get("result", {})
        time.sleep(0.4)
        for p in ids:
            r = res.get(p, {})
            titles[p] = {"title": r.get("title", ""), "journal": r.get("fulljournalname", ""),
                         "year": (r.get("pubdate", "") or "")[:4]}
    return int(d.get("count", 0)), ids, titles, d.get("querytranslation", "")

def arxiv(term, retmax=25):
    q = urllib.parse.urlencode({"search_query": term, "start": 0, "max_results": retmax})
    x = _get(f"{ARXIV}?{q}"); time.sleep(3.1)
    n = re.search(r"totalResults[^>]*>(\d+)<", x)
    ids = re.findall(r"<id>http://arxiv\.org/abs/([^<]+)</id>", x)
    tits = [re.sub(r"\s+", " ", t).strip() for t in re.findall(r"<title>(.*?)</title>", x, re.S)[1:]]
    return (int(n.group(1)) if n else -1), ids, \
           {i: {"title": t, "journal": "arXiv", "year": ""} for i, t in zip(ids, tits)}, term

def epmc(term, retmax=25):
    q = urllib.parse.urlencode({"query": term, "format": "json", "pageSize": retmax,
                                "resultType": "lite"})
    d = json.loads(_get(f"{EPMC}?{q}")); time.sleep(0.4)
    res = d.get("resultList", {}).get("result", [])
    ids = [r.get("id", "") for r in res]
    return int(d.get("hitCount", 0)), ids, \
           {r.get("id", ""): {"title": r.get("title", ""),
                              "journal": r.get("journalTitle", "") or r.get("source", ""),
                              "year": str(r.get("pubYear", ""))} for r in res}, term

ROUTES = {"pubmed": pubmed, "arxiv": arxiv, "epmc": epmc}

def run(qid, family, route, term, note=""):
    bad = blinding_violations(term)
    if bad:
        rec = {"query_id": qid, "family": family, "source": route, "query_verbatim": term,
               "date": RUN, "answered": False, "refused_blinding_violation": bad,
               "records_returned": None, "ids": [], "titles": {}, "note": note}
        LOG.append(rec); print(f"[{qid:9s}] REFUSED blinding {bad}"); return rec
    try:
        n, ids, titles, trans = ROUTES[route](term)
        rec = {"query_id": qid, "family": family, "source": route, "query_verbatim": term,
               "query_translation": trans, "date": RUN, "answered": True,
               "records_returned": n, "ids": ids, "titles": titles, "note": note}
    except Exception as e:
        rec = {"query_id": qid, "family": family, "source": route, "query_verbatim": term,
               "date": RUN, "answered": False, "error": repr(e), "records_returned": None,
               "ids": [], "titles": {}, "note": note}
    LOG.append(rec)
    flag = "" if rec["answered"] else "  *** GAP: SOURCE DID NOT ANSWER ***"
    print(f"[{qid:9s}] {route:6s} n={str(rec['records_returned']):>6s}  {term[:84]}{flag}")
    return rec

print(f"=== stage 62b  G6 amended census, run 2   {RUN} ===\n")

# ================================================ G6b-0 re-run, amended ladders
print("--- G6b-0  power, amended: claim vocabulary PLUS the field's taxonomy ---")
LADDERS = {
 "Q1": [("claim vocabulary only", "multi-omics integration machine learning concatenation number of features"),
        ("plus fusion-stage taxonomy", "multi-omics integration machine learning early intermediate late"),
        ("plus article form", "multi-omics integration mini-review machine learning")],
 "Q2": [("claim vocabulary only", "multi-omics feature selection per data type versus all data types"),
        ("plus selection-method taxonomy", "multi-omics feature selection filter embedded wrapper comparison"),
        ("plus named estimators", "feature selection multi-omics mRMR permutation importance lasso")],
 "Q3": [("claim vocabulary only", "feature selection total budget constraint classification biomarker"),
        ("plus cost vocabulary", "biomarker feature selection cost limit budget binary classification simulation"),
        ("plus feature-cost phrase", "feature costs budget constraint feature selection biomarker")],
}
power = {}
for cid, rungs in LADDERS.items():
    hits = []
    for i, (label, term) in enumerate(rungs, 1):
        r = run(f"{cid}-r{i}", "G6b-0_power_run2", "pubmed", term, label)
        if r["answered"] and CONTROLS[cid]["pmid"] in r["ids"]:
            hits.append({"rung": i, "rung_label": label, "term": term,
                         "rank": r["ids"].index(CONTROLS[cid]["pmid"]) + 1,
                         "records": r["records_returned"]})
    power[cid] = {"target": CONTROLS[cid]["what"], "pmid": CONTROLS[cid]["pmid"],
                  "retrieved": bool(hits), "hits": hits, "rungs_run": len(rungs)}
    print(f"    -> {cid}: {'RETRIEVED' if hits else 'NOT RETRIEVED'}"
          f"  rungs hit: {[h['rung_label'] for h in hits]}\n")

# =============================================== G6b-N decoy, all three routes
print("--- G6b-N  decoy N2, yield-matched, on all three routes ---")
DEC = [("N2-p1", "pubmed", "feature budget multi-omics"),
       ("N2-p2", "pubmed", "feature selection processed pseudogenes multi-omics"),
       ("N2-p3", "pubmed", "number of pseudogenes selected features omics classifier"),
       ("N2-x1", "arxiv", 'all:"feature budget" AND all:"pseudogene"'),
       ("N2-x2", "arxiv", 'all:"multi-omics" AND all:"pseudogene"'),
       ("N2-e1", "epmc", '"feature budget" AND "pseudogene" AND SRC:PPR'),
       ("N2-e2", "epmc", '"multi-omics" AND "processed pseudogenes" AND SRC:PPR')]
for qid, route, t in DEC:
    run(qid, "G6b-N_decoy_run2", route, t, "decoy: FALSE claim, must not collide")

# ======================================================= G6b-1 the claim census
print("\n--- G6b-1  claims A1-A7, three routes, quoted AND syntax ---")
CLAIMS = {
 "A1": {"pubmed": ["multi-omics integration gene expression alone outperforms subtype",
                   "single omics layer outperforms multi-omics concatenation cancer"],
        "arxiv": ['all:"multi-omics" AND all:"single modality" AND all:"outperform"',
                  'all:"multi-omics" AND all:"concatenation" AND all:"baseline"'],
        "epmc": ['"multi-omics" AND "single omics" AND "outperform" AND SRC:PPR']},
 "A2": {"pubmed": ["multi-omics integration matched feature budget single layer",
                   "same total number of features comparison omics integration"],
        "arxiv": ['all:"feature budget" AND all:"omics"',
                  'all:"matched budget" AND all:"multimodal"'],
        "epmc": ['"feature budget" AND "omics" AND SRC:PPR']},
 "A3": {"pubmed": ["feature allocation across omics layers accuracy budget",
                   "per-layer feature quota omics selection equal share"],
        "arxiv": ['abs:"budget allocation" AND abs:"modality"',
                  'all:"feature allocation" AND all:"modalities" AND all:"equal"'],
        "epmc": ['"feature allocation" AND SRC:PPR']},
 "A4": {"pubmed": ["permutation control preserving dimensionality omics integration",
                   "permuted features same dimension control multi-omics classification"],
        "arxiv": ['all:"permuted features" AND all:"multimodal" AND all:"control"',
                  'all:"dimensionality-matched" AND all:"permutation"'],
        "epmc": ['"permuted" AND "dimensionality" AND "multi-omics" AND SRC:PPR']},
 "A5": {"pubmed": ["equivalence pooled ranking per block quota feature filter",
                   "global filter ranking identical block-wise top k selection"],
        "arxiv": ['all:"per-block" AND all:"top-k" AND all:"equivalent"',
                  'all:"global ranking" AND all:"per-modality" AND all:"selection"'],
        "epmc": ['"pooled ranking" AND "feature selection" AND SRC:PPR']},
 "A6": {"pubmed": ["oracle upper bound improvement benchmark noise floor",
                   "oracle allocation upper bound achievable improvement"],
        "arxiv": ['all:"oracle" AND all:"upper bound" AND all:"modality selection"',
                  'all:"oracle allocation" AND all:"upper bound"'],
        "epmc": ['"oracle" AND "upper bound" AND "multi-omics" AND SRC:PPR']},
 "A7": {"pubmed": ["composition of selected features by omics layer copy number",
                   "selected features per omics type expression methylation copy number counts"],
        "arxiv": ['all:"selected features" AND all:"per modality" AND all:"composition"',
                  'all:"modality" AND all:"feature counts" AND all:"selection bias"'],
        "epmc": ['"selected features" AND "copy number" AND "methylation" AND SRC:PPR']},
}
for cid, routes in CLAIMS.items():
    for route, terms in routes.items():
        for j, t in enumerate(terms, 1):
            run(f"{cid}-{route[0]}{j}", f"G6b-1_{cid}", route, t)

answered = sum(1 for r in LOG if r["answered"])
payload = {
 "stage": "62b", "gate": "G6_amended", "run": 2, "run_utc": RUN,
 "supersedes": "results/62_g6_census_amended/G6_AMENDED_CENSUS.json (run 1, FAILED G6b-0 at 1 of 3)",
 "prereg": "docs/G6_AMENDED_PREREG_2026-11-30.md",
 "amendment_recorded": {
   "part_1_taxonomy": ("ladders built only from the programme's claim vocabulary retrieved "
                       "0 of 2 omics controls; adding the field's own standard taxonomy "
                       "terms (early/intermediate/late fusion; filter/embedded/wrapper) "
                       "retrieves both, and neither phrase breaks the blinding rule"),
   "part_2_arxiv_syntax": ("arXiv all:<multi-word> is OR-combined, so run 1's arXiv counts "
                           "of 0.7-1.6 million are the size of the OR and not of a "
                           "literature; every arXiv count in run 1 is void"),
   "part_3_epmc_syntax": ("3 of 7 Europe PMC queries in run 1 returned an error, recorded "
                          "as gaps; run 2 quotes each phrase and ANDs SRC:PPR"),
   "consequence": ("no negative finding from run 1 may be cited, per the pre-registration "
                   "section 1 and pre-registration record 21 ruling 2"),
 },
 "controls": CONTROLS, "power_G6b_0": power,
 "decoy_claim_N2": ("the per-layer feature budget of an early-fusion multi-omics classifier "
                    "determines the number of processed pseudogenes among the genes it selects"),
 "sources_answered": {r: any(x["source"] == r and x["answered"] for x in LOG)
                      for r in ("pubmed", "arxiv", "epmc")},
 "sources_NOT_REACHED": ["Scopus", "Web of Science", "IEEE Xplore", "ACM Digital Library", "DBLP"],
 "queries_total": len(LOG), "queries_answered": answered, "queries_gap": len(LOG) - answered,
 "query_log": LOG,
 "what_this_does_not_do": [
   "It does not adjudicate. Adjudication is by READING the retrieved records.",
   "It cannot establish novelty. A null is the null of a stated instrument.",
   "Scopus, Web of Science, IEEE Xplore, ACM DL and DBLP were NOT REACHED.",
 ],
}
p = os.path.join(OUT, "G6_AMENDED_CENSUS_RUN2.json")
json.dump(payload, open(p, "w"), indent=2)
print(f"\nwrote {p}")
print(f"power: {sum(1 for v in power.values() if v['retrieved'])} of 3 controls retrieved")
print(f"queries: {len(LOG)} executed, {answered} answered, {len(LOG)-answered} gap")
