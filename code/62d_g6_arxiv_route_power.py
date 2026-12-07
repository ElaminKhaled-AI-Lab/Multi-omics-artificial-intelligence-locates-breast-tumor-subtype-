#!/usr/bin/env python3
"""
Stage 62d - G6 amended: the power of the NEW routes, measured separately.

WHY THIS EXISTS. Stage 62b passed G6b-0 with three controls that are all PubMed
indexed. That measures the PubMed route and nothing else. Pre-registration record 32 route M3
asked for at least one planted control retrievable ONLY outside PubMed, "because
the occupant that fired this question was a software man page", and stage 62b did
not supply one. Until it does, every arXiv and Europe PMC null in the amended
census is the null of an UNCALIBRATED route.

The three controls below are arXiv-only records. Each was read at abstract level
(X1, X2) or in full text by pre-registration record 33's census seat (X3), so relevance is
external to the instrument. Two of them are the occupants the adjudication rests
on, which makes this the sharpest possible test: the census must be able to find
them from the claim's vocabulary, not only from an identifier handed over by an
earlier session.

The blinding rule, as before: no title phrase peculiar to the target, no author,
no identifier.
"""
import json, os, re, time, urllib.parse, urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "62_g6_census_amended")
ARXIV = "http://export.arxiv.org/api/query"
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
UA = {"User-Agent": "prior-art-census/1.0"}

CONTROLS = {
 "X1": {"id": "2608.01665", "what": "Macer, allocation before ranking for OmniLLM token compression",
        "relevance": "assigns explicit per-modality budgets and then ranks within each modality - arm P's two-step structure",
        "blinded": ["allocation before ranking", "decoupled token compression", "macer", "omnillm"]},
 "X2": {"id": "2609.01406", "what": "ModalShare, contribution-aware bandwidth allocation for multimodal split learning",
        "relevance": "sets each modality's keep-ratio from a contribution score and benchmarks against equal keep-ratios - arm E by another name",
        "blinded": ["contribution-aware", "bandwidth allocation", "split learning", "modalshare"]},
 "X3": {"id": "2103.03098", "what": "Accounting for Variance in Machine Learning Benchmarks",
        "relevance": "per-source benchmark variance as a fraction of data-sampling variance - the design-variance quantity pre-registration record 33 ruled a reparametrisation",
        "blinded": ["accounting for variance", "machine learning benchmarks", "bouthillier"]},
}
def violations(term):
    low = term.lower()
    bad = [p for c in CONTROLS.values() for p in c["blinded"] if p in low]
    bad += [c["id"] for c in CONTROLS.values() if c["id"] in low]
    return sorted(set(bad))

LOG = []
def ax(term, retmax=25):
    q = urllib.parse.urlencode({"search_query": term, "start": 0, "max_results": retmax})
    x = urllib.request.urlopen(urllib.request.Request(f"{ARXIV}?{q}", headers=UA),
                               timeout=60).read().decode("utf-8", "replace")
    time.sleep(3.1)
    n = re.search(r"totalResults[^>]*>(\d+)<", x)
    ids = [i.split("v")[0] for i in re.findall(r"<id>http://arxiv\.org/abs/([^<]+)</id>", x)]
    tits = [re.sub(r"\s+", " ", t).strip() for t in re.findall(r"<title>(.*?)</title>", x, re.S)[1:]]
    return (int(n.group(1)) if n else -1), ids, tits

def run(qid, term, note=""):
    bad = violations(term)
    if bad:
        rec = {"query_id": qid, "query_verbatim": term, "answered": False,
               "refused_blinding_violation": bad, "records_returned": None, "ids": []}
        LOG.append(rec); print(f"[{qid}] REFUSED blinding {bad}"); return rec
    try:
        n, ids, tits = ax(term)
        rec = {"query_id": qid, "query_verbatim": term, "date": RUN, "answered": True,
               "records_returned": n, "ids": ids,
               "titles": {i: t for i, t in zip(ids, tits)}, "note": note}
    except Exception as e:
        rec = {"query_id": qid, "query_verbatim": term, "date": RUN, "answered": False,
               "error": repr(e), "records_returned": None, "ids": [], "note": note}
    LOG.append(rec)
    print(f"[{qid}] n={str(rec['records_returned']):>6s}  {term}"
          + ("" if rec["answered"] else "  *** GAP ***"))
    return rec

print(f"=== stage 62d  arXiv-route power   {RUN} ===\n")
# Ladders in the CLAIM's vocabulary. The claim is: a fixed total budget is split
# across layers or modalities, one split is compared against an equal split, and
# the quantity of interest is the accuracy difference and its spread.
LADDERS = {
 "X1": ['abs:"budget" AND abs:"modality" AND abs:"ranking"',
        'abs:"per-modality budget"',
        'abs:"budget" AND abs:"modality" AND abs:"compression"'],
 "X2": ['abs:"budget" AND abs:"modality" AND abs:"equal"',
        'abs:"keep-ratio" AND abs:"modality"',
        'abs:"allocation" AND abs:"modality" AND abs:"fixed budget"'],
 "X3": ['abs:"variance" AND abs:"benchmark" AND abs:"sources of variation"',
        'abs:"benchmark" AND abs:"seed" AND abs:"data sampling" AND abs:"variance"',
        'abs:"performance differences" AND abs:"variance" AND abs:"benchmarking"'],
}
power = {}
for cid, rungs in LADDERS.items():
    hits = []
    for i, t in enumerate(rungs, 1):
        r = run(f"{cid}-{i}", t, f"must retrieve arXiv:{CONTROLS[cid]['id']}")
        if r["answered"] and CONTROLS[cid]["id"] in r["ids"]:
            hits.append({"rung": i, "term": t, "rank": r["ids"].index(CONTROLS[cid]["id"]) + 1,
                         "records": r["records_returned"]})
    power[cid] = {"target": CONTROLS[cid]["what"], "arxiv": CONTROLS[cid]["id"],
                  "relevance": CONTROLS[cid]["relevance"], "retrieved": bool(hits),
                  "hits": hits, "rungs_run": len(rungs)}
    print(f"    -> {cid}: {'RETRIEVED' if hits else 'NOT RETRIEVED'}\n")

n = sum(1 for v in power.values() if v["retrieved"])
verdict = ("PASS - the arXiv route has measured power" if n == 3 else
           f"FAIL - {n} of 3; every arXiv null in this census is the null of an "
           "uncalibrated route and may not be cited as an absence")
payload = {"stage": "62d", "gate": "G6_amended", "route": "arXiv", "run_utc": RUN,
 "why": ("stage 62b's three controls are all PubMed indexed, so G6b-0 measured the PubMed "
         "route only; pre-registration record 32 route M3 required a control retrievable only outside PubMed"),
 "controls": CONTROLS, "power": power, "retrieved": n, "verdict": verdict,
 "query_log": LOG,
 "what_this_does_not_do": [
   "It does not measure the Europe PMC preprint route, which remains uncalibrated.",
   "A retrieval here is retrieval of a record already known to this programme; it tests the "
   "route, not the completeness of the literature.",
 ]}
json.dump(payload, open(os.path.join(OUT, "ARXIV_ROUTE_POWER.json"), "w"), indent=2)
print(verdict)
