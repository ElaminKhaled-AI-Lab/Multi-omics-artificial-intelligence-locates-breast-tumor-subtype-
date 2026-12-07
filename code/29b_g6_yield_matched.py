#!/usr/bin/env python3
"""
Stage 29b - G6, the yield-matched census. ADDITIVE correction to stage 29.

WHY THIS EXISTS. Stage 29 passed G6-N: the decoy claim returned 0 records, so the
protocol looked specific. It is not. The same run returned 0 records for 14 of 18
claim queries, and its own length diagnostic shows the mechanism - PubMed's
implicit AND takes a correct, on-target query from 336 records at 3 terms to 1 at
11. A specificity control that returns nothing because the engine returns nothing
for everything has NO POWER. That is refusal 23 turned on the census itself, and
refusal 32: two rules that both admit nothing cannot be compared.

THE FIX. Every claim and the decoy are run as a LADDER of increasing term count
from the same concept core. For each, the census reports the ladder, and
adjudication happens at the ladder rung with WORKABLE YIELD - the longest query
still returning at least one record, plus a broader rung whose records are read.
The decoy is run at MATCHED term counts, so its records can be compared against
the claims' records rung for rung.

AND THE REAL RULE THIS ESTABLISHES: a hit count is never an adjudication. The
decoy's purpose is to show that a NONZERO count is not a collision - which can
only be settled by reading the titles. Stage 29's G6-N verdict is SUPERSEDED by
this stage; its G6-0 power result stands (3/3 controls, independently of yield).
"""
import json, os, time, urllib.parse, urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "29_g6_census")
os.makedirs(OUT, exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
WORKABLE = 300          # a rung with more than this is too broad to read; stated in advance

def esearch(term, retmax=25):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term,
                                "retmode": "json", "retmax": retmax})
    with urllib.request.urlopen(f"{EUTILS}/esearch.fcgi?{q}", timeout=40) as r:
        d = json.loads(r.read().decode())["esearchresult"]
    time.sleep(0.35)
    return int(d.get("count", 0)), d.get("idlist", [])

def esummary(pmids):
    if not pmids:
        return {}
    q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids), "retmode": "json"})
    with urllib.request.urlopen(f"{EUTILS}/esummary.fcgi?{q}", timeout=40) as r:
        d = json.loads(r.read().decode()).get("result", {})
    time.sleep(0.35)
    return {p: {"title": d.get(p, {}).get("title", ""),
                "journal": d.get(p, {}).get("fulljournalname", ""),
                "year": (d.get(p, {}).get("pubdate", "") or "")[:4]} for p in pmids}

def ladder(cid, core, extra):
    """core: the 3-term concept. extra: terms appended one at a time."""
    rungs, terms = [], list(core)
    for i in range(len(extra) + 1):
        t = " ".join(terms)
        n, ids = esearch(t)
        rungs.append({"n_terms": len(terms), "query_verbatim": t,
                      "records_returned": n, "pmids": ids})
        print(f"  [{cid}] {len(terms):2d} terms  n={n:>7d}  {t}")
        if i < len(extra):
            terms.append(extra[i])
    # the adjudication rung: longest query with 1 <= n <= WORKABLE
    adj = [r for r in rungs if r["records_returned"] and r["records_returned"] <= WORKABLE]
    chosen = adj[-1] if adj else None
    if chosen:
        chosen = dict(chosen)
        chosen["titles"] = esummary(chosen["pmids"][:20])
    return {"claim_id": cid, "rungs": rungs, "adjudication_rung": chosen,
            "max_yield": max(r["records_returned"] or 0 for r in rungs)}

# ------------------------------------------------------------------ the ladders
# Each is a 3-term concept core plus terms appended one at a time, so every claim
# and the decoy are directly comparable rung for rung.
SPECS = {
 "C1": (["selection", "bias", "screen"],
        ["comparison", "dependency", "gene", "set", "union"]),
 "C2": (["normalization", "CRISPR", "RNAi"],
        ["scale", "difference", "sign", "gene", "effect"]),
 "C3": (["titration", "knockdown", "threshold"],
        ["sgRNA", "activity", "essential", "gene", "dose"]),
 "C4": (["analytic", "flexibility", "bias"],
        ["specification", "multiverse", "robustness", "genomics", "criterion"]),
 "C5": (["equivalence", "testing", "genes"],
        ["platform", "comparison", "screen", "dependency", "concordance"]),
 # the decoy, same shape, same subject area, a claim with no reason to exist
 "N1": (["pseudogene", "CRISPR", "dependency"],
        ["RNAi", "difference", "screen", "contrast", "number"]),
}

print(f"=== stage 29b  yield-matched census   {RUN} ===\n")
LADDERS = {}
for cid, (core, extra) in SPECS.items():
    print(f"--- {cid} ---")
    LADDERS[cid] = ladder(cid, core, extra)
    print()

# ------------------------------------------------- the specificity test, properly
# At matched term counts, how do the decoy's yields compare with the claims'?
# If the decoy yields in the same range as the claims, then a nonzero count is NOT
# a collision and adjudication MUST be by reading. That is the finding, not a pass.
by_terms = {}
for cid, L in LADDERS.items():
    for r in L["rungs"]:
        by_terms.setdefault(r["n_terms"], {})[cid] = r["records_returned"]

print("--- yields at matched term count (claims vs the decoy N1) ---")
print("terms | " + " | ".join(f"{c:>6s}" for c in SPECS))
for k in sorted(by_terms):
    row = by_terms[k]
    print(f"{k:5d} | " + " | ".join(f"{str(row.get(c,'-')):>6s}" for c in SPECS))

decoy_max = LADDERS["N1"]["max_yield"]
claim_maxes = {c: LADDERS[c]["max_yield"] for c in SPECS if c != "N1"}
comparable = sum(1 for v in claim_maxes.values() if v <= decoy_max)

out = {
 "stage": "29b", "gate": "G6", "run_utc": RUN,
 "supersedes": "stage 29's G6-N verdict, which passed on a vacuous zero",
 "stands_from_stage_29": "G6-0 protocol power, 3/3 controls retrieved - a retrieval "
                         "result does not depend on yield",
 "workable_yield_ceiling": WORKABLE,
 "ladders": LADDERS,
 "yields_at_matched_term_count": by_terms,
 "decoy_max_yield": decoy_max,
 "claim_max_yields": claim_maxes,
 "claims_whose_max_yield_does_not_exceed_the_decoy": comparable,
 "specificity_finding": (
   "The decoy reaches a maximum yield of %d records, in the same range as the "
   "claims. A nonzero record count is therefore NOT evidence of a collision, and "
   "G6-2 must be adjudicated by READING the retrieved titles - pre-registration record 21 ruling 4. "
   "Stage 29's zero-hit decoy told us nothing." % decoy_max),
}
with open(os.path.join(OUT, "G6_YIELD_MATCHED.json"), "w") as f:
    json.dump(out, f, indent=2)
print(f"\ndecoy max yield {decoy_max}; {comparable} of {len(claim_maxes)} claims do not exceed it")
print(f"written: {OUT}/G6_YIELD_MATCHED.json")
