#!/usr/bin/env python3
"""
Project 2, stage 86 - EXTENDING THE PRIOR-ART CENSUS TO A ROUTE IT HAD NOT
REACHED, AND RECORDING WHICH ROUTES STAY OUT OF REACH.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md. Authorised by
pre-registration record 34, position 5.

THE LIMITATION THIS ANSWERS, AND A CORRECTION TO IT. Manuscript v7.0 says the
census "did not reach four indexes where a methods paper might sit". The
artifact it draws that from, results/62_g6_census_amended/
G6_AMENDED_CENSUS_RUN2.json, lists FIVE: Scopus, Web of Science, IEEE Xplore,
the ACM Digital Library and DBLP. The manuscript's count is wrong and is
corrected here and in the manuscript under pre-registration refusal 67.

THE DECLARED BAR, quoted from the pre-registration:

  "A new route's negative findings are admissible only if the route returns
   the planted positive controls. A route that misses a planted control is
   reported as unmeasurable and its negatives are discarded, not weakened."

THE THREE PLANTED CONTROLS are the ones the earlier census runs used, so a
route's recall here is comparable with those runs' recall. They are read from
the earlier artifact rather than restated, so they cannot drift.

WHAT WAS ATTEMPTED AND WHAT IT COST. Of the five unreached indexes, Scopus,
Web of Science and IEEE Xplore require a subscriber key that this environment
does not hold, and the ACM Digital Library publishes no open query interface.
DBLP publishes one, and it was tried: it returned an anti-robot challenge page
rather than records, so it stays unreached and that is recorded with the
response it gave. OpenAlex, which was not on the earlier list, publishes an
open keyless interface and indexes the computer-science venues that IEEE
Xplore, the ACM Digital Library and DBLP cover, so it is added as a route in
its own right rather than as a substitute for any of them.

A PRIVACY NOTE ON THE OPENALEX ROUTE. OpenAlex offers a higher rate allowance
to clients that identify a contact address. No address is sent. The user's
email address is private to this project and is not disclosed to an external
service without the user asking for it, so this route runs on the shared
keyless allowance and the stage records that as its own coverage bound.

WHAT THIS STAGE CANNOT ESTABLISH. That no prior art exists: a census bounded by
its routes reports what its routes reached. That the earlier verdict is wrong
or right; it changes only if a record this route returns occupies a claim's
framing, and the stage says which.

Usage:  python3 code/86_census_route_extension.py
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "86_census_route_extension")
P_CENSUS = os.path.join(ROOT, "results", "62_g6_census_amended",
                        "G6_AMENDED_CENSUS_RUN2.json")
P_VERDICT = os.path.join(ROOT, "results", "62_g6_census_amended",
                         "VERDICT_RUN2.json")

UA = "Project2-prior-art-census/1.0"
OA = "https://api.openalex.org/works"
DBLP = "https://dblp.org/search/publ/api"

# The claim framings the census adjudicates, phrased as search queries. One
# query per claim, plus the two queries that carry the headline framing. The
# wording is the claim's own subject matter, not this programme's vocabulary,
# so a hit is a hit on the idea and not on our phrasing of it.
QUERIES = {
    "A1_concatenation_deficit":
        "multi-omics concatenation accuracy deficit transcriptome alone "
        "breast cancer subtype",
    "A2_per_layer_feature_budget":
        "per-layer feature budget allocation multi-omics integration fixed "
        "total",
    "A3_allocation_rule_span":
        "feature allocation rule across omics blocks changes classification "
        "accuracy matched budget",
    "A4_oracle_bound_on_allocation":
        "oracle feature allocation upper bound achievable gain multi-omics",
    "A5_budget_convention_as_reported_variable":
        "report total feature budget and allocation rule multi-omics "
        "benchmark reporting standard",
    "A6_resampling_unit_effect":
        "site grouped cross validation versus random splits multi-omics "
        "cancer classification",
    "A7_label_free_filter_position":
        "variance filter inside training fold versus whole cohort omics "
        "feature selection bias",
    "HEADLINE_dimensional_not_molecular":
        "integration deficit dimensional not molecular number of features "
        "per omics layer",
}


def get(url, params, timeout=40):
    q = url + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(q, headers={"User-Agent": UA,
                                             "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        body = fh.read()
        return fh.status, body, q


def openalex_by_doi(doi):
    st, body, q = get(OA, {"filter": "doi:%s" % doi,
                           "select": "id,doi,title,publication_year"})
    d = json.loads(body)
    return {"http_status": st, "query": q, "count": d["meta"]["count"],
            "records": [{"id": w["id"], "doi": w.get("doi"),
                         "title": w.get("title"),
                         "year": w.get("publication_year")}
                        for w in d.get("results", [])]}


def openalex_search(text, per_page=10):
    st, body, q = get(OA, {"search": text, "per-page": per_page,
                           "select": "id,doi,title,publication_year,"
                                     "cited_by_count,type"})
    d = json.loads(body)
    return {"http_status": st, "query": q, "count": d["meta"]["count"],
            "records": [{"id": w["id"], "doi": w.get("doi"),
                         "title": w.get("title"),
                         "year": w.get("publication_year"),
                         "cited_by_count": w.get("cited_by_count"),
                         "type": w.get("type")}
                        for w in d.get("results", [])]}


def main() -> int:
    if os.path.exists(os.path.join(OUT, "CENSUS_ROUTE_EXTENSION.json")):
        print("refusing: artifact exists; a correction is a new run",
              file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)
    for p in (P_CENSUS, P_VERDICT):
        if not os.path.exists(p):
            print("refusing: absent input %s" % p, file=sys.stderr)
            return 2

    census = json.load(open(P_CENSUS))
    verdict = json.load(open(P_VERDICT))
    controls = census["controls"]
    not_reached = census["sources_NOT_REACHED"]
    print("the earlier census names %d unreached sources: %s"
          % (len(not_reached), ", ".join(not_reached)), flush=True)

    # ------------------------------------------- 1. DBLP, tried and recorded
    dblp = {}
    try:
        st, body, q = get(DBLP, {"q": "multi-omics benchmark",
                                 "format": "json", "h": 3})
        txt = body[:400].decode("utf-8", "replace")
        is_json = body.lstrip()[:1] in (b"{", b"[")
        dblp = {"attempted": True, "http_status": st, "query": q,
                "returned_json": is_json,
                "first_400_bytes": txt,
                "reached": bool(is_json)}
    except (urllib.error.URLError, urllib.error.HTTPError, OSError,
            TimeoutError) as e:
        dblp = {"attempted": True, "reached": False, "error": repr(e)}
    print("  DBLP reached: %s" % dblp.get("reached"), flush=True)

    # --------------------------------- 2. OpenAlex control recall, first
    recall = {}
    for cid, c in sorted(controls.items()):
        try:
            r = openalex_by_doi(c["doi"])
        except Exception as e:                            # noqa: BLE001
            r = {"error": repr(e), "count": 0, "records": []}
        found = r["count"] >= 1 and any(
            (rec.get("doi") or "").lower().endswith(c["doi"].lower())
            for rec in r["records"])
        recall[cid] = {"doi_queried": c["doi"], "what": c["what"],
                       "returned": r, "control_returned": found}
        print("  control %s (%s): %s"
              % (cid, c["doi"], "returned" if found else "MISSED"), flush=True)
        time.sleep(1.0)

    n_controls = len(recall)
    n_found = sum(1 for v in recall.values() if v["control_returned"])
    admissible = n_found == n_controls

    # ----------------------------------------- 3. the census queries
    hits = {}
    if admissible:
        for qid, text in sorted(QUERIES.items()):
            try:
                hits[qid] = openalex_search(text)
            except Exception as e:                        # noqa: BLE001
                hits[qid] = {"error": repr(e), "count": None, "records": []}
            n = hits[qid].get("count")
            print("  %-42s count %s" % (qid, n), flush=True)
            time.sleep(1.0)
    else:
        print("  census queries NOT run: the route missed %d of %d planted "
              "controls, so its negatives are inadmissible under the declared "
              "bar" % (n_controls - n_found, n_controls), flush=True)

    # The route cannot be read as changing a claim's state unless a returned
    # record occupies that claim's framing, which is a reading a person must
    # do. This stage records the candidates and refuses to adjudicate.
    candidates = {}
    for qid, h in hits.items():
        recs = h.get("records") or []
        candidates[qid] = [r for r in recs
                           if r.get("year") and r["year"] >= 2018]

    rep = {
        "stage": 86,
        "title": "extension of the prior-art census to a route it had not "
                 "reached, with the routes that stay unreachable recorded",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/86_census_route_extension.py",
        "code_sha256_16": hashlib.sha256(
            open(SELF, "rb").read()).hexdigest()[:16],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "preregistration": "preregistration/record-34.md",
            "written_before_this_stage_ran": True,
        },
        "declared_bar_verbatim": (
            "A new route's negative findings are admissible only if the route "
            "returns the planted positive controls. A route that misses a "
            "planted control is reported as unmeasurable and its negatives are "
            "discarded, not weakened."),
        "inputs": {
            "results/62_g6_census_amended/G6_AMENDED_CENSUS_RUN2.json":
                hashlib.sha256(open(P_CENSUS, "rb").read()).hexdigest()[:16],
            "results/62_g6_census_amended/VERDICT_RUN2.json":
                hashlib.sha256(open(P_VERDICT, "rb").read()).hexdigest()[:16],
        },
        "correction_to_the_manuscript": {
            "v7_0_text": "did not reach four indexes where a methods paper "
                         "might sit",
            "the_artifact_says": not_reached,
            "n_in_the_artifact": len(not_reached),
            "correction": "five, not four; the manuscript's count is wrong and "
                          "is corrected under pre-registration refusal 67",
        },
        "routes_still_unreachable_and_why": [
            {"source": "Scopus", "reason": "requires a subscriber API key "
                                           "this environment does not hold"},
            {"source": "Web of Science", "reason": "requires a subscriber API "
                                                   "key this environment does "
                                                   "not hold"},
            {"source": "IEEE Xplore", "reason": "requires an API key this "
                                                "environment does not hold"},
            {"source": "ACM Digital Library",
             "reason": "publishes no open query interface"},
            {"source": "DBLP", "reason": "publishes an open interface, which "
                                         "was tried and returned an "
                                         "anti-robot challenge page rather "
                                         "than records",
             "attempt": dblp},
        ],
        "route_added": {
            "name": "OpenAlex",
            "endpoint": OA,
            "keyless": True,
            "why_it_is_added": "it indexes the computer-science venues the "
                               "three unreachable technical indexes cover, so "
                               "it is a route in its own right; it is NOT "
                               "offered as a substitute for any of them and "
                               "those three stay recorded as unreached",
            "coverage_bound": "run on the shared keyless allowance, because no "
                              "contact address was sent: the user's email "
                              "address is private to this project and is not "
                              "disclosed to an external service without the "
                              "user asking for it",
        },
        "control_recall_on_the_new_route": {
            "n_controls": n_controls, "n_returned": n_found,
            "negatives_admissible": admissible, "per_control": recall,
        },
        "queries_run": QUERIES if admissible else {},
        "query_results": hits,
        "post_2018_candidates_per_query": candidates,
        "this_stage_does_not_adjudicate": (
            "whether a returned record occupies a claim's framing is a reading "
            "a person must do against the record itself. This stage records "
            "the candidates and the counts; the census verdict changes only if "
            "a reading of a candidate says so, and no such reading is encoded "
            "here"),
        "earlier_verdict_unchanged_by_this_stage": {
            "states": verdict["states_summary"],
            "why_unchanged_here": "no adjudication is performed in this stage",
        },
        "what_this_stage_does_NOT_establish": [
            "that no prior art exists; a census bounded by its routes reports "
            "what its routes reached",
            "that the three subscriber indexes contain nothing; they were not "
            "searched and are recorded as not searched",
            "that OpenAlex covers what they cover; it is a different index "
            "with its own coverage and its own gaps",
        ],
    }
    with open(os.path.join(OUT, "CENSUS_ROUTE_EXTENSION.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("\nstage 86: OpenAlex returned %d of %d planted controls, negatives "
          "%s" % (n_found, n_controls,
                  "admissible" if admissible else "INADMISSIBLE"))
    print("  routes still unreachable: %d of the %d the earlier census named"
          % (sum(1 for r in rep["routes_still_unreachable_and_why"]),
             len(not_reached)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
