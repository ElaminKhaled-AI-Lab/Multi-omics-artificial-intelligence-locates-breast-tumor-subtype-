#!/usr/bin/env python3
"""
Stage 29c - G6, the neighbourhood census. ADDITIVE to 29 and 29b.

WHY. Stage 29b established that the keyword protocol returns NOISE at the claim
level: the adjudication rungs for C1-C5 retrieved idiopathic short stature,
leptospirosis and a SARS-CoV-2 LAMP assay. A "no prior art found" resting on
those queries would be an absence of evidence dressed as a finding - refusal 28
again, one layer down.

The protocol DOES have demonstrated precision when the target exists and is
phrased mechanistically: 3 of 3 positive controls retrieved, 1 record each, the
target first. So the census moves to where a collision would actually live - the
citation NEIGHBOURHOOD of the paper that already collided with this programme,
plus mechanism-phrased queries in the vocabulary of the literature that owns each
claim rather than ours.

Two routes, both logged:
  R1  PubMed pubmed_pubmed neighbourhood of Krill-Burger 2023 and McFarland 2018,
      every title retrieved and screened against C1-C5 by keyword, then read.
  R2  mechanism-phrased claim queries, 4-7 terms, in the owning literature's words.
"""
import json, os, re, time, urllib.parse, urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "29_g6_census")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

def post(url, data):
    req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode())
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())

def elink(pmid):
    d = post(f"{EUTILS}/elink.fcgi",
             {"dbfrom": "pubmed", "db": "pubmed", "id": pmid, "retmode": "json"})
    time.sleep(0.4)
    ids = []
    for ls in d.get("linksets", []):
        for sdb in ls.get("linksetdbs", []):
            if sdb.get("linkname") == "pubmed_pubmed":
                ids = sdb.get("links", [])
    return [i for i in ids if i != str(pmid)]

def esummary(pmids):
    out = {}
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        d = post(f"{EUTILS}/esummary.fcgi",
                 {"db": "pubmed", "id": ",".join(chunk), "retmode": "json"}).get("result", {})
        for p in chunk:
            rec = d.get(p, {})
            out[p] = {"title": rec.get("title", ""),
                      "journal": rec.get("fulljournalname", ""),
                      "year": (rec.get("pubdate", "") or "")[:4]}
        time.sleep(0.4)
    return out

def esearch(term, retmax=25):
    d = post(f"{EUTILS}/esearch.fcgi",
             {"db": "pubmed", "term": term, "retmode": "json", "retmax": retmax})
    time.sleep(0.4)
    r = d["esearchresult"]
    return int(r.get("count", 0)), r.get("idlist", [])

# ------------------------------------------------------------------ R1
ANCHORS = {"37612728": "Krill-Burger 2023", "30389920": "McFarland 2018 DEMETER2"}
neigh = {}
for pmid, what in ANCHORS.items():
    ids = elink(pmid)
    neigh[pmid] = {"anchor": what, "n_related": len(ids), "pmids": ids}
    print(f"R1  {what}: {len(ids)} related records")

allids = sorted({p for v in neigh.values() for p in v["pmids"]})
print(f"R1  union of neighbourhoods: {len(allids)} unique records; fetching titles")
titles = esummary(allids)

# keyword screen - a sieve to decide WHAT TO READ, never a verdict
SIEVE = {
 "C1": r"selection|selected|bias|confound|circular|collider|winner|restrict|subset|enrich",
 "C2": r"normali[sz]|scal|calibrat|center|centre|batch|standardi|transform|magnitud|rang",
 "C3": r"titrat|graded|partial|dose|dosage|gradient|hypomorph|degrad|attenuat|mismatch|CRISPRi|interference",
 "C4": r"benchmark|evaluat|valid|metric|criteri|power|control|reproduc|robust|sensitivit",
 "C5": r"concordan|agreement|equivalen|discordan|compar|consisten|correlat|reproducib",
}
screen = {c: [] for c in SIEVE}
for p, t in titles.items():
    low = (t["title"] or "").lower()
    for c, pat in SIEVE.items():
        if re.search(pat, low):
            screen[c].append((p, t["year"], t["journal"], t["title"]))
for c in SIEVE:
    screen[c].sort(key=lambda x: -int(x[1] or 0))
    print(f"R1  sieve {c}: {len(screen[c])} titles to read")

# ------------------------------------------------------------------ R2
R2 = {
 "C1": ["winner curse effect size inflation selected variants",
        "conditioning on the outcome biases comparison of two measurements",
        "selecting hits from either assay biases concordance estimate",
        "gene set restricted to dependencies comparison CRISPR RNAi bias"],
 "C2": ["rescaling required before comparing CRISPR and RNAi gene effect",
        "cross platform screen comparison requires common scale",
        "sign reversal gene effect normalization choice screens"],
 "C3": ["graded sgRNA activity series gene essentiality dose response",
        "CRISPR interference mismatched guides partial knockdown essential",
        "intermediate expression threshold gene fitness titration"],
 "C4": ["criterion without power negative control methods evaluation",
        "benchmark can not fail circularity method evaluation genomics",
        "preregistered failure criterion computational biology benchmark"],
 "C5": ["equivalence test rather than significance screen platform comparison",
        "statistically equivalent gene effects two screening platforms",
        "indeterminate class insufficient precision gene comparison"],
}
r2log = []
for c, terms in R2.items():
    for i, t in enumerate(terms, 1):
        n, ids = esearch(t)
        tt = esummary(ids[:12]) if ids else {}
        r2log.append({"claim": c, "query_id": f"{c}-R2-{i}", "query_verbatim": t,
                      "records_returned": n, "pmids": ids, "titles": tt})
        print(f"R2  [{c}-{i}] n={n:>5d}  {t}")
        for p, d in list(tt.items())[:4]:
            print(f"        {p}  {d['year']}  {d['title'][:90]}")

out = {"stage": "29c", "gate": "G6", "run_utc": RUN,
       "route_R1_neighbourhood": {"anchors": neigh, "n_unique": len(allids),
          "titles": titles, "keyword_sieve": {c: screen[c] for c in SIEVE},
          "sieve_caveat": "The sieve decides what to READ. Keyword presence is not a "
                          "collision and keyword absence is not clearance - pre-registration record 20 "
                          "ruling 1, applied to this census."},
       "route_R2_mechanism_queries": r2log}
with open(os.path.join(OUT, "G6_NEIGHBOURHOOD.json"), "w") as f:
    json.dump(out, f, indent=2)
print(f"\nwritten: {OUT}/G6_NEIGHBOURHOOD.json")
