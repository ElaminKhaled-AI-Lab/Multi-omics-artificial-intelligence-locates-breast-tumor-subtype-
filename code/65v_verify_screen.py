#!/usr/bin/env python3
"""
STAGE 65v - INDEPENDENT RE-DERIVATION OF THE STAGE 65 SCREEN

Pre-registration record 32 route D1 requires "an independent re-derivation by a script that does not
import the screen". This script imports nothing from stage 65. It uses no numpy, no
index, no sliding-window view and no pigeonhole: it parses the FASTA with its own
parser, enumerates the query and all 57 single-substitution variants of it, and finds
every occurrence with plain str.find. It then asserts agreement with the stage 65
artifact's own hit list at Hamming distance 0 and 1.

A disagreement is a FAIL of stage 65 and is written as one.
"""
import bisect, gzip, hashlib, json, os, sys, time
from datetime import datetime, timezone

T0 = time.time()
ROOT = "/path/to/project2"
RELIC = "/path/to/project1"
OUT_DIR = os.path.join(ROOT, "results", "65v_verify_screen")
OUT_JSON = os.path.join(OUT_DIR, "VERIFY_SCREEN.json")

if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    sys.stderr.write("REFUSE: PROJECT2_ROOT sentinel absent\n"); sys.exit(2)
if os.path.exists(OUT_JSON):
    sys.stderr.write("REFUSE: artifact already exists; outputs are immutable\n"); sys.exit(3)

P_FASTA = os.path.join(RELIC, "reference", "transcriptome.fa.gz")
P_ART = os.path.join(ROOT, "results", "65_mismatch_specificity", "MISMATCH_SCREEN.json")
for p in (P_FASTA, P_ART):
    if not os.path.exists(p):
        sys.stderr.write("REFUSE: required input absent: %s\n" % p); sys.exit(4)

def sha16(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()[:16]

def log(m):
    sys.stderr.write("[%6.1fs] %s\n" % (time.time() - T0, m)); sys.stderr.flush()

art = json.load(open(P_ART))

# ---- own FASTA parser, own concatenation, own boundary bookkeeping
log("parsing FASTA independently ...")
hdrs, seqs, starts = [], [], []
cur_h, cur = None, []
pos = 0
with gzip.open(P_FASTA, "rt") as fh:
    for line in fh:
        if line[0] == ">":
            if cur_h is not None:
                s = "".join(cur)
                hdrs.append(cur_h); seqs.append(s); starts.append(pos); pos += len(s) + 1
            cur_h = line[1:].rstrip("\n"); cur = []
        else:
            cur.append(line.rstrip("\n"))
if cur_h is not None:
    s = "".join(cur)
    hdrs.append(cur_h); seqs.append(s); starts.append(pos); pos += len(s) + 1
BIG = "|".join(seqs)
ends = [st + len(s) for st, s in zip(starts, seqs)]
meta = []
for h in hdrs:
    f = h.split("|")
    meta.append((f[0], f[1], f[5], f[7]))
log("n_tx=%d concat_len=%d" % (len(hdrs), len(BIG)))
del seqs, hdrs

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
def rc(s): return "".join(COMP[c] for c in reversed(s))

def all_occurrences(pat):
    out, i = [], BIG.find(pat)
    while i != -1:
        out.append(i)
        i = BIG.find(pat, i + 1)
    return out

def attribute(p):
    k = bisect.bisect_right(starts, p) - 1
    if p + 19 > ends[k]:
        return None
    return meta[k]

CHECK = ["ARM0-RPS14-01", "ARM0-ALDOA-03", "ARM0-ALDOA-04", "ARM0-RPL9-01", "ARM0-NTC-01"]
report, n_bad = {}, 0
for did in CHECK:
    qinfo = art["queries"][did]
    orients = {}
    for oname, qstr in (("guide_complement_site", qinfo["guide_complement_site_dna_19"]),
                        ("guide_identical_site", qinfo["guide_dna_19"])):
        found = {}
        for p in all_occurrences(qstr):
            m = attribute(p)
            if m:
                found[p] = (0, m)
        for i in range(19):
            for b in "ACGT":
                if b == qstr[i]:
                    continue
                mut = qstr[:i] + b + qstr[i + 1:]
                for p in all_occurrences(mut):
                    if p in found:
                        continue
                    m = attribute(p)
                    if m:
                        found[p] = (1, m)
        mine = sorted((p, v[0], v[1][0], v[1][2]) for p, v in found.items())
        theirs = sorted((h["pos"], h["distance"], h["transcript"], h["gene_symbol"])
                        for h in art["per_duplex_hits"][did][oname] if h["distance"] <= 1)
        ok = (mine == theirs)
        if not ok:
            n_bad += 1
        orients[oname] = {"query": qstr, "n_sites_d_le_1_this_script": len(mine),
                          "n_sites_d_le_1_stage65": len(theirs), "agree": ok,
                          "only_in_this_script": [list(x) for x in mine if x not in theirs][:20],
                          "only_in_stage65": [list(x) for x in theirs if x not in mine][:20]}
        log("  %s / %-22s d<=1 sites: here %d, stage65 %d, agree=%s"
            % (did, oname, len(mine), len(theirs), ok))
    report[did] = orients

out = {
    "stage": "65v_verify_screen",
    "stage_number": "65v",
    "title": "independent re-derivation of the stage 65 mismatch screen at Hamming distance 0 and 1",
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "code_file": os.path.abspath(__file__),
    "code_sha256_16": hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16],
    "licence": {"authority": "pre-registration record 32, section 3.3, route D1: 'an independent re-derivation "
                             "by a script that does not import the screen is required'",
                "authority_file": "preregistration/record-32.md"},
    "method": "own gzip/FASTA parser; own concatenation; plain str.find over the concatenated string for "
              "the exact query and all 57 single-substitution variants; bisect for transcript "
              "attribution. No numpy, no index, no stride tricks, no import from stage 65.",
    "inputs": {"transcriptome_fa_gz": {"path": P_FASTA, "sha256_16": sha16(P_FASTA)},
               "stage_65_artifact": {"path": P_ART, "sha256_16": sha16(P_ART)}},
    "prereg_constants": {"duplex_bp": 19, "hamming_max_verified": 1,
                         "duplexes_verified": CHECK,
                         "why_only_d_le_1": "a brute-force string scan at distance 2 would need "
                                            "1 + 57 + 1,539 = 1,597 full passes per query, which is "
                                            "beyond this check's budget. The distance-2 and distance-3 "
                                            "layers of stage 65 are NOT re-derived here and that is a "
                                            "declared coverage bound of this verification."},
    "n_transcripts_parsed_here": len(meta),
    "concatenated_length_here": len(BIG),
    "verdict": "AGREE" if n_bad == 0 else "DISAGREE",
    "n_orientation_checks": len(CHECK) * 2,
    "n_disagreements": n_bad,
    "per_duplex": report,
    "what_this_stage_does_NOT_establish": [
        "that stage 65 is correct at Hamming distance 2 or 3. Only distances 0 and 1 are re-derived.",
        "that any counted site is a measured off-target. Nothing was assayed.",
        "that G16 is discharged. G16 stays OPEN until an aligner has run.",
    ],
}
os.makedirs(OUT_DIR, exist_ok=False)
json.dump(out, open(OUT_JSON, "w"), indent=1)
log("verdict=%s disagreements=%d -> %s" % (out["verdict"], n_bad, OUT_JSON))
