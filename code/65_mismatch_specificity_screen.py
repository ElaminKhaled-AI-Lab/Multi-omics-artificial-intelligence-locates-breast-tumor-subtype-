#!/usr/bin/env python3
"""
STAGE 65 - THE MISMATCH-TOLERANT SPECIFICITY SCREEN

Objective 3. Pre-registration record 32, section 3.3, route D1, and ruling 8 item (2).
A PARTIAL discharge of gap G16. G16 STAYS OPEN: no duplex may be described as
specificity-screened until module M10 has run with a proper aligner.

What this stage measures, per designated duplex and per control duplex:
  the number of 19-nt sites in the GENCODE transcriptome FASTA at Hamming
  distance 0, 1, 2 and 3 from the intended site, in BOTH orientations (the
  guide's complement and the guide's own sequence), attributed to gene symbol,
  transcript id and transcript biotype, with mismatch POSITION folded in so
  that a seed-intact count (no mismatch in guide positions 2-8) is primary.

The falsifier is the WITHIN-GENE MATCHED BACKGROUND: each duplex's rank among
ALL 19-mers examined in the same scaffold transcript under the same space tier.

Writes to results/65_mismatch_specificity/ only. Nothing is written into
results/43_duplex_arm0_a5/ and nothing under Project 1 is written.
"""
import gzip, hashlib, json, os, sys, time
from datetime import datetime, timezone
import numpy as np

T0 = time.time()
ROOT = "/path/to/project2"
RELIC = "/path/to/project1"
OUT_DIR = os.path.join(ROOT, "results", "65_mismatch_specificity")
OUT_JSON = os.path.join(OUT_DIR, "MISMATCH_SCREEN.json")
OUT_MD = os.path.join(OUT_DIR, "MISMATCH_SCREEN.md")

# ---------------------------------------------------------------- refusals
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    sys.stderr.write("REFUSE: PROJECT2_ROOT sentinel absent at %s\n" % ROOT)
    sys.exit(2)
if os.path.exists(OUT_JSON) or os.path.exists(OUT_MD):
    sys.stderr.write("REFUSE: artifact already exists; outputs are immutable. "
                     "A correction is a new stage letter, never an edit.\n")
    sys.exit(3)

# ------------------------------------------------- pre-registered constants
PREREG = {
    "duplex_bp": 19,
    "hamming_max_primary_screen": 3,
    "hamming_max_within_gene_background": 2,
    "hamming_max_background_is_a_declared_coverage_bound": True,
    "seed_guide_positions_primary_1based": [2, 8],
    "seed_guide_positions_secondary_stage43_constant_1based": [2, 7],
    "near_match_len_stage43_rule": 16,
    "cds_offset_nt": 75,
    "expression_floor_log2_tpm1": 1.0,
    "expression_floor_provenance": "the Gate E floor of 1.0 already in force in this programme "
        "(results/48_absent_target_control/ABSENT_TARGET_CONTROL.json selection rule R2, and "
        "pre-registration record 32 section 3.5 route B2). Not chosen here.",
    "hcc1937_model_id": "ACH-000223",
    "pigeonhole_block_offsets_len_for_d_le_2": [[0, 7], [7, 6], [13, 6]],
    "index_k": 6,
    "transcriptome_expected_bytes": 74589847,
}

LICENCE = {
    "authority": "pre-registration record 32, section 3.3, route D1 (amended), and ruling 8 item (2)",
    "authority_file": "preregistration/record-32.md",
    "gap_status": "PARTIAL discharge of G16. G16 STAYS OPEN. docs/DATA_GAPS.md G16 reads, verbatim: "
                  "'no duplex may be described as specificity-screened until M10 has run with a proper aligner.' "
                  "This stage is an exhaustive Hamming screen, not an aligner: it admits substitutions only, "
                  "never insertions, deletions or gapped alignments, and it carries no accessibility or "
                  "thermodynamic term.",
    "method_novelty": "the method is standard and is NOT claimed as new. A mismatch-tolerant transcriptome "
                      "screen over both strands with a seed-position rule is decades-old practice.",
}

def sha16(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()[:16]

def log(msg):
    sys.stderr.write("[%7.1fs] %s\n" % (time.time() - T0, msg))
    sys.stderr.flush()

# ------------------------------------------------------------------ inputs
P_FASTA = os.path.join(RELIC, "reference", "transcriptome.fa.gz")
P_DUPLEX = os.path.join(ROOT, "results", "43_duplex_arm0_a5", "DUPLEX_ARM0.json")
P_SPLIT = os.path.join(ROOT, "results", "43_duplex_arm0_a5", "MATCH_SPLIT.json")
P_ABSENT = os.path.join(ROOT, "results", "48_absent_target_control", "ABSENT_TARGET_CONTROL.json")
P_EXPR = os.path.join(ROOT, "results", "02_acquire", "depmap_24Q4",
                      "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
P_MODEL = os.path.join(ROOT, "results", "02_acquire", "depmap_24Q4", "Model.csv")

for p in (P_FASTA, P_DUPLEX, P_SPLIT, P_ABSENT, P_EXPR, P_MODEL):
    if not os.path.exists(p):
        sys.stderr.write("REFUSE: required input absent: %s\n" % p)
        sys.exit(4)

FIX = []   # fixtures that can fail
def fixture(name, got, want, source, note=""):
    ok = (got == want)
    FIX.append({"fixture": name, "expected": want, "observed": got, "held": bool(ok),
                "expected_source": source, "note": note})
    if not ok:
        log("FIXTURE FAILED: %s expected %r got %r" % (name, want, got))
    return ok

n_fasta_bytes = os.path.getsize(P_FASTA)
fixture("transcriptome_fa_gz_bytes", n_fasta_bytes, PREREG["transcriptome_expected_bytes"],
        "preregistration/record-32... section 3.3 route D1 ('verified present, 74,589,847 bytes')")
fasta_sha = sha16(P_FASTA)
fixture("transcriptome_fa_gz_sha256_16", fasta_sha, "d466d80c567789d4",
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json inputs.transcriptome_fa_gz.sha256_16")
log("fasta sha ok=%s" % (fasta_sha == "d466d80c567789d4"))

duplex_doc = json.load(open(P_DUPLEX))
split_doc = json.load(open(P_SPLIT))
absent_doc = json.load(open(P_ABSENT))

INPUTS = {
    "transcriptome_fa_gz": {"path": P_FASTA, "sha256_16": fasta_sha, "bytes": n_fasta_bytes},
    "duplex_arm0_a5_json": {"path": P_DUPLEX, "sha256_16": sha16(P_DUPLEX)},
    "match_split_json": {"path": P_SPLIT, "sha256_16": sha16(P_SPLIT)},
    "absent_target_control_json": {"path": P_ABSENT, "sha256_16": sha16(P_ABSENT)},
    "depmap_model_csv": {"path": P_MODEL, "sha256_16": sha16(P_MODEL)},
    "depmap_expression_csv": {"path": P_EXPR, "sha256_16": sha16(P_EXPR),
                              "bytes": os.path.getsize(P_EXPR)},
    "read_only_note": "the transcriptome FASTA lives in Project 1's reference directory and was read only; "
                      "nothing outside results/65_mismatch_specificity/ was written.",
}
log("input digests done")

# ------------------------------------------------------- load transcriptome
log("reading FASTA ...")
raw = gzip.open(P_FASTA, "rb").read()
recs = raw.split(b"\n>")
assert recs[0][:1] == b">"
recs[0] = recs[0][1:]
SEP = 124  # '|' - never equal to A/C/G/T, and window containment is checked anyway
pieces, tx_id, tx_gene, tx_ensg, tx_biotype, tx_start, tx_len = [], [], [], [], [], [], []
pos = 0
total_bases = 0
for r in recs:
    nl = r.find(b"\n")
    hdr = r[:nl].decode()
    seq = r[nl + 1:].replace(b"\n", b"")
    f = hdr.split("|")
    tx_id.append(f[0]); tx_ensg.append(f[1]); tx_gene.append(f[5]); tx_biotype.append(f[7])
    tx_start.append(pos); tx_len.append(len(seq))
    pieces.append(seq)
    total_bases += len(seq)
    pos += len(seq) + 1
del raw, recs
log("concatenating ...")
buf = bytearray()
for p_ in pieces:
    buf += p_
    buf.append(SEP)
del pieces
seq = np.frombuffer(bytes(buf), dtype=np.uint8)
del buf
N = seq.size
tx_start = np.asarray(tx_start, dtype=np.int64)
tx_len = np.asarray(tx_len, dtype=np.int64)
tx_end = tx_start + tx_len            # exclusive, points at the separator
n_tx = len(tx_id)
log("N=%d n_tx=%d total_bases=%d" % (N, n_tx, total_bases))

fixture("n_transcripts", n_tx, duplex_doc["inputs"]["transcriptome_fa_gz"]["n_transcripts"],
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json inputs.transcriptome_fa_gz.n_transcripts")
fixture("concatenated_bases_sum_of_transcript_lengths", total_bases,
        duplex_doc["background"]["concatenated_bases"],
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json background.concatenated_bases",
        "THIS FIXTURE FAILS BY DESIGN AND THE FAILURE IS THE RESULT. The sum of the transcript "
        "lengths is 232,116 smaller than stage 43's recorded 'concatenated_bases', and 232,116 is "
        "exactly n_transcripts - 1. Stage 43's number is the length of the separator-JOINED string, "
        "not a count of nucleotides, so it overstates the base count by one separator character per "
        "transcript boundary. The next fixture reproduces stage 43's number under that definition. "
        "This is a definition mismatch in a published field, not a loader defect, and it is an "
        "ERRATA candidate for code/28_build_errata.py.")
fixture("concatenated_bases_under_stage43s_joined_string_definition",
        total_bases + n_tx - 1, duplex_doc["background"]["concatenated_bases"],
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json background.concatenated_bases",
        "the same published number, reproduced exactly once the separator characters are counted. "
        "Together the two fixtures locate the discrepancy rather than absorb it, and they confirm "
        "that this stage reads the same bases stage 43 read.")

tx_is_pc = np.array([b == "protein_coding" for b in tx_biotype])
pc_symbols = sorted({g for g, b in zip(tx_gene, tx_biotype) if b == "protein_coding"})
fixture("protein_coding_gene_symbols", len(pc_symbols),
        duplex_doc["background"]["protein_coding_gene_symbols"],
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json background.protein_coding_gene_symbols")
# gene-level: a gene symbol carrying at least one protein_coding transcript
pc_symbol_set = set(pc_symbols)

# ------------------------------------------------------------- encode / index
log("encoding ...")
enc = np.full(256, 255, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    enc[c] = i
E = enc[seq]                                   # 0..3 for ACGT, 255 otherwise
K = PREREG["index_k"]
log("6-mer codes ...")
M6 = N - K + 1
code6 = np.zeros(M6, dtype=np.uint16)
bad6 = np.zeros(M6, dtype=bool)
for i in range(K):
    s = E[i:i + M6]
    bad6 |= (s >= 4)
    code6 = (code6 << np.uint16(2)) | np.where(s < 4, s, 0).astype(np.uint16)
code6[bad6] = 4096
del bad6
hexcounts = np.bincount(code6, minlength=4097)[:4096]
fixture("median_hexamer_count", float(np.median(hexcounts)),
        float(duplex_doc["background"]["median_hexamer_count"]),
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json background.median_hexamer_count",
        "median over all 4096 hexamers of their within-transcript occurrence count")

def hexcode(s):
    v = 0
    for ch in s:
        v = (v << 2) | "ACGT".index(ch)
    return v

d0 = duplex_doc["genes"][0]["duplexes"][0]
fixture("seed_complement_hexamer_count_ARM0_RPL9_01",
        int(hexcounts[hexcode(d0["seed_complement_hexamer_on_target"])]),
        int(d0["seed_complement_count_whole_transcriptome"]),
        "results/43_duplex_arm0_a5/DUPLEX_ARM0.json genes[0].duplexes[0]"
        ".seed_complement_count_whole_transcriptome",
        "hexamer %s" % d0["seed_complement_hexamer_on_target"])

log("counting-sort index ...")
order = np.argsort(code6, kind="stable").astype(np.uint32)
bstart = np.concatenate([[0], np.cumsum(np.bincount(code6, minlength=4097))]).astype(np.int64)
log("index built")

def bucket(c):
    return order[bstart[c]:bstart[c + 1]]

# ------------------------------------------------------------ attribution
def attribute(p):
    """p: int64 array of window start offsets. Returns (tx_index, keep_mask)."""
    ti = np.searchsorted(tx_start, p, side="right") - 1
    keep = (p + 19) <= tx_end[ti]
    return ti, keep

# ------------------------------------------------------------- the queries
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
def rc(s):
    return "".join(COMP[c] for c in reversed(s))
def dna(rna):
    return rna.replace("U", "T")

queries = []     # one record per duplex
def add_duplex(rec, gene_symbol, ensg, scaffold, role_class, dup_anno):
    guide_dna = dna(rec["guide_rna_19_5to3"])
    sense_dna = dna(rec["sense_rna_19_5to3"])
    assert rc(guide_dna) == sense_dna, rec["duplex_id"]
    if "target_site_dna_19" in rec:
        assert rec["target_site_dna_19"] == sense_dna, rec["duplex_id"]
    queries.append({
        "duplex_id": rec["duplex_id"], "role": rec.get("role"), "role_class": role_class,
        "gene_symbol": gene_symbol, "ensembl_gene": ensg,
        "scaffold_transcript": scaffold,
        "target_site_1based_on_scaffold": rec.get("target_site_1based_on_scaffold"),
        "guide_dna_19": guide_dna, "guide_complement_site_dna_19": sense_dna,
        "duplicate_annotations_of_the_target": sorted(dup_anno.keys()),
    })

for g in duplex_doc["genes"]:
    for dx in g["duplexes"]:
        add_duplex(dx, g["gene_symbol"], g["ensembl_gene"], g["scaffold_transcript"],
                   "designated", g.get("duplicate_annotations_of_the_target", {}))
ank = absent_doc["variants"]["hcc1937_only"]["chosen"]
ank2 = absent_doc["variants"]["hcc1937_and_k562"]["chosen"]
assert ank["duplexes"] == ank2["duplexes"], "the two absent-target variants differ"
for dx in ank["duplexes"]:
    add_duplex(dx, ank["gene_symbol"], ank["ensembl_gene"], ank["scaffold_transcript"],
               "absent_target_control", ank.get("duplicate_annotations_of_the_target", {}))
ntc = duplex_doc["non_targeting_control"]
add_duplex(ntc, None, None, None, "non_targeting_control", {})
fixture("n_queries", len(queries), 17,
        "pre-registration record 32 section 3.3 route D1: 11 designated duplexes + 5 absent-target controls "
        "+ 1 designed non-targeting control")
log("queries: %d" % len(queries))

# ------------------------------------------------------- scan: direct, d<=3
PRUNE_AT = 8
def scan_direct(q, dmax, chunk=40_000_000):
    """exhaustive: every window start 0..N-19. Returns sorted positions, mism masks."""
    qa = np.frombuffer(q.encode(), dtype=np.uint8)
    npos = N - 19 + 1
    cands = []
    for s in range(0, npos, chunk):
        e = min(s + chunk, npos)
        m = np.zeros(e - s, dtype=np.uint8)
        for j in range(PRUNE_AT):
            m += (seq[s + j:s + j + (e - s)] != qa[j])
        idx = np.flatnonzero(m <= dmax)
        if idx.size:
            cands.append(idx.astype(np.int64) + s)
    if not cands:
        return np.zeros(0, np.int64), np.zeros((0, 19), bool)
    c = np.concatenate(cands)
    mm = np.zeros((c.size, 19), dtype=bool)
    for j in range(19):
        mm[:, j] = (seq[c + j] != qa[j])
    tot = mm.sum(1)
    k = tot <= dmax
    return c[k], mm[k]

def scan_index(q, dmax=2):
    """pigeonhole on the 6-mer index; only valid for dmax <= 2."""
    assert dmax <= 2
    qa = np.frombuffer(q.encode(), dtype=np.uint8)
    npos = N - 19 + 1
    cl = []
    for off, blen in PREREG["pigeonhole_block_offsets_len_for_d_le_2"]:
        c = hexcode(q[off:off + K])
        b = bucket(c).astype(np.int64) - off
        cl.append(b)
    cand = np.unique(np.concatenate(cl))
    cand = cand[(cand >= 0) & (cand < npos)]
    if cand.size == 0:
        return np.zeros(0, np.int64), np.zeros((0, 19), bool)
    alive = cand
    acc = np.zeros(cand.size, dtype=np.uint8)
    for j in range(19):
        bad = (seq[alive + j] != qa[j])
        acc = acc + bad
        keep = acc <= dmax
        alive = alive[keep]; acc = acc[keep]
        if alive.size == 0:
            break
    if alive.size == 0:
        return np.zeros(0, np.int64), np.zeros((0, 19), bool)
    mm = np.zeros((alive.size, 19), dtype=bool)
    for j in range(19):
        mm[:, j] = (seq[alive + j] != qa[j])
    return alive, mm

# guide-position mapping per orientation
ORIENT = [
    ("guide_complement_site", "guide_complement_site_dna_19",
     lambda off: 19 - off,
     "the transcript segment is the reverse complement of the guide, so the guide can pair with it; "
     "window offset i (0-based) is guide position 19-i"),
    ("guide_identical_site", "guide_dna_19",
     lambda off: off + 1,
     "the transcript segment is identical to the guide, i.e. the match lies on the opposite strand of "
     "that transcript and the duplex's sense (passenger) strand can pair with it; window offset i is "
     "guide position i+1"),
]

def seed_intact(mm_row, mapper, lo, hi):
    offs = np.flatnonzero(mm_row)
    for o in offs:
        gp = mapper(int(o))
        if lo <= gp <= hi:
            return False
    return True

# ------------------------------------------------------------- expression
log("reading HCC1937 expression row ...")
with open(P_EXPR, "r") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    row = None
    for line in fh:
        if line.startswith(PREREG["hcc1937_model_id"] + ","):
            row = line.rstrip("\n").split(",")
            break
assert row is not None, "ACH-000223 row not found"
expr = {}
for name, val in zip(hdr[1:], row[1:]):
    sym = name.split(" (")[0]
    if val != "":
        expr[sym] = float(val)
# verify the model id really is HCC1937
import csv as _csv
mrow = None
for r in _csv.DictReader(open(P_MODEL)):
    if r["ModelID"] == PREREG["hcc1937_model_id"]:
        mrow = r
        break
fixture("ACH-000223_is_HCC1937", mrow["StrippedCellLineName"], "HCC1937",
        "results/02_acquire/depmap_24Q4/Model.csv")
for sym, want in [("RPL9", 9.567157525180694), ("RPS14", 10.286326727090549),
                  ("ALDOA", 10.86611979330307)]:
    fixture("hcc1937_log2tpm1_%s" % sym, expr.get(sym), want,
            "results/48_absent_target_control/ABSENT_TARGET_CONTROL.json controls."
            "C1_rule_rejects_expressed_genes")
fixture("hcc1937_log2tpm1_ANKRD60_is_zero", expr.get("ANKRD60"), 0.0,
        "results/48_absent_target_control/ABSENT_TARGET_CONTROL.json selection_rule R1 "
        "('absent in HCC1937: log2(TPM+1) exactly 0.0')")
EFLOOR = PREREG["expression_floor_log2_tpm1"]

def expr_state(sym):
    if sym not in expr:
        return "NOT_IN_MATRIX"
    return "EXPRESSED" if expr[sym] >= EFLOOR else "BELOW_FLOOR"

# ---------------------------------------------------- the primary screen
log("primary screen, 17 duplexes x 2 orientations, d<=3 exhaustive ...")
results = {}
index_crosscheck = {"n_compared": 0, "n_disagreements": 0, "disagreeing": []}

for qrec in queries:
    did = qrec["duplex_id"]
    self_syms = set()
    if qrec["gene_symbol"]:
        self_syms.add(qrec["gene_symbol"])
    self_syms |= set(qrec["duplicate_annotations_of_the_target"])
    self_ensg = qrec["ensembl_gene"]
    per_or = {}
    for oname, okey, mapper, onote in ORIENT:
        q = qrec[okey]
        p, mm = scan_direct(q, 3)
        ti, keep = attribute(p)
        p, mm, ti = p[keep], mm[keep], ti[keep]
        # index cross-check at d<=2 (two independent algorithms must agree)
        pi, mmi = scan_index(q, 2)
        tii, keepi = attribute(pi)
        pi = pi[keepi]
        dsub = np.sort(p[mm.sum(1) <= 2])
        index_crosscheck["n_compared"] += 1
        if not (dsub.size == pi.size and np.array_equal(dsub, np.sort(pi))):
            index_crosscheck["n_disagreements"] += 1
            index_crosscheck["disagreeing"].append("%s/%s" % (did, oname))
        hits = []
        for k in range(p.size):
            t = int(ti[k])
            sym = tx_gene[t]
            ensg_root = tx_ensg[t].split(".")[0]
            is_self = (sym in self_syms) or (self_ensg is not None and
                                             ensg_root == str(self_ensg).split(".")[0])
            moffs = [int(x) for x in np.flatnonzero(mm[k])]
            hits.append({
                "pos": int(p[k]), "distance": len(moffs),
                "transcript": tx_id[t], "gene_symbol": sym, "ensembl_gene": tx_ensg[t],
                "transcript_biotype": tx_biotype[t],
                "gene_has_protein_coding_transcript": sym in pc_symbol_set,
                "mismatch_window_offsets_0based": moffs,
                "mismatch_guide_positions_1based": sorted(mapper(o) for o in moffs),
                "seed_intact_2_8": seed_intact(mm[k], mapper, 2, 8),
                "seed_intact_2_7": seed_intact(mm[k], mapper, 2, 7),
                "self_or_duplicate_annotation": bool(is_self),
                "expression_state_hcc1937": expr_state(sym),
                "log2_tpm1_hcc1937": expr.get(sym),
            })
        per_or[oname] = {"note": onote, "query_dna_19": q, "hits": hits}
    results[did] = {"query": qrec, "orientations": per_or}
    nself = sum(1 for o in per_or.values() for h in o["hits"] if not h["self_or_duplicate_annotation"])
    log("  %-22s other-locus hits d<=3 (both orientations): %d" % (did, nself))

fixture("index_and_direct_algorithms_agree_at_d_le_2",
        index_crosscheck["n_disagreements"], 0,
        "internal control: the exhaustive direct scan and the pigeonhole 6-mer index are two "
        "independent algorithms over the same data; they must return identical hit sets at d<=2")

# ------------------------------------------- summarise the primary screen
def summarise(did):
    r = results[did]
    out = {"by_orientation": {}, "combined": {}}
    comb = {"self": {}, "other": {}}
    for oname, o in r["orientations"].items():
        s = {"self": {}, "other": {}}
        for cls in ("self", "other"):
            hs = [h for h in o["hits"] if (h["self_or_duplicate_annotation"] == (cls == "self"))]
            for tag, sub in (("raw", hs),
                             ("seed_intact_2_8", [h for h in hs if h["seed_intact_2_8"]]),
                             ("seed_intact_2_7", [h for h in hs if h["seed_intact_2_7"]])):
                d = {str(k): sum(1 for h in sub if h["distance"] == k) for k in range(4)}
                d["d_le_2"] = sum(1 for h in sub if h["distance"] <= 2)
                d["d_le_3"] = len(sub)
                d["distinct_genes_d_le_2"] = len({h["gene_symbol"] for h in sub if h["distance"] <= 2})
                d["distinct_genes_d_le_3"] = len({h["gene_symbol"] for h in sub})
                s[cls][tag] = d
                comb[cls].setdefault(tag, []).extend(sub)
        out["by_orientation"][oname] = s
    for cls in ("self", "other"):
        out["combined"][cls] = {}
        for tag, sub in comb[cls].items():
            d = {str(k): sum(1 for h in sub if h["distance"] == k) for k in range(4)}
            d["d_le_2"] = sum(1 for h in sub if h["distance"] <= 2)
            d["d_le_3"] = len(sub)
            d["distinct_genes_d_le_2"] = sorted({h["gene_symbol"] for h in sub if h["distance"] <= 2})
            d["distinct_genes_d_le_3"] = sorted({h["gene_symbol"] for h in sub})
            d["distinct_protein_coding_transcript_genes_d_le_2"] = sorted(
                {h["gene_symbol"] for h in sub
                 if h["distance"] <= 2 and h["transcript_biotype"] == "protein_coding"})
            d["expression_weighted"] = {
                "EXPRESSED_d_le_2": sum(1 for h in sub if h["distance"] <= 2
                                        and h["expression_state_hcc1937"] == "EXPRESSED"),
                "BELOW_FLOOR_d_le_2": sum(1 for h in sub if h["distance"] <= 2
                                          and h["expression_state_hcc1937"] == "BELOW_FLOOR"),
                "NOT_IN_MATRIX_d_le_2": sum(1 for h in sub if h["distance"] <= 2
                                            and h["expression_state_hcc1937"] == "NOT_IN_MATRIX"),
                "EXPRESSED_d_le_3": sum(1 for h in sub if h["expression_state_hcc1937"] == "EXPRESSED"),
                "BELOW_FLOOR_d_le_3": sum(1 for h in sub if h["expression_state_hcc1937"] == "BELOW_FLOOR"),
                "NOT_IN_MATRIX_d_le_3": sum(1 for h in sub
                                            if h["expression_state_hcc1937"] == "NOT_IN_MATRIX"),
            }
            out["combined"][cls][tag] = d
    return out

summ = {did: summarise(did) for did in results}

# ------------------------------- fixture: reproduce MATCH_SPLIT.json d=0 set
split_check = []
for did, blk in split_doc["per_duplex"].items():
    got = sorted({h["gene_symbol"] for h in results[did]["orientations"]["guide_complement_site"]["hits"]
                  if h["distance"] == 0 and not h["self_or_duplicate_annotation"]})
    want = sorted(blk["perfect_19nt_complement_loci"])
    split_check.append({"duplex_id": did, "expected": want, "observed": got, "held": got == want})
n_split_bad = sum(1 for c in split_check if not c["held"])
fixture("reproduces_MATCH_SPLIT_perfect_19nt_loci_for_all_11_designated_duplexes",
        n_split_bad, 0,
        "results/43_duplex_arm0_a5/MATCH_SPLIT.json per_duplex[*].perfect_19nt_complement_loci",
        "a distance-0 guide-complement hit in a transcript of another gene is exactly stage 43's "
        "'perfect 19-nt complement' locus; this fixture tests the loader, the orientation and the "
        "attribution at once")

# ----------------------------------------- the within-gene matched background
log("building the within-gene matched background ...")
tx_pos = {t: i for i, t in enumerate(tx_id)}
def tx_seq(tid):
    i = tx_pos[tid]
    return seq[tx_start[i]:tx_end[i]].tobytes().decode()

scaffolds = []
for g in duplex_doc["genes"]:
    scaffolds.append({"gene_symbol": g["gene_symbol"], "ensembl_gene": g["ensembl_gene"],
                      "scaffold_transcript": g["scaffold_transcript"], "orf": g["orf_1based"],
                      "examined_recorded": g["candidate_sites_examined"],
                      "tier": g["search_space_tier_applied"],
                      "dup_anno": sorted(g.get("duplicate_annotations_of_the_target", {}).keys())})
scaffolds.append({"gene_symbol": ank["gene_symbol"], "ensembl_gene": ank["ensembl_gene"],
                  "scaffold_transcript": ank["scaffold_transcript"], "orf": ank["orf_1based"],
                  "examined_recorded": ank["candidate_sites_examined"],
                  "tier": ank["search_space_tier_applied"],
                  "dup_anno": sorted(ank.get("duplicate_annotations_of_the_target", {}).keys())})

for sc in scaffolds:
    s = tx_seq(sc["scaffold_transcript"])
    fixture("scaffold_length_%s" % sc["gene_symbol"], len(s),
            [g for g in duplex_doc["genes"] + [ank]
             if g["gene_symbol"] == sc["gene_symbol"]][0]["scaffold_transcript_length"],
            "the stage-43/48 artifact's own scaffold_transcript_length")
    o1, o2 = sc["orf"]
    lo = o1 + PREREG["cds_offset_nt"]                 # 1-based first allowed site start
    hi = o2 - 3 - (PREREG["duplex_bp"] - 1)           # 1-based last allowed site start
    starts = list(range(lo, hi + 1))
    sc["window_starts_1based"] = starts
    sc["seq"] = s
    fixture("reproduces_candidate_sites_examined_%s" % sc["gene_symbol"], len(starts),
            sc["examined_recorded"],
            "the stage-43/48 artifact's own candidate_sites_examined under rule in_space_tier "
            "(tier A: >= %d nt after the start codon, ending before the stop codon)"
            % PREREG["cds_offset_nt"])

# every designated duplex site must be in its gene's examined window set, at its recorded position
site_ok = 0
site_bad = []
by_gene = {}
for qrec in queries:
    if qrec["role_class"] == "non_targeting_control":
        continue
    sc = [x for x in scaffolds if x["gene_symbol"] == qrec["gene_symbol"]][0]
    st = qrec["target_site_1based_on_scaffold"][0]
    sub = sc["seq"][st - 1:st - 1 + 19]
    if st in sc["window_starts_1based"] and sub == qrec["guide_complement_site_dna_19"]:
        site_ok += 1
    else:
        site_bad.append(qrec["duplex_id"])
    by_gene.setdefault(qrec["gene_symbol"], []).append(qrec["duplex_id"])
fixture("every_duplex_site_lies_in_its_genes_examined_window_set", site_bad, [],
        "stage 43/48 target_site_1based_on_scaffold against the space-tier window set rebuilt here")

# ---- the 16-nt near-match rule, recomputed in bulk for every background window
log("16-nt near-match rule over all background windows ...")
NM = PREREG["near_match_len_stage43_rule"]
code16 = np.zeros(N - NM + 1, dtype=np.uint32)
bad16 = np.zeros(N - NM + 1, dtype=bool)
for i in range(NM):
    s_ = E[i:i + (N - NM + 1)]
    bad16 |= (s_ >= 4)
    code16 = (code16 << np.uint32(2)) | np.where(s_ < 4, s_, 0).astype(np.uint32)

want_codes = {}
for sc in scaffolds:
    for st in sc["window_starts_1based"]:
        w = sc["seq"][st - 1:st - 1 + 19]
        if any(c not in "ACGT" for c in w):
            continue
        for sub_off in range(19 - NM + 1):
            sub = w[sub_off:sub_off + NM]
            v = 0
            for ch in sub:
                v = (v << 2) | "ACGT".index(ch)
            want_codes.setdefault(v, []).append((sc["gene_symbol"], st, sub_off))
codes_sorted = np.array(sorted(want_codes.keys()), dtype=np.uint32)
log("  %d distinct 16-mer codes from %d windows" % (codes_sorted.size,
                                                    sum(len(x["window_starts_1based"]) for x in scaffolds)))
ii = np.searchsorted(codes_sorted, code16)
ii_c = np.clip(ii, 0, codes_sorted.size - 1)
hitmask = (codes_sorted[ii_c] == code16) & (~bad16)
hp = np.flatnonzero(hitmask).astype(np.int64)
del code16, bad16, hitmask, ii, ii_c
log("  %d raw 16-mer positions" % hp.size)
ti16 = np.searchsorted(tx_start, hp, side="right") - 1
keep16 = (hp + NM) <= tx_end[ti16]
hp, ti16 = hp[keep16], ti16[keep16]
# recompute codes at the surviving positions to map back to the query set
cv = np.zeros(hp.size, dtype=np.uint32)
for i in range(NM):
    cv = (cv << np.uint32(2)) | enc[seq[hp + i]].astype(np.uint32)
SC_BY_GENE = {x["gene_symbol"]: x for x in scaffolds}
near_fail = {}          # (gene, start) -> set of other protein-coding genes matched over 16 nt
for k in range(hp.size):
    t = int(ti16[k])
    sym = tx_gene[t]
    if tx_biotype[t] != "protein_coding":
        continue
    for (gsym, st, so) in want_codes.get(int(cv[k]), []):
        if sym == gsym or sym in SC_BY_GENE[gsym]["dup_anno"]:
            continue
        near_fail.setdefault((gsym, st), set()).add(sym)
log("  windows failing the 16-nt other-gene rule: %d" % len(near_fail))

# ---- the Hamming <= 2 burden for every background window, both orientations
log("background Hamming screen at d<=2 (declared coverage bound) ...")
BG = {}
t_bg = time.time()
done = 0
for sc in scaffolds:
    gsym = sc["gene_symbol"]
    ensg_root = str(sc["ensembl_gene"]).split(".")[0]
    selfs = {gsym} | set(sc["dup_anno"])
    rows = []
    for st in sc["window_starts_1based"]:
        w = sc["seq"][st - 1:st - 1 + 19]
        if any(c not in "ACGT" for c in w):
            rows.append({"start": st, "ambiguous_base": True})
            continue
        tot_seed, tot_raw, pc_genes, nc_genes, d0_other_pc = 0, 0, set(), set(), 0
        for oname, okey, mapper, _n in ORIENT:
            q = w if okey == "guide_complement_site_dna_19" else rc(w)
            p, mm = scan_index(q, 2)
            ti, keep = attribute(p)
            p, mm, ti = p[keep], mm[keep], ti[keep]
            for k in range(p.size):
                t = int(ti[k])
                sym = tx_gene[t]
                if sym in selfs or tx_ensg[t].split(".")[0] == ensg_root:
                    continue
                tot_raw += 1
                if seed_intact(mm[k], mapper, 2, 8):
                    tot_seed += 1
                if tx_biotype[t] == "protein_coding":
                    pc_genes.add(sym)
                    if mm[k].sum() == 0:
                        d0_other_pc += 1
                else:
                    nc_genes.add(sym)
        rows.append({"start": st, "ambiguous_base": False,
                     "seed_intact_other_locus_d_le_2": tot_seed,
                     "raw_other_locus_d_le_2": tot_raw,
                     "n_other_protein_coding_genes_d_le_2": len(pc_genes),
                     "n_other_noncoding_genes_d_le_2": len(nc_genes),
                     "d0_other_protein_coding_sites": d0_other_pc,
                     "fails_16nt_other_gene_rule": (gsym, st) in near_fail})
        done += 1
        if done % 250 == 0:
            log("  background %d/%d (%.0f s)" % (done, sum(len(x["window_starts_1based"])
                                                           for x in scaffolds), time.time() - t_bg))
    BG[gsym] = rows
log("background done in %.0f s" % (time.time() - t_bg))

# ---- ranks
def rank_of(vals, v):
    vals = np.asarray(vals)
    return {"n": int(vals.size), "rank_ascending_1_is_lowest_burden": int((vals < v).sum() + 1),
            "n_tied": int((vals == v).sum()),
            "n_strictly_below": int((vals < v).sum()), "n_strictly_above": int((vals > v).sum()),
            "min": int(vals.min()) if vals.size else None,
            "median": float(np.median(vals)) if vals.size else None,
            "max": int(vals.max()) if vals.size else None}

RANKS = {}
for qrec in queries:
    if qrec["role_class"] == "non_targeting_control":
        continue
    gsym = qrec["gene_symbol"]
    did = qrec["duplex_id"]
    rows = [r for r in BG[gsym] if not r.get("ambiguous_base")]
    v = summ[did]["combined"]["other"]["seed_intact_2_8"]["d_le_2"]
    me = [r for r in rows if r["start"] == qrec["target_site_1based_on_scaffold"][0]]
    assert len(me) == 1
    assert me[0]["seed_intact_other_locus_d_le_2"] == v, (did, me[0], v)
    allv = [r["seed_intact_other_locus_d_le_2"] for r in rows]
    passv = [r["seed_intact_other_locus_d_le_2"] for r in rows
             if r["d0_other_protein_coding_sites"] == 0 and not r["fails_16nt_other_gene_rule"]]
    RANKS[did] = {
        "gene_symbol": gsym,
        "burden_seed_intact_other_locus_d_le_2": int(v),
        "rank_among_all_examined_windows": rank_of(allv, v),
        "rank_among_windows_that_also_pass_stage43_exact_match_rules": rank_of(passv, v)
        if passv else None,
        "n_windows_passing_stage43_exact_match_rules": len(passv),
    }

# criterion power: were both answers reachable?
power = {
    "question": "could the within-gene matched background have returned either answer?",
    "finding": None,
    "detail": {},
}
for gsym, rows in BG.items():
    rows = [r for r in rows if not r.get("ambiguous_base")]
    allv = [r["seed_intact_other_locus_d_le_2"] for r in rows]
    passv = [r["seed_intact_other_locus_d_le_2"] for r in rows
             if r["d0_other_protein_coding_sites"] == 0 and not r["fails_16nt_other_gene_rule"]]
    power["detail"][gsym] = {
        "n_windows": len(rows),
        "burden_distinct_values_all": sorted(set(allv)),
        "n_windows_with_zero_burden": int(sum(1 for x in allv if x == 0)),
        "n_windows_with_nonzero_burden": int(sum(1 for x in allv if x > 0)),
        "n_windows_passing_exact_rules": len(passv),
        "n_passing_with_nonzero_burden": int(sum(1 for x in passv if x > 0)),
    }
power["finding"] = (
    "the rank is not decidable before the screen: within every scaffold the background spans both "
    "zero-burden and non-zero-burden windows (counts above), so a designated duplex could have landed "
    "at either end. The rank among ALL examined windows is however PARTLY determined by construction, "
    "because the designated duplexes were already filtered on exact-match specificity and most "
    "background windows were not - which is why the rank among windows that ALSO pass stage 43's "
    "exact-match rules is reported beside it, and that is the comparison that holds the selection fixed.")

# ---------------------------------- verify the sentence this stage licenses
zero_any = sorted([d for d, b in split_doc["per_duplex"].items()
                   if b["n_perfect_19nt"] == 0 and b["n_partial_16nt_only"] == 0])
sentence_check = {"duplexes_recorded_with_no_other_locus_match_of_any_kind": zero_any,
                  "per_duplex": {}}
for did in zero_any:
    c = summ[did]["combined"]["other"]
    hits1 = [h for o in results[did]["orientations"].values() for h in o["hits"]
             if h["distance"] == 1 and not h["self_or_duplicate_annotation"]]
    sentence_check["per_duplex"][did] = {
        "d1_hits": [{"gene_symbol": h["gene_symbol"], "transcript": h["transcript"],
                     "transcript_biotype": h["transcript_biotype"],
                     "mismatch_guide_positions_1based": h["mismatch_guide_positions_1based"],
                     "seed_intact_2_8": h["seed_intact_2_8"]} for h in hits1],
        "n_d1_hits": len(hits1),
        "distinct_other_genes_d_le_2": c["raw"]["distinct_genes_d_le_2"],
        "distinct_protein_coding_transcript_genes_d_le_2":
            c["raw"]["distinct_protein_coding_transcript_genes_d_le_2"],
        "raw_other_locus_d_le_3": c["raw"]["d_le_3"],
        "seed_intact_2_8_other_locus_d_le_3": c["seed_intact_2_8"]["d_le_3"],
    }

# the blindness arithmetic of the 16-contiguous-nt rule, stated as arithmetic
blind = {
    "rule": "stage 43's near-match rule asks whether any %d contiguous nucleotides of the 19-mer occur "
            "in a transcript of another gene" % NM,
    "windows_of_16_in_19": 19 - NM + 1,
}
_invis = [o for o in range(19) if not any((o < w) or (o >= w + NM) for w in range(19 - NM + 1))]
blind["single_mismatch_window_offsets_the_rule_can_still_see"] = \
    [o for o in range(19) if o not in _invis]
blind["single_mismatch_window_offsets_the_rule_cannot_see"] = _invis
blind["n_central_positions_blind_to_a_single_mismatch"] = len(_invis)
blind["reading"] = ("a single mismatch at window offset %s (that is, %d central positions of the 19-mer) "
                    "still leaves at least one intact %d-nt window, so the rule cannot see it; only a "
                    "mismatch in the outermost %d positions at either end breaks every window."
                    % (_invis, len(_invis), NM, 19 - NM))

# -------------------------------------------------------------- the artifact
code_path = os.path.abspath(__file__)
art = {
    "stage": "65_mismatch_specificity",
    "stage_number": 65,
    "title": "the mismatch-tolerant specificity screen",
    "objective": "Objective 3 - a precision siRNA design framework validated against established tools "
                 "(this stage supplies the measurement half only; the named-comparator arm is NOT run here)",
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "code_file": code_path,
    "code_sha256_16": hashlib.sha256(open(code_path, "rb").read()).hexdigest()[:16],
    "licence": LICENCE,
    "inputs": INPUTS,
    "prereg_constants": PREREG,
    "guide_position_convention": {
        "guide_complement_site": "window offset i (0-based) maps to guide position 19-i (1-based)",
        "guide_identical_site": "window offset i (0-based) maps to guide position i+1 (1-based)",
        "seed_rule_primary": "SEED-INTACT iff no mismatch falls in guide positions 2-8 inclusive",
        "seed_rule_secondary": "guide positions 2-7, which is stage 43's own design constant "
                               "seed_positions_guide; both are reported because they differ and the "
                               "difference is not hidden",
    },
    "coverage_bounds_declared": {
        "primary_per_duplex_screen": "exhaustive, every window start in the concatenated transcriptome, "
                                     "Hamming distance <= 3, both orientations",
        "within_gene_matched_background": "Hamming distance <= 2, by pigeonhole over a 6-mer index. "
                                          "A DECLARED COVERAGE BOUND: a ceiling of 3 over 2,784 "
                                          "background windows x 2 orientations cannot be done by "
                                          "pigeonhole with 6-nt keys (four blocks in 19 nt force a "
                                          "4-nt key) and the exhaustive scan at that volume would run "
                                          "far beyond the stage's time budget. The duplexes' own "
                                          "d<=2 numbers are used for the rank, so the comparison is "
                                          "like with like.",
        "not_covered": "insertions, deletions, gapped alignments, bulges, G:U wobble pairing, "
                       "target-site accessibility, duplex thermodynamics and 3' UTR restriction are "
                       "all outside this screen",
    },
    "queries": {q["duplex_id"]: q for q in queries},
    "transcriptome_as_read": {
        "n_transcripts": n_tx,
        "sum_of_transcript_lengths": total_bases,
        "separator_joined_length": total_bases + n_tx - 1,
        "note": "stage 43's background.concatenated_bases (374,895,279) is the separator-joined "
                "length; the nucleotide count is 374,663,163. The difference is one separator per "
                "transcript boundary.",
    },
    "fixtures": FIX,
    "n_fixtures": len(FIX),
    "n_fixtures_failed": sum(1 for f in FIX if not f["held"]),
    "match_split_reproduction": split_check,
    "independent_algorithm_crosscheck": index_crosscheck,
    "the_16nt_rule_blindness_arithmetic": blind,
    "per_duplex_summary": summ,
    "per_duplex_hits": {did: {o: v["hits"] for o, v in r["orientations"].items()}
                        for did, r in results.items()},
    "within_gene_matched_background": {
        "definition": "every 19-mer examined in the same scaffold transcript under the same space tier "
                      "(tier A), rebuilt here from the ORF coordinates and the 75-nt offset and checked "
                      "against each artifact's own candidate_sites_examined",
        "primary_quantity": "seed-intact (guide positions 2-8) other-locus sites at Hamming distance <= 2, "
                            "both orientations, self and duplicate-annotation hits excluded",
        "ranks": RANKS,
        "distributions": {g: {"n_windows": len([r for r in rows if not r.get("ambiguous_base")]),
                              "burden_histogram": {str(k): int(v) for k, v in
                                                   zip(*np.unique([r["seed_intact_other_locus_d_le_2"]
                                                                   for r in rows
                                                                   if not r.get("ambiguous_base")],
                                                                  return_counts=True))},
                              "n_failing_16nt_other_gene_rule":
                                  int(sum(1 for r in rows if r.get("fails_16nt_other_gene_rule"))),
                              }
                          for g, rows in BG.items()},
        "per_window": BG,
    },
    "criterion_power": power,
    "reported_background_that_may_not_discriminate": {
        "absent_target_control": "ANKRD60. Pre-registration record 32 route D1 demotes this to a REPORTED BACKGROUND: "
                                 "ANKRD60 was selected for having the fewest protein-coding paralogues "
                                 "and the fewest isoforms in a 901-gene queue, so a small off-target "
                                 "inventory is guaranteed before the screen runs and a clean result "
                                 "there is not evidence.",
        "non_targeting_control": "ARM0-NTC-01, a pseudo-random 19-mer. Reported, and it cannot "
                                 "discriminate either: it was generated and kept because it had zero "
                                 "exact matches.",
    },
    "expression_weighting": {
        "source": P_EXPR,
        "line": "HCC1937 = %s, verified in Model.csv" % PREREG["hcc1937_model_id"],
        "floor": EFLOOR,
        "three_states": "EXPRESSED (>= floor), BELOW_FLOOR (< floor), NOT_IN_MATRIX. The third state is "
                        "never counted as unexpressed: that matrix is protein-coding only (19,193 "
                        "columns) and every non-coding locus in this screen is absent from it by "
                        "construction, which is gap G17 and is why G17 stays open.",
        "n_symbols_with_a_value": len(expr),
    },
    "the_sentence_this_stage_licenses": None,          # filled below
    "sentence_verification": sentence_check,
    "what_this_stage_does_NOT_establish": [
        "that any duplex is specificity-screened. G16 STAYS OPEN: no aligner has been run, and a "
        "substitution-only Hamming screen is not an alignment.",
        "that any counted site is an off-target in fact. A sequence match is not a measured "
        "interaction: no transfection, no sequencing, no reporter and no assay of any kind was "
        "performed in this programme.",
        "that any duplex silences anything, enters any cell, or affects viability. Nothing was assayed.",
        "that the design framework is validated against an established siRNA tool. The named-comparator "
        "arm that Objective 3 asks for is NOT run in this stage; this stage supplies only the "
        "measurement the comparator would be compared on.",
        "that a lower burden means higher specificity in the cell. Burden here counts sequence sites "
        "only, with no accessibility, thermodynamic, abundance-kinetic or Argonaute-loading term.",
        "that the expression weighting discharges G17. Every non-coding locus is absent from the "
        "protein-coding-only DepMap matrix and is returned in the NOT_IN_MATRIX state.",
        "that the within-gene rank licenses a choice between duplexes. The rank is reported with its "
        "ties and with the selected-subset comparison beside it; it is a background, not a decision rule.",
        "any statement about this cohort being TNBC. The label in this programme is PAM50 basal-like.",
        "anything about the seed-complement frequency statistic of the published literature, which "
        "needs 3' UTR coordinates this tree does not hold (gap G15).",
    ],
}

# the sentence, verified clause by clause against the numbers above
cands = {d: sentence_check["per_duplex"][d] for d in zero_any}
with_d1 = [d for d, v in cands.items() if v["n_d1_hits"] > 0]
art["the_sentence_this_stage_licenses"] = {
    "draft_from_record_32": "A pre-registered specificity rule defined over 16 contiguous nucleotides "
        "is blind to a single mismatch in the central thirteen positions of a 19-mer, and an exhaustive "
        "Hamming screen shows that one of the three duplexes recorded as carrying no other-locus match "
        "of any kind in fact carries a one-mismatch processed-pseudogene hit and four other "
        "protein-coding genes within two mismatches.",
    "clause_by_clause": {
        "blind_to_a_single_mismatch_in_the_central_N_positions":
            {"measured": blind["n_central_positions_blind_to_a_single_mismatch"],
             "draft_said": 13},
        "three_duplexes_recorded_with_no_other_locus_match_of_any_kind":
            {"measured": zero_any, "n": len(zero_any), "draft_said": 3},
        "duplexes_among_those_three_carrying_a_distance_1_other_locus_hit": with_d1,
    },
    "corrected": None,
}

NCB = blind["n_central_positions_blind_to_a_single_mismatch"]
_words = {13: "thirteen", 12: "twelve", 14: "fourteen", 11: "eleven", 15: "fifteen"}
def _num(n):
    w = {0: "zero", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six",
         7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve",
         13: "thirteen"}
    return w.get(n, str(n))
if with_d1:
    d1d = with_d1[0]
    v = cands[d1d]
    bts = sorted({h["transcript_biotype"] for h in v["d1_hits"]})
    npc = len(v["distinct_protein_coding_transcript_genes_d_le_2"])
    corrected = (
        "A pre-registered specificity rule defined over %d contiguous nucleotides is blind to a single "
        "mismatch in the central %s positions of a 19-mer, and an exhaustive Hamming screen shows that "
        "%s of the %s duplexes recorded as carrying no other-locus match of any kind in fact carries "
        "%s distance-1 site%s (matched transcript biotype: %s) and %s other protein-coding gene%s "
        "within two mismatches."
        % (NM, _words.get(NCB, str(NCB)), _num(len(with_d1)), _num(len(zero_any)),
           _num(v["n_d1_hits"]), "" if v["n_d1_hits"] == 1 else "s", "; ".join(bts),
           _num(npc), "" if npc == 1 else "s"))
else:
    corrected = (
        "A pre-registered specificity rule defined over %d contiguous nucleotides is blind to a single "
        "mismatch in the central %s positions of a 19-mer, and an exhaustive Hamming screen finds no "
        "distance-1 other-locus site for any of the %s duplexes recorded as carrying no other-locus "
        "match of any kind - the clause the pre-registration record drafted does not hold and is withdrawn."
        % (NM, _words.get(NCB, str(NCB)), _num(len(zero_any))))
art["the_sentence_this_stage_licenses"]["corrected"] = corrected
art["the_sentence_this_stage_licenses"]["corrected_is_the_reportable_one"] = True
print(json.dumps({"zero_any": zero_any,
                  "with_d1": with_d1,
                  "cands": cands,
                  "blind_n": blind["n_central_positions_blind_to_a_single_mismatch"]},
                 indent=1, default=str))

os.makedirs(OUT_DIR, exist_ok=False)
with open(OUT_JSON, "w") as fh:
    json.dump(art, fh, indent=1, default=str)

L = []
L.append("# Stage 65 - the mismatch-tolerant specificity screen\n")
L.append("Generated %s. Code `%s`, sha256[:16] `%s`.\n" %
         (art["generated_utc"], os.path.relpath(code_path, ROOT), art["code_sha256_16"]))
L.append("Authority: %s (`%s`).\n" % (LICENCE["authority"], LICENCE["authority_file"]))
L.append("**%s**\n" % LICENCE["gap_status"])
L.append("## The sentence this stage licenses\n")
L.append("> %s\n" % corrected)
L.append("## Fixtures\n")
L.append("| fixture | expected | observed | held |")
L.append("|---|---|---|---|")
for f in FIX:
    L.append("| %s | `%s` | `%s` | %s |" % (f["fixture"], f["expected"], f["observed"],
                                            "yes" if f["held"] else "**NO**"))
L.append("")
L.append("## Other-locus burden per duplex (self and duplicate-annotation hits excluded)\n")
L.append("| duplex | class | gene | raw d0 | raw d1 | raw d2 | raw d3 | seed-intact d<=2 | "
         "seed-intact d<=3 | other protein-coding genes d<=2 | expressed in HCC1937 d<=2 |")
L.append("|---|---|---|---|---|---|---|---|---|---|---|")
for q in queries:
    did = q["duplex_id"]
    c = summ[did]["combined"]["other"]
    L.append("| %s | %s | %s | %d | %d | %d | %d | %d | %d | %d | %d |" % (
        did, q["role_class"], q["gene_symbol"] or "-", c["raw"]["0"], c["raw"]["1"],
        c["raw"]["2"], c["raw"]["3"], c["seed_intact_2_8"]["d_le_2"],
        c["seed_intact_2_8"]["d_le_3"],
        len(c["raw"]["distinct_protein_coding_transcript_genes_d_le_2"]),
        c["raw"]["expression_weighted"]["EXPRESSED_d_le_2"]))
L.append("")
L.append("## The falsifier: the within-gene matched background\n")
L.append("| duplex | burden | rank among all examined windows | n windows | rank among windows "
         "that also pass stage 43's exact-match rules | n such windows |")
L.append("|---|---|---|---|---|---|")
for did, r in RANKS.items():
    a_ = r["rank_among_all_examined_windows"]
    b_ = r["rank_among_windows_that_also_pass_stage43_exact_match_rules"]
    L.append("| %s | %d | %d | %d | %s | %d |" % (
        did, r["burden_seed_intact_other_locus_d_le_2"],
        a_["rank_ascending_1_is_lowest_burden"], a_["n"],
        (str(b_["rank_ascending_1_is_lowest_burden"]) if b_ else "n/a"),
        r["n_windows_passing_stage43_exact_match_rules"]))
L.append("")
L.append("## What this stage does NOT establish\n")
for x in art["what_this_stage_does_NOT_establish"]:
    L.append("- %s" % x)
L.append("")
open(OUT_MD, "w").write("\n".join(L))
art["artifact_sha256_16"] = hashlib.sha256(open(OUT_JSON, "rb").read()).hexdigest()[:16]
log("wrote %s" % OUT_JSON)
log("fixtures: %d, failed: %d" % (len(FIX), sum(1 for f in FIX if not f["held"])))
