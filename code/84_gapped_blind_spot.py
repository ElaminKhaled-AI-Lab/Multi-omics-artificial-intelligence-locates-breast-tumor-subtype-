#!/usr/bin/env python3
"""
Project 2, stage 84 - WHAT A GAPPED ALIGNMENT SEES AND AN UNGAPPED RULE CANNOT.

Pre-registered in docs/STAGES_80_86_PREREG_2026-12-01.md. Authorised by
pre-registration record 34, position 4.

THE LIMITATION THIS ANSWERS. Manuscript v7.0 says: "The Hamming screen is not
an alignment, and no duplex here is specificity-screened." The second half of
that sentence stays true whatever this stage returns - pre-registration refusal 64 is
binding and gap G16 stays open. The first half is turned into a number: a
Hamming screen compares a 19-mer to a 19-nt window position by position, so a
site that requires an insertion or a deletion to line up is invisible to it by
construction. This stage counts those sites.

THE DECLARED BAR, quoted from the pre-registration:

  "The ungapped rule has a measurable blind spot if at least one duplex
   acquires at least one off-target site under the gapped alignment that the
   ungapped rule did not report. If no duplex acquires a site, the blind spot
   is empty on this corpus for these duplexes, and that is a reportable
   negative."

THE ERROR MODEL, AND ITS COVERAGE BOUND. Exactly one single-nucleotide
insertion or deletion, plus at most one mismatch: edit distance at most two
with an indel present. Sites reachable only with two indels, or with one indel
and two or more mismatches, are NOT screened here. That bound is declared, not
discovered, and it makes every count below a LOWER bound on the blind spot.

WHY THE SEED SCHEME IS COMPLETE FOR THAT MODEL. The 19-mer is split into three
disjoint six-nucleotide blocks at offsets 0, 6 and 12. With at most two errors
across the 19-mer, at most two of the three blocks can contain an error, so at
least one block is error-free and matches the target exactly. Every alignment
in the error model is therefore anchored by at least one block, and anchoring
on all three blocks finds all of them. Position 18 lies outside every block,
which does not weaken the argument: an error there is simply an error in no
block.

WHAT THIS STAGE CANNOT ESTABLISH. That any duplex is specificity-screened
(refusal 64). That this is a transcriptome-wide off-target screen: the corpus
is stage 65's corpus and no larger, and a real screen needs a validated
off-target model, not a distance. That an alignment-detectable site is a
biologically active off-target - Birmingham and colleagues showed that overall
identity is a poor predictor of silencing and that three-prime untranslated
seed matches are the better one, so a distance-based count is an upper bound on
nothing and a lower bound on nothing biological.

Usage:  python3 code/84_gapped_blind_spot.py
"""
from __future__ import annotations

import datetime
import gzip
import hashlib
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if not os.path.exists(os.path.join(ROOT, "PROJECT2_ROOT")):
    print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr)
    sys.exit(2)
RELIC = os.path.dirname(ROOT)
SELF = os.path.abspath(__file__)
OUT = os.path.join(ROOT, "results", "84_gapped_blind_spot")
P_FASTA = os.path.join(RELIC, "reference", "transcriptome.fa.gz")
P_SCREEN = os.path.join(ROOT, "results", "65_mismatch_specificity",
                        "MISMATCH_SCREEN.json")

PRE = {
    "duplex_bp": 19,
    "error_model": "exactly one single-nucleotide indel, plus at most one "
                   "mismatch (edit distance at most two, indel present)",
    "max_mismatches_beside_the_indel": 1,
    "seed_block_offsets": [0, 6, 12],
    "seed_block_len": 6,
    "orientation_screened": "guide_complement_site, which is the orientation "
                            "stage 65 reports as primary",
    "ungapped_comparison_distance": 3,
    "transcriptome_expected_bytes": 74589847,
    "transcriptome_expected_sha256_16": "d466d80c567789d4",
    "coverage_bound_declared": "two indels, or one indel with two or more "
                               "mismatches, are not screened; every count is "
                               "a lower bound on the blind spot",
}
SEP = 124
CODE = np.full(256, 255, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    CODE[c] = i


def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def log(m):
    print("  [%6.1fs] %s" % (time.time() - log.t0, m), flush=True)


log.t0 = time.time()


def main() -> int:
    if os.path.exists(os.path.join(OUT, "GAPPED_BLIND_SPOT.json")):
        print("refusing: artifact exists; a correction is a new run",
              file=sys.stderr)
        return 3
    os.makedirs(OUT, exist_ok=True)
    for p in (P_FASTA, P_SCREEN):
        if not os.path.exists(p):
            print("refusing: absent input %s" % p, file=sys.stderr)
            return 2

    fa_bytes = os.path.getsize(P_FASTA)
    fa_sha = sha16(P_FASTA)
    if fa_bytes != PRE["transcriptome_expected_bytes"] or \
            fa_sha != PRE["transcriptome_expected_sha256_16"]:
        print("refusing: the transcriptome FASTA is not the file stage 65 "
              "screened (%d bytes, sha %s); a blind-spot count against a "
              "different corpus is not comparable with stage 65's counts"
              % (fa_bytes, fa_sha), file=sys.stderr)
        return 3

    screen = json.load(open(P_SCREEN))
    queries = screen["queries"]

    # ---------------------------------------------------- load the corpus
    log("reading the FASTA")
    raw = gzip.open(P_FASTA, "rb").read()
    recs = raw.split(b"\n>")
    if recs[0][:1] != b">":
        print("refusing: FASTA does not start with '>'", file=sys.stderr)
        return 3
    recs[0] = recs[0][1:]
    buf = bytearray()
    tx_id, tx_ensg, tx_gene, tx_start, tx_len = [], [], [], [], []
    pos = 0
    for r in recs:
        nl = r.find(b"\n")
        f = r[:nl].decode().split("|")
        s = r[nl + 1:].replace(b"\n", b"")
        tx_id.append(f[0])
        tx_ensg.append(f[1])
        tx_gene.append(f[5])
        tx_start.append(pos)
        tx_len.append(len(s))
        buf += s
        buf.append(SEP)
        pos += len(s) + 1
    del raw, recs
    seq = np.frombuffer(bytes(buf), dtype=np.uint8)
    del buf
    N = seq.size
    tx_start = np.asarray(tx_start, dtype=np.int64)
    tx_len = np.asarray(tx_len, dtype=np.int64)
    tx_end = tx_start + tx_len
    n_tx = len(tx_id)
    total_bases = int(tx_len.sum())
    log("N=%d transcripts=%d bases=%d" % (N, n_tx, total_bases))

    if n_tx != screen["transcriptome_as_read"]["n_transcripts"] or \
            total_bases != screen["transcriptome_as_read"][
                "sum_of_transcript_lengths"]:
        print("refusing: the corpus parsed here (%d transcripts, %d bases) is "
              "not the corpus stage 65 parsed (%d, %d)"
              % (n_tx, total_bases,
                 screen["transcriptome_as_read"]["n_transcripts"],
                 screen["transcriptome_as_read"]["sum_of_transcript_lengths"]),
              file=sys.stderr)
        return 3

    code = CODE[seq]
    log("building the six-nucleotide key array")
    K = 6
    key = np.zeros(N - K + 1, dtype=np.uint32)
    bad = np.zeros(N - K + 1, dtype=bool)
    for i in range(K):
        c = code[i:i + N - K + 1]
        bad |= (c == 255)
        key |= (c.astype(np.uint32) << np.uint32(2 * i))
    key[bad] = np.uint32(0xFFFFFFFF)
    log("key array built")

    # Map every position to its transcript by searchsorted on the starts.
    def tx_of(p):
        return np.searchsorted(tx_start, p, side="right") - 1

    results, totals = {}, {"gapped_other_gene_sites": 0,
                           "invisible_to_the_ungapped_rule": 0}
    for qid, q in sorted(queries.items()):
        g = np.array([CODE[ord(ch)] for ch in q["guide_complement_site_dna_19"]],
                     dtype=np.uint8)
        if (g == 255).any():
            print("refusing: duplex %s has a non-ACGT base" % qid,
                  file=sys.stderr)
            return 3
        own = q["ensembl_gene"]

        # ------------------------------------------------- anchor the seeds
        cand = []
        for b in PRE["seed_block_offsets"]:
            k = np.uint32(0)
            for i in range(K):
                k |= np.uint32(int(g[b + i]) << (2 * i))
            hit = np.flatnonzero(key == k)
            for shift in (-1, 0, 1):
                cand.append(hit - b + shift)
        p = np.unique(np.concatenate(cand))
        p = p[(p >= 0) & (p + 20 <= N)]

        # ------------------------------------------------ test the model
        W = seq[p[:, None] + np.arange(20)]
        inside = ~(W == SEP).any(axis=1)
        p, W = p[inside], W[inside]
        Wc = CODE[W]
        ok_bases = ~(Wc == 255).any(axis=1)
        p, Wc = p[ok_bases], Wc[ok_bases]
        if p.size == 0:
            results[qid] = {"n_candidate_positions": 0, "n_gapped_sites": 0,
                            "n_in_other_genes": 0,
                            "n_invisible_to_the_ungapped_rule": 0, "sites": []}
            continue

        hits = {}          # (start, case, j) -> mismatches
        L = PRE["duplex_bp"]
        for j in range(1, L):
            # case A: the target carries one extra base at offset j, so the
            # guide's suffix aligns one position further along the target.
            mmA = ((Wc[:, :j] != g[:j]).sum(axis=1)
                   + (Wc[:, j + 1:L + 1] != g[j:L]).sum(axis=1))
            for idx in np.flatnonzero(mmA <= PRE[
                    "max_mismatches_beside_the_indel"]):
                hits[(int(p[idx]), "target_insertion", j)] = int(mmA[idx])
            # case B: the guide's base at position j has no partner in the
            # target, so the target span is one shorter.
            mmB = ((Wc[:, :j] != g[:j]).sum(axis=1)
                   + (Wc[:, j:L - 1] != g[j + 1:L]).sum(axis=1))
            for idx in np.flatnonzero(mmB <= PRE[
                    "max_mismatches_beside_the_indel"]):
                hits[(int(p[idx]), "guide_deletion", j)] = int(mmB[idx])

        # --------------------------------- classify each distinct position
        sites = {}
        for (start, case, j), mm in hits.items():
            t = int(tx_of(start))
            if start >= tx_end[t]:
                continue
            rec = sites.setdefault(start, {
                "start": start, "transcript": tx_id[t], "gene": tx_gene[t],
                "ensembl_gene": tx_ensg[t], "alignments": []})
            rec["alignments"].append({"case": case, "guide_position_1based": j,
                                      "mismatches_beside_the_indel": mm})

        other = [s for s in sites.values()
                 if s["ensembl_gene"].split(".")[0] != own.split(".")[0]]

        # Is the same place already visible to an ungapped Hamming screen?
        # The ungapped rule compares the 19-nt window at the same start.
        for s in other:
            w = CODE[seq[s["start"]:s["start"] + L]]
            s["ungapped_hamming_at_the_same_start"] = (
                int((w != g).sum()) if (w != 255).all() else None)
            s["invisible_to_the_ungapped_rule"] = (
                s["ungapped_hamming_at_the_same_start"] is None
                or s["ungapped_hamming_at_the_same_start"]
                > PRE["ungapped_comparison_distance"])
        invisible = [s for s in other if s["invisible_to_the_ungapped_rule"]]

        results[qid] = {
            "role": q["role"], "role_class": q.get("role_class"),
            "gene_symbol": q["gene_symbol"], "ensembl_gene": own,
            "n_candidate_positions": int(p.size),
            "n_gapped_sites_any_gene": len(sites),
            "n_in_other_genes": len(other),
            "n_invisible_to_the_ungapped_rule": len(invisible),
            "distinct_other_genes_hit": sorted(
                {s["gene"] for s in invisible}),
            "sites_invisible_to_the_ungapped_rule": sorted(
                invisible, key=lambda s: s["start"])[:50],
            "n_sites_listed": min(50, len(invisible)),
            "listing_is_truncated_at_50": len(invisible) > 50,
        }
        totals["gapped_other_gene_sites"] += len(other)
        totals["invisible_to_the_ungapped_rule"] += len(invisible)
        log("%-22s candidates %8d  gapped other-gene sites %5d  invisible to "
            "the ungapped rule %5d"
            % (qid, p.size, len(other), len(invisible)))

    n_duplex_with_a_new_site = sum(
        1 for v in results.values()
        if v.get("n_invisible_to_the_ungapped_rule", 0) > 0)
    verdict = "PASS" if n_duplex_with_a_new_site >= 1 else "FAIL"

    rep = {
        "stage": 84,
        "title": "the blind spot of an ungapped nucleotide rule, measured "
                 "against a gapped alignment on the same corpus",
        "generated_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "code_file": "code/84_gapped_blind_spot.py",
        "code_sha256_16": hashlib.sha256(
            open(SELF, "rb").read()).hexdigest()[:16],
        "prereg": {
            "spec": "docs/STAGES_80_86_PREREG_2026-12-01.md",
            "preregistration": "preregistration/record-34.md",
            "written_before_this_stage_ran": True,
        },
        "declared_bar_verbatim": (
            "The ungapped rule has a measurable blind spot if at least one "
            "duplex acquires at least one off-target site under the gapped "
            "alignment that the ungapped rule did not report. If no duplex "
            "acquires a site, the blind spot is empty on this corpus for these "
            "duplexes, and that is a reportable negative."),
        "prereg_constants": PRE,
        "why_the_seed_scheme_is_complete_for_the_error_model": (
            "three disjoint six-nucleotide blocks at offsets 0, 6 and 12; with "
            "at most two errors across the 19-mer at most two blocks can "
            "contain an error, so at least one is error-free and anchors the "
            "alignment exactly"),
        "corpus": {
            "path": P_FASTA, "bytes": fa_bytes, "sha256_16": fa_sha,
            "n_transcripts": n_tx, "sum_of_transcript_lengths": total_bases,
            "identical_to_the_corpus_stage_65_screened": True,
        },
        "n_duplexes_screened": len(results),
        "n_duplexes_with_at_least_one_new_site": n_duplex_with_a_new_site,
        "totals": totals,
        "per_duplex": results,
        "verdict": verdict,
        "verdict_meaning": (
            "PASS: the ungapped rule has a measurable blind spot, of at least "
            "the size counted here. FAIL: no site in the declared error model "
            "was found that the ungapped rule missed, on this corpus for these "
            "duplexes."),
        "what_this_stage_does_NOT_establish": [
            "that any duplex is specificity-screened; pre-registration refusal 64 is "
            "binding and gap G16 stays open",
            "that these counts are the whole blind spot; the error model is "
            "bounded at one indel and one mismatch, so every count is a lower "
            "bound",
            "that an alignment-detectable site silences anything; overall "
            "sequence identity is a poor predictor of RNA-interference "
            "off-target silencing, and a distance count is not a biological "
            "prediction",
            "anything about the second orientation; only the "
            "guide-complement-site orientation was screened",
        ],
    }
    with open(os.path.join(OUT, "GAPPED_BLIND_SPOT.json"), "w") as fh:
        json.dump(rep, fh, indent=2)

    print("\nstage 84 verdict: %s" % verdict)
    print("  %d of %d duplexes acquire at least one site the ungapped rule "
          "cannot see" % (n_duplex_with_a_new_site, len(results)))
    print("  %d gapped other-gene sites in total, %d of them invisible to the "
          "ungapped rule" % (totals["gapped_other_gene_sites"],
                             totals["invisible_to_the_ungapped_rule"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
