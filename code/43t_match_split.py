#!/usr/bin/env python3
"""
Stage 43t - split each duplex's non-coding matches into PERFECT 19-nt complements
and 16-nt-only partial matches.

Why. The design artifacts record both kinds in one field,
`noncoding_locus_matches`, and the distinction is the one that decides whether a
locus is a presumptive second target: a perfect 19-nt complement to a transcript
implies slicer-mediated cleavage of it, while a 16-of-19 partial match does not.
Recording them together discards exactly the information gap G17's obligation
turns on. Found by an adversarial review of stage 43.

Additive: the design artifact is untouched. Usage:
    python3 code/43t_match_split.py <DUPLEX_ARM0.json>
writes MATCH_SPLIT.json beside it. Exit 2 missing input, 3 output exists.
"""
import os, sys, json, gzip, bisect, hashlib

def die(c, m):
    sys.stderr.write(f"REFUSED (exit {c}): {m}\n"); sys.exit(c)

FA = ("/path/to/project1/reference/"
      "transcriptome.fa.gz")

def main(art_path):
    if not os.path.isfile(art_path): die(2, art_path)
    out_p = os.path.join(os.path.dirname(art_path), "MATCH_SPLIT.json")
    if os.path.exists(out_p): die(3, out_p)
    recs, cur, buf = [], None, []
    with gzip.open(FA, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if cur: recs.append((cur, "".join(buf).upper()))
                cur = line[1:].rstrip().split("|"); buf = []
            else: buf.append(line.strip())
    recs.append((cur, "".join(buf).upper()))
    big = "\x00".join(s for _, s in recs)
    sym = [h[5] for h, _ in recs]
    starts, p = [], 0
    for _, s in recs:
        starts.append(p); p += len(s) + 1

    def hits(pat):
        o, i = set(), big.find(pat)
        while i != -1:
            o.add(sym[bisect.bisect_right(starts, i) - 1]); i = big.find(pat, i + 1)
        return o

    a = json.load(open(art_path))
    per, u19, u16 = {}, set(), set()
    for g in a["genes"]:
        dup = set(g.get("duplicate_annotations_of_the_target") or {})
        for d in g["duplexes"]:
            t = d["target_site_dna_19"]
            h19 = hits(t) - {g["gene_symbol"]} - dup
            h16 = set()
            for k in range(4): h16 |= hits(t[k:k + 16])
            h16 = h16 - {g["gene_symbol"]} - dup - h19
            u19 |= h19; u16 |= h16
            per[d["duplex_id"]] = {
                "perfect_19nt_complement_loci": sorted(h19),
                "partial_16nt_only_loci": sorted(h16),
                "n_perfect_19nt": len(h19), "n_partial_16nt_only": len(h16),
            }
    out = {
        "stage": "43t_match_split",
        "describes": art_path,
        "what_the_split_means":
            "a PERFECT 19-nt complement to a transcript implies slicer-mediated "
            "cleavage of that transcript, so such a locus is a presumptive "
            "SECOND TARGET. A 16-of-19 partial match does not imply cleavage. "
            "The design artifact records both in one field, which discards the "
            "distinction gap G17's obligation turns on.",
        "not_an_off_target_claim":
            "none of these loci is protein-coding in the transcript matched "
            "(refusal 61), and a duplicate annotation of the target is excluded "
            "as the target itself (refusal 62). Whether any of them is "
            "transcribed in HCC1937 is NOT measured (gap G17).",
        "union_perfect_19nt": sorted(u19),
        "union_partial_16nt_only": sorted(u16),
        "n_union_perfect_19nt": len(u19),
        "n_union_partial_16nt_only": len(u16),
        "per_duplex": per,
    }
    body = json.dumps(out, indent=2)
    open(out_p, "w").write(body + "\n")
    print(json.dumps({"artifact": out_p,
                      "sha256_16": hashlib.sha256(body.encode()).hexdigest()[:16],
                      "perfect_19nt_loci": len(u19),
                      "partial_16nt_only_loci": len(u16),
                      "zero_match_duplexes": [k for k, v in per.items()
                                              if not v["n_perfect_19nt"]
                                              and not v["n_partial_16nt_only"]]},
                     indent=2))

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.stderr.write("usage: 43t_match_split.py <DUPLEX_ARM0.json>\n"); sys.exit(2)
    main(sys.argv[1])
