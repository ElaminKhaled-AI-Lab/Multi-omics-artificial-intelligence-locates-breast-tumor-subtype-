#!/usr/bin/env python3
"""
Stage 43w - isoform-coverage profile for the G8 Arm 0 calibration genes.

Measures, for every 19-nt window of each gene's scaffold transcript, how many of
that gene's protein-coding isoforms contain it. This is the quantity stage 43's
isoform TIERS were a proxy for, and the proxy was found to be vacuous for RPL9
(refusal 23's pattern; amendment A3.1). The profile is recorded separately so the
trade-off it describes is on disk independently of any one design run.

Reads only Project 1's reference FASTA. Writes results/43_coverage_profile/.
Exit 2 if PROJECT2_ROOT is unset or an input is missing, 3 if the output exists.
"""
import collections
import gzip
import hashlib
import json
import os
import sys

STAGE = "43_coverage_profile"
DL = 19
# scaffold and 1-based ORF bounds as stage 43 derived them (longest ORF whose
# translation equals the reviewed UniProt sequence)
GENES = collections.OrderedDict([
    ("RPL9", ("ENSG00000163682", "ENST00000645496.2", 193, 771, "P32969")),
    ("RPS14", ("ENSG00000164587", "ENST00000401695.8", 208, 663, "P62263")),
    ("ALDOA", ("ENSG00000149925", "ENST00000412304.6", 310, 1404, "P04075")),
])
CDS_OFFSET_NT = 75


def die(code, msg):
    sys.stderr.write(f"REFUSED (exit {code}): {msg}\n")
    sys.exit(code)


def main():
    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT is unset or not a directory")
    fa = os.path.join(os.path.dirname(root.rstrip("/")), "reference",
                      "transcriptome.fa.gz")
    if not os.path.isfile(fa):
        die(2, f"required input absent: {fa}")
    outdir = os.path.join(root, "results", STAGE)
    outjson = os.path.join(outdir, "COVERAGE_PROFILE.json")
    if os.path.exists(outjson):
        die(3, f"{outdir} already holds an artifact")

    want = {v[0] for v in GENES.values()}
    iso = collections.defaultdict(dict)
    cur, buf = None, []
    with gzip.open(fa, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if cur:
                    iso[cur[0]][cur[1]] = "".join(buf).upper()
                h = line[1:].rstrip().split("|")
                g = h[1].split(".")[0]
                cur = ((g, h[0]) if g in want and h[7] == "protein_coding"
                       else None)
                buf = []
            elif cur is not None:
                buf.append(line.strip())
    if cur:
        iso[cur[0]][cur[1]] = "".join(buf).upper()

    out = {"stage": STAGE,
           "what_this_measures":
               "for every 19-nt window of each gene's scaffold transcript, "
               "the number of that gene's protein-coding isoforms containing "
               "it. This is the quantity stage 43's isoform tiers "
               "approximate; for RPL9 the tier-2 requirement set reduces to "
               "the scaffold alone, so the tier measured nothing and this "
               "profile is what must be read instead (amendment A3.1).",
           "input": {"path": fa},
           "genes": []}
    for sym, (ensg, tx, orf_s, orf_e, acc) in GENES.items():
        seqs = iso[ensg]
        scaf = seqs[tx]
        n = len(seqs)
        prof = [sum(1 for s in seqs.values() if scaf[i:i + DL] in s)
                for i in range(len(scaf) - DL + 1)]
        hist = {str(k): v for k, v in sorted(collections.Counter(prof).items())}
        blocks, i = [], 0
        while i < len(prof):
            if prof[i] == n:
                j = i
                while j < len(prof) and prof[j] == n:
                    j += 1
                blocks.append([i + 1, j + DL - 1])
                i = j
            else:
                i += 1
        lo, hi = orf_s - 1 + CDS_OFFSET_NT, orf_e - 3 - DL + 1
        cds = prof[lo:hi] if hi > lo else []
        out["genes"].append({
            "gene_symbol": sym, "ensembl_gene": ensg,
            "scaffold_transcript": tx, "scaffold_length": len(scaf),
            "uniprot_accession": acc, "orf_1based": [orf_s, orf_e],
            "protein_coding_isoforms": n,
            "coverage_histogram_over_all_windows": hist,
            "full_coverage_blocks_1based": blocks,
            "full_coverage_nt": sum(b - a + 1 for a, b in blocks),
            "within_the_tier_A_cds_window": {
                "windows": len(cds),
                "coverage_min": min(cds) if cds else None,
                "coverage_max": max(cds) if cds else None,
                "windows_at_full_coverage": sum(1 for x in cds if x == n),
            },
        })

    os.makedirs(outdir, exist_ok=True)
    import shutil
    me = os.path.abspath(__file__)
    shutil.copy2(me, os.path.join(outdir, os.path.basename(me)))
    body = json.dumps(out, indent=2)
    with open(outjson, "w") as fh:
        fh.write(body + "\n")
    digest = hashlib.sha256(body.encode()).hexdigest()[:16]

    L = [f"# Isoform-coverage profile, G8 Arm 0 genes — stage {STAGE}", "",
         f"Artifact digest: `{digest}`", "", out["what_this_measures"], "",
         "| gene | isoforms | scaffold | full-coverage nt | blocks | "
         "CDS-window coverage min–max | CDS windows at full coverage |",
         "|---|---:|---:|---:|---|---|---|"]
    for g in out["genes"]:
        w = g["within_the_tier_A_cds_window"]
        L.append(
            f"| {g['gene_symbol']} | {g['protein_coding_isoforms']} | "
            f"{g['scaffold_length']} nt | {g['full_coverage_nt']} | "
            + (", ".join(f"{a}–{b}" for a, b in
                         g["full_coverage_blocks_1based"][:4]) or "none")
            + f" | {w['coverage_min']}–{w['coverage_max']} | "
            f"{w['windows_at_full_coverage']} of {w['windows']} |")
    L += ["", "## Coverage histograms", ""]
    for g in out["genes"]:
        L.append(f"- **{g['gene_symbol']}**: "
                 + ", ".join(f"{k} isoform(s): {v} windows" for k, v in
                             g["coverage_histogram_over_all_windows"].items()))
    L.append("")
    with open(os.path.join(outdir, "COVERAGE_PROFILE.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(json.dumps({"artifact": outjson, "sha256_16": digest}, indent=2))


if __name__ == "__main__":
    main()
