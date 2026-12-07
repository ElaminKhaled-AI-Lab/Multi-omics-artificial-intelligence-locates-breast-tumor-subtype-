#!/usr/bin/env python3
"""
Stage 43z - the two-sided control refusal 61 demands for stage 43's biotype rule.

The specificity rule claims to separate two classes: a match to a second
protein-coding gene (exclude the site) from a match to a processed pseudogene
(record it and keep the site). A rule that claims to separate two classes is
worthless until it has been shown to return a DIFFERENT answer on a known
member of each class. This script is that test, and it is kept in the
repository because the rule failed it once.

Exit 0 if the transcript-level rule passes both sides, 1 otherwise. The
gene-level rule is run alongside and is EXPECTED to fail side A; that failure
is the finding, not a regression.
"""
import importlib.util
spec = importlib.util.spec_from_file_location("d43", "code/43_duplex_design.py")
d = importlib.util.module_from_spec(spec); spec.loader.exec_module(d)
ref = "/path/to/project1/reference"
names, genes, symbols, biotypes, seqs = d.load_transcriptome(ref + "/transcriptome.fa.gz")
bg = d.Background(seqs, symbols, biotypes)

# Class A: must be ADMITTED. An RPL9 site whose only non-self matches are in
# pseudogenes and in one processed_transcript of a gene that also has coding
# transcripts (TIPIN).
A = "CAGTATCTCAAGCCCAGAA"   # RPL9 scaffold site 596-614
# Class B: must be REJECTED. A TP53 19-mer, asked about as if it were RPS14.
i = [k for k in range(len(symbols)) if symbols[k] == "TP53" and biotypes[k] == "protein_coding"][0]
B = seqs[i][400:419]

cases = [("A  pseudogene-only match (MUST be admitted)", A, "RPL9", True),
         ("B  foreign coding-transcript match (MUST be rejected)", B, "RPS14", False)]
print(f"{'case':56s} {'gene-level rule':>18s} {'transcript-level':>18s}")
rows = []
for label, seq, target, should_admit in cases:
    cg, _ = bg.classify(bg.genes_matching(seq), target)
    ct, nt = bg.classify_tx(bg.loci_matching(seq), target)
    old_admits = not cg
    new_admits = not ct
    rows.append((label, should_admit, old_admits, new_admits, cg, ct, nt))
    print(f"{label:56s} {'admits' if old_admits else 'rejects':>18s} "
          f"{'admits' if new_admits else 'rejects':>18s}")
print()
for label, want, old, new, cg, ct, nt in rows:
    print(f"{label}")
    print(f"   wanted: {'admit' if want else 'reject'}")
    print(f"   gene-level       coding hits: {cg or 'none'}  -> "
          f"{'CORRECT' if old == want else 'WRONG'}")
    print(f"   transcript-level coding hits: {ct or 'none'}  -> "
          f"{'CORRECT' if new == want else 'WRONG'}")
    if nt:
        print(f"   transcript-level records as non-coding: {len(nt)} loci, "
              f"e.g. {nt[:4]}")
old_pass = all(o == w for _, w, o, _, _, _, _ in rows)
new_pass = all(n == w for _, w, _, n, _, _, _ in rows)
print()
print(f"gene-level rule passes the two-sided test:       {old_pass}")
print(f"transcript-level rule passes the two-sided test: {new_pass}")
import sys
sys.exit(0 if new_pass else 1)
