# G8 Arm 0 calibration duplexes — stage 43_duplex_arm0

Artifact digest (sha256[:16] of the JSON body): `5e54a80befbc9891`

These are **designed candidate duplexes**. Nothing here has been synthesised, transfected or assayed, no activity is predicted, and no sequence or patent search has been run — on novelty the only available sentence is *we did not search*.

## RPL9 (ENSG00000163682)

- status: **design_failed_insufficient_admissible_sites**
- scaffold: `ENST00000645496.2`, 2420 nt
- scaffold reason: the longest protein_coding transcript of this gene whose longest open reading frame translates exactly to reviewed UniProt entry P32969 (192 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold.
- isoforms: 15 total, 7 protein-coding
- isoform tier applied: 2
- sites examined 483, admissible 0

- **relaxation**: tier 1 yielded 0 admissible candidates, fewer than the pre-registered 3

| id | role | site | guide 5'→3' | GC | seed-complement count |
|---|---|---|---|---:|---:|

## RPS14 (ENSG00000164587)

- status: **design_failed_insufficient_admissible_sites**
- scaffold: `ENST00000401695.8`, 2314 nt
- scaffold reason: the longest protein_coding transcript of this gene whose longest open reading frame translates exactly to reviewed UniProt entry P62263 (151 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold.
- isoforms: 8 total, 5 protein-coding
- isoform tier applied: 2
- sites examined 360, admissible 0

- **relaxation**: tier 1 yielded 0 admissible candidates, fewer than the pre-registered 3

| id | role | site | guide 5'→3' | GC | seed-complement count |
|---|---|---|---|---:|---:|

## ALDOA (ENSG00000149925)

- status: **design_failed_insufficient_admissible_sites**
- scaffold: `ENST00000412304.6`, 1603 nt
- scaffold reason: the longest protein_coding transcript of this gene whose longest open reading frame translates exactly to reviewed UniProt entry P04075 (364 aa). Isoforms that do not reproduce the reviewed sequence were not used as the scaffold.
- isoforms: 19 total, 13 protein-coding
- isoform tier applied: 2
- sites examined 999, admissible 0

- **relaxation**: tier 1 yielded 0 admissible candidates, fewer than the pre-registered 3

| id | role | site | guide 5'→3' | GC | seed-complement count |
|---|---|---|---|---:|---:|

## Non-targeting control

- `UUAACGCAUCCAACGUAUC`+dTdT (guide), GC 0.421
- pseudo-random 19-mers from Python random.Random(43), first candidate at attempt 28 satisfying every compositional rule, a seed-complement count below the 10th percentile of all 4096 hexamers, and zero 19-nt and zero 16-nt matches to any transcript in the background.
- Zero exact matches is not zero off-target activity, and a designed control is not a validated one. A commercially validated non-targeting control must be run alongside this sequence, not instead of the verification above.

## Chemistry

Unmodified ribonucleotides, with 2'-deoxythymidine 3' overhangs. No 2'-O-methyl or 2'-fluoro patterning is specified. The reason is that Arm 0's job is to estimate the residual standard deviation of the phenotype assay; a modification pattern is a second factor and would be confounded with sequence identity in an arm this size, which is the same defect pre-registration record 26 found in Arm A. Chemistry patterning is deferred to the arm that can vary it against a fixed sequence set.

