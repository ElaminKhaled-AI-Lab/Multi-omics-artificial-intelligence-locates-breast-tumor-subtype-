# Stage 65 - the mismatch-tolerant specificity screen

Generated 2026-11-30T14:49:29.782911+00:00. Code `code/65_mismatch_specificity_screen.py`, sha256[:16] `2ea5ca62ae0b3b2c`.

Authority: pre-registration record 32, section 3.3, route D1 (amended), and ruling 8 item (2) (`preregistration/record-32.md`).

**PARTIAL discharge of G16. G16 STAYS OPEN. docs/DATA_GAPS.md G16 reads, verbatim: 'no duplex may be described as specificity-screened until M10 has run with a proper aligner.' This stage is an exhaustive Hamming screen, not an aligner: it admits substitutions only, never insertions, deletions or gapped alignments, and it carries no accessibility or thermodynamic term.**

## The sentence this stage licenses

> A pre-registered specificity rule defined over 16 contiguous nucleotides is blind to a single mismatch in the central thirteen positions of a 19-mer, and an exhaustive Hamming screen shows that one of the three duplexes recorded as carrying no other-locus match of any kind in fact carries one distance-1 site (matched transcript biotype: processed_pseudogene) and five other protein-coding genes within two mismatches.

## Fixtures

| fixture | expected | observed | held |
|---|---|---|---|
| transcriptome_fa_gz_bytes | `74589847` | `74589847` | yes |
| transcriptome_fa_gz_sha256_16 | `d466d80c567789d4` | `d466d80c567789d4` | yes |
| n_transcripts | `232117` | `232117` | yes |
| concatenated_bases_sum_of_transcript_lengths | `374895279` | `374663163` | **NO** |
| concatenated_bases_under_stage43s_joined_string_definition | `374895279` | `374895279` | yes |
| protein_coding_gene_symbols | `19671` | `19671` | yes |
| median_hexamer_count | `83480.0` | `83480.0` | yes |
| seed_complement_hexamer_count_ARM0_RPL9_01 | `67599` | `67599` | yes |
| n_queries | `17` | `17` | yes |
| ACH-000223_is_HCC1937 | `HCC1937` | `HCC1937` | yes |
| hcc1937_log2tpm1_RPL9 | `9.567157525180694` | `9.567157525180694` | yes |
| hcc1937_log2tpm1_RPS14 | `10.286326727090549` | `10.286326727090549` | yes |
| hcc1937_log2tpm1_ALDOA | `10.86611979330307` | `10.86611979330307` | yes |
| hcc1937_log2tpm1_ANKRD60_is_zero | `0.0` | `0.0` | yes |
| index_and_direct_algorithms_agree_at_d_le_2 | `0` | `0` | yes |
| reproduces_MATCH_SPLIT_perfect_19nt_loci_for_all_11_designated_duplexes | `0` | `0` | yes |
| scaffold_length_RPL9 | `2420` | `2420` | yes |
| reproduces_candidate_sites_examined_RPL9 | `483` | `483` | yes |
| scaffold_length_RPS14 | `2314` | `2314` | yes |
| reproduces_candidate_sites_examined_RPS14 | `360` | `360` | yes |
| scaffold_length_ALDOA | `1603` | `1603` | yes |
| reproduces_candidate_sites_examined_ALDOA | `999` | `999` | yes |
| scaffold_length_ANKRD60 | `1038` | `1038` | yes |
| reproduces_candidate_sites_examined_ANKRD60 | `942` | `942` | yes |
| every_duplex_site_lies_in_its_genes_examined_window_set | `[]` | `[]` | yes |

## Other-locus burden per duplex (self and duplicate-annotation hits excluded)

| duplex | class | gene | raw d0 | raw d1 | raw d2 | raw d3 | seed-intact d<=2 | seed-intact d<=3 | other protein-coding genes d<=2 | expressed in HCC1937 d<=2 |
|---|---|---|---|---|---|---|---|---|---|---|
| ARM0-RPL9-01 | designated | RPL9 | 6 | 3 | 5 | 25 | 12 | 21 | 0 | 1 |
| ARM0-RPL9-02 | designated | RPL9 | 7 | 8 | 16 | 105 | 7 | 22 | 2 | 9 |
| ARM0-RPL9-03 | designated | RPL9 | 10 | 7 | 3 | 72 | 18 | 26 | 0 | 1 |
| ARM0-RPL9-04 | designated | RPL9 | 13 | 9 | 33 | 292 | 30 | 147 | 4 | 12 |
| ARM0-RPS14-01 | designated | RPS14 | 0 | 1 | 31 | 188 | 24 | 55 | 5 | 5 |
| ARM0-RPS14-02 | designated | RPS14 | 2 | 1 | 4 | 115 | 5 | 29 | 0 | 1 |
| ARM0-RPS14-03 | designated | RPS14 | 4 | 2 | 16 | 230 | 14 | 31 | 2 | 13 |
| ARM0-ALDOA-01 | designated | ALDOA | 1 | 0 | 15 | 238 | 3 | 68 | 4 | 12 |
| ARM0-ALDOA-02 | designated | ALDOA | 1 | 0 | 15 | 87 | 5 | 32 | 4 | 7 |
| ARM0-ALDOA-03 | designated | ALDOA | 0 | 0 | 1 | 79 | 1 | 46 | 0 | 0 |
| ARM0-ALDOA-04 | designated | ALDOA | 0 | 0 | 6 | 35 | 6 | 6 | 1 | 6 |
| ARM0-ANKRD60-01 | absent_target_control | ANKRD60 | 0 | 0 | 0 | 15 | 0 | 0 | 0 | 0 |
| ARM0-ANKRD60-02 | absent_target_control | ANKRD60 | 0 | 0 | 10 | 90 | 0 | 7 | 1 | 7 |
| ARM0-ANKRD60-03 | absent_target_control | ANKRD60 | 0 | 0 | 0 | 19 | 0 | 6 | 0 | 0 |
| ARM0-ANKRD60-04 | absent_target_control | ANKRD60 | 0 | 0 | 3 | 48 | 3 | 9 | 0 | 0 |
| ARM0-ANKRD60-05 | absent_target_control | ANKRD60 | 0 | 0 | 0 | 22 | 0 | 4 | 0 | 0 |
| ARM0-NTC-01 | non_targeting_control | - | 0 | 0 | 0 | 17 | 0 | 0 | 0 | 0 |

## The falsifier: the within-gene matched background

| duplex | burden | rank among all examined windows | n windows | rank among windows that also pass stage 43's exact-match rules | n such windows |
|---|---|---|---|---|---|
| ARM0-RPL9-01 | 12 | 103 | 483 | 98 | 420 |
| ARM0-RPL9-02 | 7 | 19 | 483 | 19 | 420 |
| ARM0-RPL9-03 | 18 | 237 | 483 | 216 | 420 |
| ARM0-RPL9-04 | 30 | 448 | 483 | 398 | 420 |
| ARM0-RPS14-01 | 24 | 342 | 360 | 301 | 314 |
| ARM0-RPS14-02 | 5 | 147 | 360 | 135 | 314 |
| ARM0-RPS14-03 | 14 | 289 | 360 | 255 | 314 |
| ARM0-ALDOA-01 | 3 | 361 | 999 | 334 | 733 |
| ARM0-ALDOA-02 | 5 | 491 | 999 | 436 | 733 |
| ARM0-ALDOA-03 | 1 | 133 | 999 | 126 | 733 |
| ARM0-ALDOA-04 | 6 | 540 | 999 | 473 | 733 |
| ARM0-ANKRD60-01 | 0 | 1 | 942 | 1 | 766 |
| ARM0-ANKRD60-02 | 0 | 1 | 942 | 1 | 766 |
| ARM0-ANKRD60-03 | 0 | 1 | 942 | 1 | 766 |
| ARM0-ANKRD60-04 | 3 | 480 | 942 | 442 | 766 |
| ARM0-ANKRD60-05 | 0 | 1 | 942 | 1 | 766 |

## What this stage does NOT establish

- that any duplex is specificity-screened. G16 STAYS OPEN: no aligner has been run, and a substitution-only Hamming screen is not an alignment.
- that any counted site is an off-target in fact. A sequence match is not a measured interaction: no transfection, no sequencing, no reporter and no assay of any kind was performed in this programme.
- that any duplex silences anything, enters any cell, or affects viability. Nothing was assayed.
- that the design framework is validated against an established siRNA tool. The named-comparator arm that Objective 3 asks for is NOT run in this stage; this stage supplies only the measurement the comparator would be compared on.
- that a lower burden means higher specificity in the cell. Burden here counts sequence sites only, with no accessibility, thermodynamic, abundance-kinetic or Argonaute-loading term.
- that the expression weighting discharges G17. Every non-coding locus is absent from the protein-coding-only DepMap matrix and is returned in the NOT_IN_MATRIX state.
- that the within-gene rank licenses a choice between duplexes. The rank is reported with its ties and with the selected-subset comparison beside it; it is a background, not a decision rule.
- any statement about this cohort being TNBC. The label in this programme is PAM50 basal-like.
- anything about the seed-complement frequency statistic of the published literature, which needs 3' UTR coordinates this tree does not hold (gap G15).
