# RNAi-detectability admission instrument — stage 39_admission

Artifact digest: `8070179f3e4c08d7`   code `982abdba20f9f739` (copy beside it)

the per-gene RNAi-detectability ADMISSION Z of stage 37's pre-registration (results/37_prereg_turnover/PREREG_TURNOVER.json, sha256[:16] 9287ca2af04e5514). This stage builds the z only. It reads no half-life, computes no correlation, and contains no depth axis.

Panel: **82** `_BREAST` lines of the DEMETER2 combined screen. Cut: **z < -2.0** on the whole 95 % interval.

## Bands, one per shRNA-count stratum

| stratum | NEGv1 genes | centre | spread | usable |
|---|---:|---:|---:|---|
| 1-4 | 39 | 0.021604 | 0.10868 | yes |
| 10-20 | 165 | -0.02259 | 0.104261 | yes |
| 21-max | 192 | -0.028031 | 0.093138 | yes |
| 5-5 | 276 | 0.006468 | 0.116963 | yes |
| 6-9 | 164 | -0.009023 | 0.111748 | yes |

## Outcome across all genes

| state | genes |
|---|---:|
| admitted | 1345 |
| not_admitted | 14497 |
| not_resolved_at_this_reagent_depth | 1181 |
| information_insufficient | 286 |

## Operating characteristics, at the cut actually applied

| control set | n | admitted | not admitted | unresolved | insufficient | admitted / decided |
|---|---:|---:|---:|---:|---:|---:|
| Hart CEGv2 core-essential, the POSITIVE control | 684 | 459 | 125 | 51 | 0 | 0.786 |
| Hart NEGv1 non-essential, the NEGATIVE control | 926 | 13 | 790 | 33 | 0 | 0.0162 |

These are measured **at the threshold applied**, not at an optimum chosen afterwards (refusal 49), and the unresolved column is reported beside them rather than folded into either.

## Still required before the estimand can be computed

- a consensus mRNA half-life table, which is NOT on disk and is the one acquisition stage 40 needs
- the five controls of stage 37's pre-registration
- a resolvability bar from a measured spread, which stage 37 deliberately did not fix

