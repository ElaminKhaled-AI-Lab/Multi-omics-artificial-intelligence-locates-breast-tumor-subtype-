# Stage 35 - modality availability patterns

Generated 2026-11-25T01:08:25.

**Base set: 1098 primary-tumour patients** present in at least one of the six layers (digest `24d7bf8f9bfedaaa`). Every marginal below is against this base.

Frozen six-layer cohort reproduced byte-identically: **True** (digest `ffd84946402c80ad`, n = 528).

## Layer marginals

| Layer | Patients | Fraction of base |
|---|---:|---:|
| Transcriptome | 1095 | 0.9973 |
| DNA Methylation | 782 | 0.7122 |
| Copy Number | 1060 | 0.9654 |
| Somatic Mutation | 969 | 0.8825 |
| MicroRNA | 1078 | 0.9818 |
| Protein Array | 881 | 0.8024 |

## The 23 observed patterns

| Layers | n | Observed | Expected if independent | Deviation | Labelled | Basal fraction | Deaths / followed |
|---|---:|---:|---:|---:|---:|---:|---:|
| Transcriptome, DNA Methylation, Copy Number, Somatic Mutation, MicroRNA, Protein Array | 6 | 528 | 523.40 | +4.60 | 528 | 0.167 | 66 / 523 |
| Transcriptome, Copy Number, Somatic Mutation, MicroRNA, Protein Array | 5 | 217 | 211.50 | +5.50 | 217 | 0.207 | 36 / 208 |
| Transcriptome, DNA Methylation, Copy Number, Somatic Mutation, MicroRNA | 5 | 120 | 128.92 | -8.92 | 120 | 0.158 | 13 / 119 |
| Transcriptome, DNA Methylation, Copy Number, MicroRNA, Protein Array | 5 | 70 | 69.68 | +0.32 | 70 | 0.143 | 9 / 70 |
| Transcriptome, Copy Number, Somatic Mutation, MicroRNA | 4 | 58 | 52.10 | +5.90 | 58 | 0.103 | 6 / 55 |
| Transcriptome, DNA Methylation, Copy Number, MicroRNA | 4 | 27 | 17.16 | +9.84 | 27 | 0.259 | 7 / 27 |
| Transcriptome, Copy Number, MicroRNA, Protein Array | 4 | 16 | 28.16 | -12.16 | 16 | 0.125 | 1 / 14 |
| Transcriptome, DNA Methylation, Somatic Mutation, MicroRNA, Protein Array | 5 | 13 | 18.76 | -5.76 | 13 | 0.154 | 4 / 12 |
| Transcriptome, DNA Methylation, MicroRNA, Protein Array | 4 | 9 | 2.50 | +6.50 | 9 | 0.222 | 1 / 8 |
| Transcriptome, Somatic Mutation, MicroRNA, Protein Array | 4 | 8 | 7.58 | +0.42 | 8 | 0.000 | 2 / 8 |
| Transcriptome, DNA Methylation, Copy Number, Somatic Mutation, Protein Array | 5 | 7 | 9.71 | -2.71 | 7 | 0.714 | 1 / 7 |
| Transcriptome, Copy Number, Somatic Mutation, Protein Array | 4 | 5 | 3.92 | +1.08 | 5 | 0.000 | 2 / 5 |
| Transcriptome, Copy Number, MicroRNA | 3 | 4 | 6.94 | -2.94 | 4 | 0.500 | 1 / 4 |
| Transcriptome, Copy Number, Somatic Mutation | 3 | 3 | 0.97 | +2.03 | 3 | 0.000 | 0 / 3 |
| Transcriptome, DNA Methylation, Somatic Mutation, MicroRNA | 4 | 3 | 4.62 | -1.62 | 3 | 0.000 | 0 / 3 |
| DNA Methylation, Copy Number, Somatic Mutation, MicroRNA, Protein Array | 5 | 2 | 1.43 | +0.57 | 0 | - | 0 / 2 |
| Transcriptome, MicroRNA, Protein Array | 3 | 2 | 1.01 | +0.99 | 2 | 0.000 | 0 / 2 |
| Copy Number, Somatic Mutation, Protein Array | 3 | 1 | 0.01 | +0.99 | 1 | 1.000 | 0 / 1 |
| Transcriptome, Somatic Mutation, Protein Array | 3 | 1 | 0.14 | +0.86 | 1 | 0.000 | 0 / 1 |
| Transcriptome, Somatic Mutation, MicroRNA | 3 | 1 | 1.87 | -0.87 | 1 | 0.000 | 0 / 1 |
| Transcriptome, DNA Methylation, Somatic Mutation, Protein Array | 4 | 1 | 0.35 | +0.65 | 1 | 1.000 | 1 / 1 |
| Transcriptome, DNA Methylation, Copy Number, Protein Array | 4 | 1 | 1.29 | -0.29 | 1 | 0.000 | 0 / 1 |
| Transcriptome, DNA Methylation, Copy Number, Somatic Mutation | 4 | 1 | 2.39 | -1.39 | 1 | 1.000 | 0 / 1 |

> expected counts assume the six layers are assigned independently. They are not: assays were run in batches, so the deviation column DESCRIBES the distance from that fiction and is not a test of anything

## Does the intersection select?

Subtype composition, complete six versus the rest of the base: chi-square 2.1648 on 4 degrees of freedom, p = 0.7055.

Deaths: 66 of 523 inside against 84 of 553 outside; chi-square 1.4802 on 1 degrees of freedom, p = 0.2237.

> a large p is consistent with the intersection not shifting subtype composition; it is not evidence that it did not, because this test is powered only against composition shifts
