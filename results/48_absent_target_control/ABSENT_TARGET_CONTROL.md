# Stage 48_absent_target_control — the G8 Arm 0 absent-target control

Artifact digest `740402d99ca3cd9b`. Code `2af95ac78e8a1fec`, stage 43 rules `814ce0ea263990a6`, stack a5 unchanged.

**This gene is not a target.** It is chosen because it does nothing in this line. A viability loss on its arm identifies delivery load or innate sensing rather than silencing, which is the one thing three independent sequences per gene cannot separate.

## Control C1 — the rule rejects genes known to be expressed

| gene | log2(TPM+1) | admitted | reason |
|---|---:|---|---|
| RPL9 | 9.5672 | no | expressed at log2(TPM+1) 9.5672 |
| RPS14 | 10.2863 | no | expressed at log2(TPM+1) 10.2863 |
| ALDOA | 10.8661 | no | expressed at log2(TPM+1) 10.8661 |

All three must be rejected or the stage exits 4.

## Control C3 — did the paralogue rule bite?

1639 absent genes were removed by it. the paralogue rule removed genes, so it is not decorative

## Variant `hcc1937_only`

- absence required in K562: **False**
- 901 of 19193 genes admitted
- **chosen: ANKRD60**, 5 duplexes emitted from 42 admissible sites

### Genes tried, in the fixed order

| gene | paralogues | coding isoforms | emitted | outcome |
|---|---:|---:|---:|---|
| AC002456.2 |  |  |  | no reviewed UniProt entry with this gene name |
| AC022414.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AC092329.3 |  |  |  | no reviewed UniProt entry with this gene name |
| AC140504.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL354761.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL445238.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL445989.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL603764.2 |  |  |  | no reviewed UniProt entry with this gene name |
| AL845331.1 |  |  |  | no reviewed UniProt entry with this gene name |
| ANKRD60 | 0 | 1 | 5 | CHOSEN |

The order is built from annotation only, before any design was read, so nothing about a design result could reorder it.

## Variant `hcc1937_and_k562`

- absence required in K562: **True**
- 485 of 19193 genes admitted
- **chosen: ANKRD60**, 5 duplexes emitted from 42 admissible sites

### Genes tried, in the fixed order

| gene | paralogues | coding isoforms | emitted | outcome |
|---|---:|---:|---:|---|
| AC002456.2 |  |  |  | no reviewed UniProt entry with this gene name |
| AC022414.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AC092329.3 |  |  |  | no reviewed UniProt entry with this gene name |
| AC140504.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL354761.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL445238.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL445989.1 |  |  |  | no reviewed UniProt entry with this gene name |
| AL603764.2 |  |  |  | no reviewed UniProt entry with this gene name |
| AL845331.1 |  |  |  | no reviewed UniProt entry with this gene name |
| ANKRD60 | 0 | 1 | 5 | CHOSEN |

The order is built from annotation only, before any design was read, so nothing about a design result could reorder it.

## What is not measured here

Nothing on these duplexes has been synthesised, transfected or assayed. No activity is predicted for any of them, no sequence or patent search has been run, and whether the matched non-coding loci are transcribed in this line is unmeasured (gap G17).
