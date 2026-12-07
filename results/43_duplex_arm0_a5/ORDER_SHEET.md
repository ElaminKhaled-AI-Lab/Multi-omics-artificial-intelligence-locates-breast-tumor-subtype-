# siRNA synthesis order sheet — G8 Arm 0 calibration

**Read before ordering.**

- These sequences are **designed candidates**. Nothing here has been synthesised,
  transfected or assayed, and **no activity is predicted** for any of them: the
  published design rules were applied as filters, not as a model (refusal 56).
- **Novelty is not claimed.** No sequence-level search and no patent search has been
  performed in this programme. The only available statement is *we did not search*
  (refusal 54, gap G13).
- **Specificity is partial.** The checks behind this sheet are **exact-match only**
  over the GENCODE transcriptome: the full 19-mer and its four 16-nt windows. An
  alignment-based off-target screen admitting mismatches and gaps has **not** been
  run (gap G16), and seed-level partial complementarity — the dominant off-target
  mechanism in RNA interference — is invisible to an exact-match check.
- Any **non-coding locus** listed against a duplex shares at least 16 contiguous
  nucleotides with it. Those loci are not excluded, and whether they are transcribed
  in HCC1937 has **not** been measured (gap G17).
- The **non-targeting control below is designed, not validated.** A commercially
  validated non-targeting control must be run beside it, never instead of it.
- Chemistry is deliberately plain: unmodified ribonucleotides, 2'-deoxythymidine 3'
  overhangs, no 2'-O-methyl or 2'-fluoro patterning. The reason is in the artifact.

Artifact: `results/43_duplex_arm0_a5/DUPLEX_ARM0.json`
Filter stack: **a5**  (post-hoc; see the amendments in the artifact)

## Strands to synthesise

| duplex | role | strand | sequence 5'→3' | 3' overhang | nt |
|---|---|---|---|---|---:|
| ARM0-RPL9-01 | primary | sense | `CGUUCGGACUAUUUGUAGU` | dTdT | 21 |
| ARM0-RPL9-01 | primary | guide (antisense) | `ACUACAAAUAGUCCGAACG` | dTdT | 21 |
| ARM0-RPL9-02 | primary | sense | `GUUUCAAAUUCAGCGGCUU` | dTdT | 21 |
| ARM0-RPL9-02 | primary | guide (antisense) | `AAGCCGCUGAAUUUGAAAC` | dTdT | 21 |
| ARM0-RPL9-03 | primary | sense | `GGAUGGUAUCUAUGUCUCU` | dTdT | 21 |
| ARM0-RPL9-03 | primary | guide (antisense) | `AGAGACAUAGAUACCAUCC` | dTdT | 21 |
| ARM0-RPL9-04 | reserve | sense | `CUCAAGCCCAGAAAGAUGA` | dTdT | 21 |
| ARM0-RPL9-04 | reserve | guide (antisense) | `UCAUCUUUCUGGGCUUGAG` | dTdT | 21 |
| ARM0-RPS14-01 | primary | sense | `CUUUCUGGCAAGGAAACCA` | dTdT | 21 |
| ARM0-RPS14-01 | primary | guide (antisense) | `UGGUUUCCUUGCCAGAAAG` | dTdT | 21 |
| ARM0-RPS14-02 | primary | sense | `GUCUGCCAUAUCUUUGCAU` | dTdT | 21 |
| ARM0-RPS14-02 | primary | guide (antisense) | `AUGCAAAGAUAUGGCAGAC` | dTdT | 21 |
| ARM0-RPS14-03 | primary | sense | `CAGGAGGAAAUAGGACCAA` | dTdT | 21 |
| ARM0-RPS14-03 | primary | guide (antisense) | `UUGGUCCUAUUUCCUCCUG` | dTdT | 21 |
| ARM0-ALDOA-01 | primary | sense | `GUGUCAUCCUCUUCCAUGA` | dTdT | 21 |
| ARM0-ALDOA-01 | primary | guide (antisense) | `UCAUGGAAGAGGAUGACAC` | dTdT | 21 |
| ARM0-ALDOA-02 | primary | sense | `CCCAAGUUAUCAAAUCCAA` | dTdT | 21 |
| ARM0-ALDOA-02 | primary | guide (antisense) | `UUGGAUUUGAUAACUUGGG` | dTdT | 21 |
| ARM0-ALDOA-03 | primary | sense | `GCGUUGUGUGCUGAAGAUU` | dTdT | 21 |
| ARM0-ALDOA-03 | primary | guide (antisense) | `AAUCUUCAGCACACAACGC` | dTdT | 21 |
| ARM0-ALDOA-04 | reserve | sense | `CAAUGUUCUGGCCCGUUAU` | dTdT | 21 |
| ARM0-ALDOA-04 | reserve | guide (antisense) | `AUAACGGGCCAGAACAUUG` | dTdT | 21 |

## What is known about each duplex

| duplex | gene | site on scaffold | GC | isoform coverage | other coding genes | non-coding loci sharing 16+ nt |
|---|---|---|---:|---:|---|---|
| ARM0-RPL9-01 | RPL9 (`ENST00000645496.2`) | 399–417 | 0.421 | 7 of 7 | none | AC243919.1, RPL9P25, RPL9P32, RPL9P7, TIPIN |
| ARM0-RPL9-02 | RPL9 (`ENST00000645496.2`) | 652–670 | 0.421 | 7 of 7 | none | AC243919.1, RPL9P18, RPL9P21, RPL9P25, RPL9P28, RPL9P7, TIPIN |
| ARM0-RPL9-03 | RPL9 (`ENST00000645496.2`) | 720–738 | 0.421 | 7 of 7 | none | AC010469.1, AC243919.1, AL954705.1, RPL9P16, RPL9P18, RPL9P25, RPL9P3, RPL9P32, RPL9P6, RPL9P7, TIPIN |
| ARM0-RPL9-04 | RPL9 (`ENST00000645496.2`) | 602–620 | 0.474 | 7 of 7 | none | AC005377.1, AC008716.1, AC013356.1, AC079193.1, AC243919.1, AL163973.1, RPL9P14, RPL9P16, RPL9P18, RPL9P25, RPL9P28, RPL9P3, RPL9P31, RPL9P32, RPL9P7, SNHG14, TIPIN |
| ARM0-RPS14-01 | RPS14 (`ENST00000401695.8`) | 346–364 | 0.474 | 5 of 5 | none | none |
| ARM0-RPS14-02 | RPS14 (`ENST00000401695.8`) | 295–313 | 0.421 | 5 of 5 | none | AL031727.1, AL365357.1, AL591846.1 |
| ARM0-RPS14-03 | RPS14 (`ENST00000401695.8`) | 506–524 | 0.474 | 5 of 5 | none | AC093106.1, AL031727.1, AL121835.1, AL365357.1, RPS14P8 |
| ARM0-ALDOA-01 | ALDOA (`ENST00000412304.6`) | 536–554 | 0.474 | 12 of 13 | none | ALDOAP1 |
| ARM0-ALDOA-02 | ALDOA (`ENST00000412304.6`) | 593–611 | 0.368 | 12 of 13 | none | ALDOAP1 |
| ARM0-ALDOA-03 | ALDOA (`ENST00000412304.6`) | 753–771 | 0.474 | 11 of 13 | none | none |
| ARM0-ALDOA-04 | ALDOA (`ENST00000412304.6`) | 813–831 | 0.474 | 9 of 13 | none | none |

## Which matches imply cleavage

A **perfect 19-nt complement** to a transcript implies slicer-mediated cleavage of it, so that locus is a presumptive **second target**. A 16-of-19 partial match does not imply cleavage. Of the 32 loci this set matches, **24 are perfect complements** and 8 are partial.

| duplex | perfect 19-nt | 16-nt only |
|---|---:|---:|
| ARM0-RPL9-01 | 5 | 0 |
| ARM0-RPL9-02 | 7 | 0 |
| ARM0-RPL9-03 | 9 | 2 |
| ARM0-RPL9-04 | 13 | 4 |
| ARM0-RPS14-01 | 0 | 0 |
| ARM0-RPS14-02 | 2 | 1 |
| ARM0-RPS14-03 | 4 | 1 |
| ARM0-ALDOA-01 | 1 | 0 |
| ARM0-ALDOA-02 | 1 | 0 |
| ARM0-ALDOA-03 | 0 | 0 |
| ARM0-ALDOA-04 | 0 | 0 |

**3 duplexes match nothing at all**: `ARM0-RPS14-01`, `ARM0-ALDOA-03`, `ARM0-ALDOA-04`. If gap G17 cannot be discharged before a plate is run, these are the duplexes whose interpretation does not depend on it.


## The trade-off to weigh before ordering

Isoform coverage and other-locus promiscuity pull against each other, because the stretches of a transcript shared by all its isoforms are also the stretches its processed pseudogenes reproduce. In this set:

- `ARM0-RPL9-01`: coverage 7/7, 5 other loci sharing 16+ nt
- `ARM0-RPL9-02`: coverage 7/7, 7 other loci sharing 16+ nt
- `ARM0-RPL9-03`: coverage 7/7, 11 other loci sharing 16+ nt
- `ARM0-RPL9-04`: coverage 7/7, 17 other loci sharing 16+ nt
- `ARM0-RPS14-01`: coverage 5/5, 0 other loci sharing 16+ nt
- `ARM0-RPS14-02`: coverage 5/5, 3 other loci sharing 16+ nt
- `ARM0-RPS14-03`: coverage 5/5, 5 other loci sharing 16+ nt
- `ARM0-ALDOA-01`: coverage 12/13, 1 other loci sharing 16+ nt
- `ARM0-ALDOA-02`: coverage 12/13, 1 other loci sharing 16+ nt
- `ARM0-ALDOA-03`: coverage 11/13, 0 other loci sharing 16+ nt
- `ARM0-ALDOA-04`: coverage 9/13, 0 other loci sharing 16+ nt

**Coverage is measured. Whether those loci are transcribed in HCC1937 is not** (gap G17), and it cannot be measured with the expression table currently in hand, which covers protein-coding genes only. So this set trades a measured deficiency for an unmeasured risk, which is the right direction only if G17 is discharged first.

**Cleanest reagents here** (fewest other-locus matches): `ARM0-RPS14-01`, `ARM0-ALDOA-03`, `ARM0-ALDOA-04` — 0 other loci sharing 16 or more nucleotides. 7 of 11 duplexes occur in **every** protein-coding isoform of their gene.

Read that last count per gene, not absolutely: a gene with no window shared by all its isoforms cannot reach full coverage at all, and for ALDOA the measured maximum anywhere in the transcript is **12 of 13** (`results/43_coverage_profile/`). A duplex at its gene's measured maximum is at the ceiling the sequence allows, not short of one.

## What is NOT known about each duplex

Checked on **all 11** duplexes above, not on one: each carries these fields empty, by name, with its source stated.

- `expected_activity`: **null** on every duplex — no prediction is made. The published rule sets are applied as filters, not as a model of activity (refusal 56); measuring activity is what G8 Arm 0 does.
- `measured_knockdown`: **null** on every duplex — not measured. This duplex has never been synthesised, transfected or assayed.
- `required_suppression_depth`: **null** on every duplex — not measured. G8 Arm 0 is the experiment that would measure it; no value may be carried from any model (refusal 55).
- `novelty_status`: **not searched** on every duplex

## Non-targeting control

| duplex | strand | sequence 5'→3' | 3' overhang |
|---|---|---|---|
| ARM0-NTC-01 | sense | `GAUACGUUGGAUGCGUUAA` | dTdT |
| ARM0-NTC-01 | guide | `UUAACGCAUCCAACGUAUC` | dTdT |

- Zero exact matches is not zero off-target activity, and a designed control is not a validated one. A commercially validated non-targeting control must be run alongside this sequence, never instead of it.

## Controls that must be on the plate, and are not oligonucleotides

- carrier only, at every carrier dose used
- untreated
- a positive control able to show the assay detects a lethal phenotype
- a target not expressed in HCC1937, to separate siRNA-load toxicity from target silencing
- a commercially validated non-targeting control alongside the designed one above

## Before any bench work

- short-tandem-repeat authentication of the working HCC1937 vial
- RT-qPCR reference genes validated in HCC1937
- a validated immunoblot antibody for each calibration target
- expression of every recorded non-coding matching locus in HCC1937 (gap G17)
- the Arm 0 pre-registration of G8 section 7, written and timestamped before the first plate
