# Diagnostic — is Gate X-C's XC-4 falsifiable?

Run 2026-11-22 on the operator's challenge: *"No way XC-4 should successfully
pass."* **Diagnostic only. Changes no verdict.** Under the standing rule from
pre-registration record 7, a defect found by inspecting a gate's own output goes to the
pre-registration record, which fixes a **successor** gate's criteria before any successor runs.

## 1. Six of XC-4's eight numbers are identities

The Hart map is, per cell line, `x → (x − med_NEG)/(med_NEG − med_CEG)`.
Evaluated at `med_NEG` it returns 0. Evaluated at `med_CEG` it returns
`(med_CEG − med_NEG)/(med_NEG − med_CEG) = −1`. Both hold for **any two gene
sets whatsoever**.

Measured deviation from (−1, 0): **0.00e+00**. Machine-exact, which is the
signature of arithmetic read back rather than data. Only two of XC-4's numbers
were measurements — the non-essential median under the not-expressed scheme,
0.0008 (CRISPR) and 0.0178 (DEMETER2).

## 2. The decisive control

| | |
|---|---:|
| size-matched random gene sets passing XC-4 (655 pseudo-CEG, 785 pseudo-NEG, 200 draws) | **200 / 200** |
| median absolute separation those random sets achieve | **0.0064** CRISPR, **0.0076** DEMETER2 |
| random draws clearing the separation guard on 90 % of lines | **0 / 200** |

The protection XC-4 claimed was supplied all along by the **separation guard**.

## 3. The worse defect — XC-2 cannot see a reversed answer

Swap the anchor roles (zero ← CEG median, minus-one ← NEG median). This negates
every gene's contrast exactly.

| | |
|---|---:|
| would it pass XC-4? | No |
| **class agreement with the correct anchoring** | **1.0000** |
| sign-flip share | **1.0000** |

Algebra, not luck: the three-state output is `|contrast| < δ`, symmetric about
zero, so negation leaves every class membership unchanged.

## 4. The two anchorings shared a component

| | CRISPR | DEMETER2 |
|---|---:|---:|
| zero shift, in Hart anchor-units (median) | **−0.001** | **−0.018** |
| p95 absolute shift | 0.008 | 0.047 |
| scale ratio, not-expressed over Hart | 0.999 | 0.982 |

Both schemes used the **same** minus-one anchor. XC-2 varied one anchor point by
one to five percent of a single unit, so its 0.9963 was close to a restatement
that the two zero anchors coincide.

## 5. What survived, and got stronger

| | |
|---|---:|
| split-half (calibrate on one half, read the **disjoint** half) | CRISPR CEG **−0.9974** / NEG **−0.0077**; D2 CEG **−0.9447** / NEG **+0.0133** |
| two **fully disjoint** anchorings | agreement **0.9650**, sign flips **0.0191**, Spearman 0.9983 |
| paralogue-free subset of that | agreement 0.9592 |
| global rather than per-line anchoring | agreement 0.9890, sign flips 0.0065 |

## 6. The scales, which restate the whole claim

| | CRISPR | DEMETER2 |
|---|---:|---:|
| per-line non-essential median, raw | **+0.0023** | **−0.0061** |
| per-line core-essential median, raw | **−1.3787** | **−0.5327** |
| anchor separation | **1.3799** | **0.5208** |

Both screens are already centred on non-essentials. The zero point was never the
problem; the **2.65-fold dynamic-range difference** is the whole effect, and the
correction is one scale factor per screen.

Successors: **Gate X-C2** (pre-registration record 13 ruling 5) and the refusals 21–23
this diagnostic produced.
