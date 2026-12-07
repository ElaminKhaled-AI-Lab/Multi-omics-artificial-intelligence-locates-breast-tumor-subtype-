# Gate X-C — is the classification stable under variation in the calibration? **PASS**

Run 2026-11-22. Criteria fixed by pre-registration record 11 ruling 2 **before this stage
read a matrix**. **Gate X FAILED on paralogue buffering
(`results/10_gate_x/GATE_X.md`) and nothing here touches that.**

## What was broken, and it was our criterion rather than the data

Gate X-R's calibration-stability criterion compared class membership under the
**calibrated** contrast, which has a unit, against class membership under the
**raw** contrast, which has none. Measured: the same nominal margin of 0.25 is
**0.181** anchor-units on the raw CRISPR scale and **0.486** on the raw DEMETER2
scale. A difference of two quantities measured in different units has no unit, and
a margin cannot be applied to it.

So the criterion was testing agreement against an undefined object. **Gate X-R's
FAIL stands** — a gate is not un-failed by re-examining its criterion afterwards —
but its interpretation is **withdrawn**, and the pre-registration record recorded the standing rule
that follows: *state the unit of every quantity in a criterion before fixing it,
and refuse any quantity that has none.* This is the second time the programme has
fixed a criterion on a quantity that could only behave one way.

**The sign result survives untouched.** A sign needs no unit: `C − D > 0` is
well-defined whatever the units of C and D.

## Verdict: **PASS**

| # | Criterion | FAIL at | Observed | Verdict |
|---|---|---|---|---|
| XC-1 | anchor-set resampling, 200 bootstraps of the Hart sets; a gene is stable if its class is unchanged in ≥95 % | stable share < 0.80 | **0.927**, median agreement **1.000** | **PASS** |
| XC-2 | agreement between Hart anchoring and a **not-expressed-gene** anchoring | < 0.80 | **0.9963** | **PASS** |
| XC-3 | sign-flip share between the two **anchorings** | > 0.20 | **0.0057** | **PASS** |
| XC-4 | each scheme must actually calibrate | either fails | both PASS | **PASS** |

The second anchor is the one that makes this a real test, and M2 proposed it: for
each cell line, the genes **not expressed in that line** are non-essential in it by
construction, since a gene that is not transcribed cannot be a dependency. A median
of **4,246** such genes per line, usable in **541 of 546** lines. That anchor comes
from expression, not from anyone's curated essential-gene list, so agreement with
the Hart anchor is not agreement between two versions of the same opinion.

XC-4 exists because a degenerate anchor can be perfectly stable and perfectly
meaningless. Under both schemes the Hart core-essential median sits below −0.5 and
the non-essential median within ±0.2 of zero.

The paralogue-free scope behaves identically: stable share 0.921, agreement 0.998,
sign flips 0.0055 over 906 genes.

## This corrects the programme's own headline

The previous summary said the classification was unidentifiable **because of the
scaling choice**. That was wrong, and the error was ours rather than the data's.
The corrected statement, with the numbers that separate the two claims:

| Comparison | Sign-flip share |
|---|---:|
| anchored against **unanchored** | **31.06 %** |
| one anchoring against **another anchoring** | **0.57 %** |

So:

1. **An uncalibrated two-point contrast is not interpretable.** 31 % of genes carry
   the wrong sign relative to any properly anchored version, because the two
   screens' dynamic ranges differ by 2.68×. That is the cost of not calibrating.
2. **A calibrated contrast's classification is stable to how you calibrate.**
   Anchor sampling and anchor choice both leave it essentially unchanged.
3. **The remaining failure is biological, not metrological.** Gate X fails on
   **paralogue buffering**, and that is now the only unresolved confounder of the
   classification.

The three-line result the programme should carry is therefore:

> The two-point screen contrast must be calibrated against an external ruler before
> it is differenced — 31 % of genes otherwise carry the wrong sign. Once calibrated,
> its ordering and its classification are both stable to the calibration, to copy
> number, to genomic position, to reagent multiplicity, to p53 status, to RNAi-side
> precision and to hierarchical shrinkage. **The one thing it does not survive is
> paralogue buffering.**

## Consequences

1. **S\* remains forbidden** (session 11 ruling 3). Gate X's paralogue failure is
   untouched, and only G8 can license the term.
2. **The calibration contract in `ARCHITECTURE.md` is now evidence-backed**, not
   merely prudent: differencing two screens without a common external ruler
   mislabels about a third of genes.
3. **Gate X-R needs re-adjudication by the pre-registration record**, not by this file. Every one
   of its substantive criteria passed and its only failing criterion has been
   withdrawn as ill-posed and replaced by a successor that passes. Whether that
   amounts to a pass on the paralogue-free scope is a ruling, and pre-registration record 12
   makes it.
4. **No validity claim.** The measured-truth comparison remains null at every n.
