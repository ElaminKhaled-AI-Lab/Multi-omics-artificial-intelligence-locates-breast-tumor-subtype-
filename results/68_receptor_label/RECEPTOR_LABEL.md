# Stage 68 — the receptor label and the pathologist composition vector

Run 2026-11-30T13:48:27Z. Code `code/68_receptor_label_and_composition.py`, sha256₁₆ `4373f20f2ea97add`. Gap **G1**, Objective 2.

**A label is not a result.** This stage delivers a label and a measured proxy error. No endpoint, no survival analysis, no transfer of any basal-like finding onto the receptor label.

## (a) Three-state receptor label over the frozen 528

| state | n |
|---|---:|
| TNBC | 77 |
| non-TNBC | 405 |
| INDETERMINATE | 46 |

Fixture F1 expected 77 TNBC and measured **77** — held. Same table, no FISH rescue: 52. Same table, HER2 'not positive' counted as negative: 85.

## (b) Against the PAM50 basal-like proxy

| | TNBC | non-TNBC | INDETERMINATE |
|---|---:|---:|---:|
| basal-like | 60 | 19 | 9 |
| not basal-like | 17 | 386 | 37 |

Overlap **60**. Basal-like but not triple-negative **19** (plus 9 basal-like whose receptor status is indeterminate). Triple-negative but not basal-like **17**. Basal-like n = 88, not 86 — see the 86-versus-88 block in the JSON.

## (c) Composition

All seven variables present for **528** of 528 (count, not 'complete'). percent_tumor_cells present for 528.

One test, Mann-Whitney two-sided on percent_tumor_cells, basal-like (n=88, median 80.0) against the rest (n=440, median 76.5): U = 22043.5, p = 0.03935, rank-biserial r = 0.1386, Hodges–Lehmann shift 5.0.

## (d) Join audit

- clinical_patient biotab, key `bcr_patient_barcode`: 528 of 528 matched, losses ZERO.
- biospecimen_slide biotab, key `bcr_sample_barcode[:12]` after the sample-type-01 filter: 528 of 528 patients reached, 528 carrying all seven values.
- PanCanAtlas label table: 528 of 528 called, 0 without.

## What this stage does NOT establish

- that any result obtained on the PAM50 basal-like call applies to the receptor-defined triple-negative set - the two discordant cells are exactly the reason it does not
- any survival or endpoint claim; no endpoint variable was read and none may be derived from this artifact
- that the receptor label is correct - it is one institution's submitted immunohistochemistry call, read as submitted, with no re-scoring of slides and no second vendor's curation to check it against
- that the composition vector measures cell-type fractions; it is a pathologist's eyeball percentage on one or more slides, not a deconvolution and not a reference transfer
- that composition causes, explains or confounds any integration result in this programme; an imbalance is a reason to adjust and test, not an explanation
- anything about cellular uptake, gene silencing or cell death - nothing was assayed and no bench experiment was performed anywhere in this stage
- that the INDETERMINATE patients are negative or positive; they are unresolved and are reported as a third state rather than forced into a binary
- that a receptor label closes anything beyond G1's own wording; Gate A also depends on the G2 remainder
