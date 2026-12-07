# Gate D — final ruling after both acquisitions

Supersedes the FAIL of earlier today (`GATE_D.md`), which was run before
DEMETER2 and the Perturb-seq matrix were acquired. Criteria unchanged, and in
the D3 case the threshold was **not** adjusted after seeing the result.

| Part | Question | Earlier | Now |
|---|---|---|---|
| D1 | partial-loss (RNAi) arm present? | FAIL | **PASS** |
| D2 | guide efficacy as an independent per-line axis? | FAIL | **FAIL**, unchanged |
| D3 | ≥ 10 genes with a usable measured dose–response? | FAIL (0) | **FAIL (8)** |

## Overall: **PASS** — on D1 alone

## D1 — the proxy inventory is constructible

DEMETER2 combined RNAi (figshare 6025238 v6, DOI 10.6084/m9.figshare.6025238.v6)
against DepMap CRISPR 24Q4. Full report: `../06_gate_d2/GATE_D2.md`.

| Criterion | Threshold | Observed |
|---|---|---|
| identifier mapping | ≥ 80 % | **98.5 %** (701 of 712 lines) |
| genes with a dependency in ≥ 20 shared lines | ≥ 200 | **3,869** |

**546 shared cell lines, 45 of them breast.** 15,205 genes present in both.

Both criteria cleared by a wide margin. **Paper 1 is unblocked.** Two cautions
travel with it and belong in every output: the comparison is **cross-era and
cross-pipeline** (2020 RNAi against 2024 CRISPR), and *constructible is not
valid* — whether the contrast means anything is Gate X'.

## D3 — the measured axis works, and still misses the bar

`../05_perturbseq_axis/`. The configuration pre-registration record 6 accepted was built:
per-cell expression of the targeted gene from the 10X matrix as the knockdown
axis, against `gamma` from the pooled growth screen as the phenotype. **Two
different assays**, so the axes are independent — unlike the G7 table, where they
were the same number.

19,594 singlet cells with good coverage, 17,477 assigned to a phenotyped sgRNA,
2,110 non-targeting controls. 102 sgRNAs obtained an axis across 20 of the 25
genes.

**And it produces a genuine dose–response.** RPL9, for instance:

| sgRNA | cells | residual fraction | gamma (day 10) |
|---|---:|---:|---:|
| P1P2_00 | 116 | 0.131 | −0.670 |
| P1P2_01 | 71 | 0.135 | −0.498 |
| P1P2_05 | 96 | 0.157 | −0.385 |
| P1P2_04 | 93 | 0.357 | −0.294 |
| P1P2_07 | 159 | 0.508 | −0.207 |

Monotone: as residual expression rises, the growth defect shrinks. RPS14 spans
residual 0.103 to 0.752 with gamma from −0.481 to −0.0006. This is what the G7
table could not give and what S\* requires.

**But only 8 of 25 genes clear the acceptance criteria** (≥ 4 sgRNAs spanning
≥ 40 % of residual range): EIF2S1, ALDOA, GATA1, RPS15, RPS14, SEC61A1, HSPA5,
HSPA9. The pre-registration record set the bar at 10. It came out at 8.

**The threshold has not been moved.** D3 fails by two genes. Raising the bar
after seeing the data would be the same error this project has spent the day
avoiding, so if the bar is to change it must be an explicit, logged override with
a stated rationale — a decision for the principal investigator and the pre-registration record,
not a silent edit.

Why genes dropped out, reported rather than filtered quietly:

- **CAD and COX11**: residual span exactly 0.000 — the target gene was not
  detected in either sgRNA or control cells. Either below the detection floor of
  this assay or a symbol mismatch; it must be checked before either is used.
- **DUT, POLR1D, ATP5E, RAN**: spans of 0.10 to 0.22. Their sgRNA series simply
  does not reach shallow knockdown, so no threshold is locatable.
- **5 of 25 genes** had no sgRNA with at least 10 assigned cells.
- **RPL9 narrowly misses** at a span of 0.378 against the 0.40 bar, despite the
  clean monotone series above. That is the criterion doing its job rather than
  being wrong.

## What changes, and what does not

**Changes:** Paper 1 can proceed on the DEMETER2 × CRISPR inventory, and there is
now a small independent ground-truth set (8 genes) to test the proxy against.

**Does not change:** all of this labels pan-essential or pan-cancer genes. None
of it gives a suppression requirement for a gene this programme would drug in a
basal-like breast tumour. **G8 remains the only route to that.**

---

## Amendment pointer, 2026-11-21 (additive; nothing above is altered)

The open decision recorded above has been settled. The principal investigator's
instruction was **both**: keep the verdict and log an override.

- **D3 remains FAIL.** The recorded number does not move.
- An explicit override, `results/04_gate_d/D3_OVERRIDE.json`, permits the 8-gene
  set to be used as the Gate X-prime independence check and for nothing else. It
  does not permit describing D3 as passed, does not make the 8 genes an S\*
  training set, and does not reduce the priority of G8.
- The CAD / COX11 question is answered in
  `results/05_perturbseq_axis/CAD_COX11_DIAGNOSIS.md`. It is **not** a symbol
  mismatch: CAD is detected in 50.3 % of cells at 0.75 UMI per cell and COX11 in
  68.4 % at 1.31, against 120.8 and 225.0 for RPL9 and RPS14, so the per-cell
  **median** estimator collapses and the span is 0.000 by arithmetic. Exactly two
  genes were lost this way against a bar missed by two, so the estimator may be
  re-run only as a declared sensitivity analysis over all 25 genes and never as a
  re-run of this gate. Pre-registration record 7, ruling 2.
