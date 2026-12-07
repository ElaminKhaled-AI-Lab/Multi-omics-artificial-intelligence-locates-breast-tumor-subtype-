# Gate X-R — restricted scope: **FAIL**, and Gate X's failure stands

Run 2026-11-22. **Gate X FAILED on the full set, on paralogue buffering
(`results/10_gate_x/GATE_X.md`), and nothing here resolves, supersedes or repairs
that verdict.** Pre-registration record 10 ruling 1 permitted this run as a **scope
restriction**, not as a second attempt, and required that every output naming
Gate X-R name Gate X's failure in the same sentence. This document does.

Scope: the **906 of 2,460 genes (36.8 %)** with no Ensembl protein-coding
paralogue. The confounder that failed Gate X cannot act on them.

## Verdict: **FAIL**

| # | Criterion | FAIL at | Observed | Verdict |
|---|---|---|---|---|
| XR-2 | copy-number adjustment stability | ρ<0.80 or flips>0.20 | ρ **0.9996**, flips 0.6 % | PASS |
| XR-3 | proximity / arm bias | ρ≥0.30 | **0.075** | PASS |
| XR-4 | reagent multiplicity | \|ρ\|≥0.30 | **0.052** | PASS |
| XR-6 | p53 subset agreement | ρ<0.70 | **0.987** | PASS |
| XR-class-size | class must be a category at all | <50 genes | **175** | PASS |
| **XR-calibration stability** | class membership agreement raw vs calibrated | **<0.80** | **0.637** | **FAIL** |
| XR-5 paralogue | — | — | **not applicable by construction** | — |

**M4 predicted in advance that calibration stability would be the criterion that
decided this gate, and it was.** In-scope sign flips under calibration run at
**36.8 %**, *higher* than the full set's 31.1 %.

### Why XR-5 says "not applicable" rather than "pass"

Inside the scope the paralogue count is identically zero, so there is no variable
to adjust for. The criterion that failed Gate X **has not been satisfied — it has
been placed outside the claim.** That distinction is the whole reason this is a
scope restriction, and stating it plainly is the condition on which the pre-registration record
allowed the run.

## The operationalisation that failed first

The first attempt stopped itself at **7 genes in scope** and the cause was ours.
The original rule required an HGNC gene-family size of at most 1 as a second
measure of "no paralogue", and **HGNC `gene_group` is a functional family
annotation, not paralogy**:

| | median HGNC family size |
|---|---:|
| genes with no Ensembl paralogue (906) | **35** |
| all 2,460 genes | **37** |

The same number. Only 11 genes in the whole set have a family size of 1, and 456
of the 906 paralogue-free genes sit in families of more than 20. The field's
per-feature out-of-sample R² in Gate X's X-1 diagnostic was **0.011** — near nil,
consistent with carrying no paralogy information. It was dropped as a scope
criterion and as a covariate, and **Gate X's verdict is unaffected**, because X-5
failed on the Ensembl measures.

Respecifying was permissible only because what had been examined was the
*covariate distribution*, never an in-scope contrast value. Pre-registration record 10
ruling 1b froze the rule at that point and replaced the lost guard with a **harder**
criterion rather than with nothing — the calibration-stability test above, which
is what then failed.

**Limitation, stated rather than implied:** no second operationalisation of human
paralogy independent of Ensembl Compara was available to this project, so the
scope rests on a single source.

## The mandatory bias audit

Required as an output whatever the verdict (session 10 ruling 1, condition 4).
Paralogue-free genes are **not** a random sample:

| | in scope (906) | excluded (1,554) | p |
|---|---:|---:|---:|
| LOEUF | 0.774 | 0.583 | ~0 |
| calibrated CRISPR essentiality | **−0.656** | −0.474 | ~0 |
| calibrated RNAi | −0.779 | −0.809 | 0.001 |
| expression (log2 TPM+1) | 5.28 | 4.67 | ~0 |
| calibrated contrast | **0.222** | **0.608** | ~0 |
| copy number | 3.007 | 3.046 | 1.6e−5 |
| genes within 1 Mb | 24 | 25 | 0.94 |
| lines used | 263 | 258 | 0.34 |

M2's concern is confirmed in substance: the subset differs on nearly everything
measurable. It is **more CRISPR-essential and more highly expressed**, which is
what paralogue buffering predicts — with no paralogue to cover the loss, a complete
knockout bites harder.

One direction is the opposite of what the pre-registration record expected and is reported without
being explained away: paralogue-free genes have **higher LOEUF**, meaning *less*
human population constraint on heterozygous loss of function. LOEUF measures
constraint in human populations and is not cell-essentiality; genes with
paralogues can be population-constrained for dosage reasons of their own. We note
the direction and do not interpret it further.

Equivalence-class rate is similar in and out of scope, so the class is not an
artefact of the subset.

## What this closes

Four of the mechanical confounders are genuinely clear — copy number, genomic
position, reagent multiplicity and p53 status — and they are clear **twice**, on
the full set and inside the scope. That is a real finding and it is not small.

But the classification does not survive **calibration**, inside the scope or
outside it. So the final shape of the result is unchanged and now rests on four
independent perturbations:

| Perturbation | Rank order | Class assignment |
|---|---:|---:|
| external per-line calibration, full set | ρ 0.847 | **31.1 % change sign** |
| external per-line calibration, in scope | — | **36.8 % change sign**; class agreement **0.637** |
| per-line copy-number adjustment | ρ 0.999 | 0.5 % change sign |
| paralogue-buffering adjustment | ρ 0.904–0.964 | 47–77 % of class survives |

**The two-point screen contrast is a robust ordering and an unidentifiable
classification, and the thing that makes it unidentifiable is the scaling choice
rather than any confounder.** Removing the confounder changes nothing, because the
confounder was never the problem.

## Consequences

1. **S\* remains forbidden.** Session 10 ruling 2 fixed this in advance for a
   Gate X-R pass; it applies all the more to a failure.
2. **No class or state from this contrast, in any scope.**
3. **The ordering may be reported**, in scope and out, with the calibration stated.
4. **G8 is the only route**, and six proxy routes have now closed on measurement:
   circularity, dimensionality, coverage, class content, classification on
   paralogue buffering, and classification on calibration inside the scope where
   paralogue buffering cannot act.

---

## Re-adjudication, 2026-11-22 (additive; nothing above is altered)

`READJUDICATION.json`. Pre-registration record 12 ruling 1.

The failing criterion above — calibration stability — was **withdrawn as
ill-posed** by pre-registration record 11: it compared class membership under the
calibrated contrast, which has a unit, against class membership under the raw
contrast, which has none (the same nominal margin of 0.25 is 0.181 anchor-units on
the raw CRISPR scale and 0.486 on the raw DEMETER2 scale). The objection is
arithmetic and outcome-independent; it would have applied had the criterion passed
at 0.95.

Its well-posed successor, **Gate X-C**, was declared with criteria fixed in advance
and **passed on all four** — anchor resampling 0.927, anchor choice 0.9963, sign
stability between anchorings 0.0057, anchor validity both schemes.

**Gate X-R is therefore re-adjudicated to PASS on its substantive criteria.** The
record keeps both verdicts; this is not a silent upgrade. The pre-registration record distinguished
this from the move it refused at session 7, where the pseudobulk estimator question
arose *from inspecting the gate's failures*.

**Named here as condition 2 of the ruling requires: Gate X FAILED on the full set,
on paralogue buffering, and this restricted pass excludes that confounder by
definition rather than defeating it.** S\* remains forbidden. M5's dissent — that
the full-set failure should stay the headline — is recorded and unresolved.
