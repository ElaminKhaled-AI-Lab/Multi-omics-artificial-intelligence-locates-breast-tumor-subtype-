# Gate X-C2 (PASS) and Gate X-P (FAIL)

Run 2026-11-22. Criteria fixed by **pre-registration record 13 rulings 5 and 6**, before
this stage read a matrix. Gate X-P's bar is **inherited verbatim** from Gate X's
X-5, chosen that way because the pre-registration record had already read the prior art and must
not pick a bar its own result can clear.

> **Standing rule introduced with this stage (refusal 23).** No criterion may be
> fixed without a named transformation that would make it fail, and that
> transformation runs as a control in the same script. A criterion whose control
> passes is reported as having no power and contributes no verdict.

---

## Why Gate X-C was repaired

The operator challenged XC-4's pass. The audit
(`../14_calibration_audit/CALIBRATION_AUDIT.json`) found:

| | |
|---|---|
| XC-4's Hart-scheme medians against the identity (−1, 0) | deviation **0.00e+00**, machine-exact |
| of XC-4's eight reported numbers | **six are identities**, two are measurements |
| size-matched **random** gene sets passing XC-4 | **200 of 200** |
| random draws clearing the **separation guard** | **0 of 200** (median separation achieved 0.0064) |

The map is `x → (x − med_NEG)/(med_NEG − med_CEG)`; evaluated at those two
medians it returns 0 and −1 for *any* two gene sets. The protection XC-4 claimed
was supplied all along by the separation guard. **Refusal 21.**

A second control settled XC-2. Swapping the anchor roles negates every gene's
contrast exactly — and because the three-state output is an equivalence test,
`|contrast| < δ`, which is symmetric about zero:

| role-swap control | |
|---|---|
| class agreement with the correct anchoring | **1.0000** |
| sign-flip share | **1.0000** |

Class agreement cannot detect a reversed answer. **Refusal 22**: agreement and
sign are reported together or not at all.

---

## Gate X-C2 — **PASS**

| | Criterion | Observed | FAIL if | Verdict |
|---|---|---|---|---|
| **XC2-1** | split-half: calibrate on half of each Hart anchor set, read the **disjoint** half | CRISPR CEG **−1.0301**, NEG **−0.0031**; D2 CEG **−1.0485**, NEG **−0.0135** | CEG outside −1 ± 0.25 or NEG outside ±0.15 | **PASS** |
| **XC2-2** | **power declaration**: random anchors must fail XC2-1 | **0 / 200** pass | ≥ 5 % pass | **PASS** |
| **XC2-3** | two **fully disjoint** anchorings, both legs | agreement **0.9825**, sign flips **0.0089**, Spearman 0.9983 | flips > 0.05 or agreement < 0.90 | **PASS** |
| **XC2-4** | per-line against global | agreement 0.9890, flips 0.0065 | reported, no verdict | — |

Scheme P: zero ← Hart NEG half A, scale ← Hart CEG half A. Scheme Q: zero ←
genes not expressed in that line, scale ← Hart CEG half B. Disjoint throughout,
so the result no longer rests on two anchorings that share a component — the
flaw in the session-11 design, where the zero shift was only **0.001** (CRISPR)
and **0.018** (DEMETER2) anchor-units.

**Correction of record (session 13 ruling 2).** Both screens are *already*
centred on non-essentials (per-line medians **+0.0023** and **−0.0061**). The
whole effect is dynamic range: separation **1.3799** against **0.5208**, ratio
**2.65×**. So the correction is **one scale factor per screen**, and making it
per-line changes 0.65 % of signs.

---

## Gate X-P — **FAIL**

The prior art named a mechanism no gate had tested: *"One drawback of generating
completely null phenotypes using CRISPR was that it reduced the dynamic range of
pan-dependencies"* (Krill-Burger et al. 2023, DOI 10.1186/s13059-023-03020-w).

| | Observed | Bar |
|---|---:|---:|
| XP-1 Spearman(contrast, CRISPR pan-dependency share) | **−0.5633** | reported |
| XP-1 R² on pan-dependency share alone | **0.4509** | reported |
| entry set that is CRISPR-pan-dependent | **771 / 2460 = 31.3 %** | reported |
| **XP-2 adjustment stability** | **0.2750** | **≥ 0.80** |
| XP-3 median contrast, pan-dependent vs rest | **+0.0085** vs **+0.6210**, p = 3.5e−46 | reported |
| XP-4 restricted scope, non-pan genes | **0.1162** | reported |

Pan-dependency here means calibrated CRISPR effect ≤ −0.5 in ≥ 90 % of usable
lines — **an approximation** of Krill-Burger's 90th-percentile-rank definition,
which needs a probability-of-dependency model this programme does not have.

### The direction is wrong for saturation, and that is the finding

Saturation predicts the *larger* contrast in pan-dependent genes. They carry
**+0.0085**; the large contrast sits in the genes that are *not* pan-dependent
(**+0.6210**). And XP-4 removes the escape route: restricting to non-pan genes
makes survival **worse** (0.1162), so unlike Gate X-R no subset rescues this.

`../16_entry_route/ENTRY_ROUTE.json` identifies the mechanism:

| Spearman of the contrast against | ρ |
|---|---:|
| share of admitting lines that were **CRISPR-only** | **−0.8955** |
| share that were **RNAi-only** | **+0.6551** |
| share that were **both screens** | −0.3306 |

| Dominant entry route | n | median contrast |
|---|---:|---:|
| **RNAi-only** | 913 | **+0.7732** |
| **CRISPR-only** | 273 | **−0.7815** |
| both screens | 499 | +0.4194 |
| mixed | 775 | −0.0220 |

**The entry rule admits a gene if either screen calls it a dependency, and the
contrast then measures the difference between those screens.** A gene admitted
on the RNAi side alone carries a large positive contrast because that is why it
was admitted. ρ = −0.90 is not a confounder; it is near-determination.
**Refusal 25.**

This is the circularity Gate X-prime was built to find, measured in the wrong
place: X′-1 asked whether *precision features* explain the contrast. The
circularity was never in the features.

## What this changes

- **Every verdict conditioned on the entry set** — X″, X, X-R, X-C, X-C2 — is a
  statement about **that set**, not about genes (session 14 ruling 2).
- **Unconditioned and intact**: the 2.65× dynamic-range difference, the
  split-half anchor check, and the 31 % sign cost. All measured on the Hart
  anchor sets across all 546 lines (session 14 ruling 3).
- **Successor named, not run**: **Gate X-E**, entry by *expression*, which is
  independent of both screens, with standard errors and line counts recomputed
  and the entry-route association required to collapse toward zero. It runs
  before any inventory text is written, and it may leave nothing.
- **S\* remains forbidden in every scope.** Gate X's paralogue failure is
  untouched.
