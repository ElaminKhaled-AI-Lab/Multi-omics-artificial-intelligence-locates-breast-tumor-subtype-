# A note on C55-3's power, added beside the artifact rather than edited into it

`PERMUTATION_EFFICACY.json` is immutable and is not edited. This note records something
its verdict field states without naming: **C55-3 could not have discriminated its two
anchors, and that was knowable before it ran.**

C55-3 asks whether an added block's internal covariance structure, misaligned to the label,
can cost accuracy on its own. It was adjudicated by whether the shared-permutation arm sits
nearer the six-layer concatenation (**0.8428**) or nearer the per-column permuted arm
(**0.8295**). Those two anchors are **0.0133 apart**. The declared yardstick is twice the
transcriptome arm's draw-to-draw spread, **0.0200**.

**0.0133 < 0.0200.** The anchors are closer together than the resolution of the instrument
used to tell them apart, so *every* possible value of the arm lying between them — and a
range beyond them on each side — returns "within twice the spread of both". The arm returned
**0.8352**, which is 0.0076 from the concatenation and 0.0057 from the permuted arm, and the
verdict is `indistinguishable_both_anchors_within_the_yardstick`.

That verdict is correct and it is also the only discriminating verdict the design could
not have avoided. **This is refusal 23's pattern again** — a criterion that could return only
one answer — and it is recorded here as such rather than left for a reader to notice. It is
the second instance in this group of stages, after C54-3, and the count matters because this
programme has now met it eight times.

**What C55-3 does establish, which is not nothing.** Its internal mean absolute off-diagonal
correlation is **0.0634**, identical to the raw block's **0.0634**, against the per-column
permuted block's **0.0302**. That confirms by measurement that a shared row permutation
preserves a block's covariance matrix exactly while an independent per-column permutation
does not — which is the property the peer note asserted of stage 55's construction and which
stage 55's construction does not have. The accuracy comparison is uninformative; the
structural measurement is not.

**What would give C55-3 power**, recorded as an unrun design rather than run as a third
amendment: a yardstick narrower than 0.0133, which means either a resampling scheme with a
smaller draw-to-draw spread than the 0.0100 measured over protocol A's twenty partitions, or
a paired design that compares the shared-permutation arm against the per-column permuted arm
**draw by draw on identical partitions**, where the relevant spread is the spread of the
paired difference rather than of either arm. The paired form is the cheaper of the two and is
the one to run if the question is ever load-bearing. It is not load-bearing now: nothing in
stage 55's verdict, stage 56's verdict or the pre-registration record's rulings depends on it.
