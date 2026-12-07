# Why CAD and COX11 returned a residual span of exactly 0.000

Checked: 2026-11-21. Required by `GATE_D_FINAL.md`, which recorded that these two
genes must be diagnosed before either is used.

## The two candidate explanations

`GATE_D_FINAL.md` named them: a **symbol mismatch** between the sgRNA library's
target annotation and the 10X feature annotation, or a **detection floor** in the
assay. These have opposite consequences. A mismatch is a bug in our code and the
genes are recoverable. A floor is a property of the measurement and the genes are
not labellable by this assay at this depth, which is a limitation to report.

## Test 1 - symbol mismatch: ruled out

Both symbols are present exactly once in `GSE132080_10X_genes.tsv.gz`:

| Symbol | Ensembl ID | Row in matrix |
|---|---|---:|
| CAD | ENSG00000084774 | 3436 |
| COX11 | ENSG00000166260 | 28071 |

The join found them. The lookup was not the problem.

## Test 2 - detection: this is the answer

Single pass over all 112,125,300 non-zero entries of the 33,694 x 23,633 matrix,
counting cells with any UMI and total UMI, for the two failed genes and the two
best-behaved genes as reference:

| Gene | Cells with any UMI | of 23,633 | Total UMI | Mean UMI per cell |
|---|---:|---:|---:|---:|
| CAD | 11,884 | 50.3 % | 17,692 | 0.75 |
| COX11 | 16,173 | 68.4 % | 30,851 | 1.31 |
| RPL9 | 23,631 | 99.99 % | 2,856,016 | 120.8 |
| RPS14 | 23,633 | 100 % | 5,317,443 | 225.0 |

CAD is detected in barely half the cells and COX11 in two thirds, at under 1.5
UMI per cell. RPL9 and RPS14 are detected in essentially every cell at two to
three orders of magnitude more counts.

## The mechanism, stated precisely

The estimator in `code/05_perturbseq_axis.py:139,154` is a **median of per-cell
CPM**, taken within each sgRNA's cells and within the 2,110 non-targeting control
cells. For a gene detected in 50.3 % of cells, the median per-cell count is 0 or
1 and the control denominator collapses to zero, so the ratio is undefined and
was recorded as 0.000 for every sgRNA. The span is then 0.000 by arithmetic, in
exactly the way the pilot's S\* was 0.500 by arithmetic.

**So the exclusion of CAD and COX11 is a property of the estimator, not of the
biology.** A pseudobulk estimator - total target UMI over total cell UMI, summed
across each sgRNA's cells rather than taken per cell - would not collapse:
17,692 UMI pooled over 11,884 cells is a usable quantity even though the per-cell
median is not.

## The trap this creates, and the refusal

The pre-registered D3 bar was **10 usable genes**. The median estimator returned
**8**. Exactly **two** genes were excluded by the estimator artifact described
above. Switching to a pseudobulk estimator could therefore move the count to
precisely the threshold and convert a recorded FAIL into a PASS.

That inference is not available to this project. The sequence - set a bar, miss
it by two, find two genes excluded on a technicality, change the technicality -
is indistinguishable from fitting the method to the criterion, whatever the
merits of the estimator considered on its own.

Therefore:

1. The **median-estimator result stands as the D3 verdict**: 8 usable genes,
   **FAIL** against a bar of 10. This verdict is not reopened by anything below.
2. A pseudobulk re-estimation may be run only as a **declared sensitivity
   analysis**, applied uniformly to all 25 genes, reported alongside the primary
   result, and **never** as a re-run of the gate.
3. If that sensitivity analysis yields 10 or more usable genes, that number is
   reported as a sensitivity result and is explicitly **not** a pass of Gate D3.

Recorded so that a later reader can see the estimator was interrogated after the
verdict and the verdict was not altered by what the interrogation found.
