# Stage 36 - per-fold subtype discrimination

Generated 2026-11-26T13:54:37. Label: verified PanCanAtlas, 88 basal-like of 528.

Reproduction gate: **every one of the 9 arms** reproduces stage 20's pooled AUROC to four decimals.

| Arm | Pooled (stage 20) | Folds scored | Min | Max | Spread | Mean of folds | Pooled - mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| Clinical Metadata Only (Purity, Ploidy) | 0.5482 | 5 | 0.4242 | 0.6212 | 0.197 | 0.5523 | -0.0041 |
| expression | 0.9971 | 5 | 0.9918 | 1.0 | 0.0082 | 0.9977 | -0.0006 |
| methylation | 0.9942 | 5 | 0.9841 | 1.0 | 0.0159 | 0.9954 | -0.0012 |
| cnv | 0.8780 | 5 | 0.8285 | 0.948 | 0.1195 | 0.8861 | -0.0081 |
| mutation | 0.8501 | 5 | 0.8172 | 0.9165 | 0.0993 | 0.8555 | -0.0054 |
| mirna | 0.9874 | 5 | 0.9651 | 1.0 | 0.0349 | 0.9898 | -0.0024 |
| rppa | 0.9882 | 5 | 0.9841 | 1.0 | 0.0159 | 0.9924 | -0.0042 |
| All Six, Penalized Linear | 0.9967 | 5 | 0.9941 | 1.0 | 0.0059 | 0.9976 | -0.0009 |
| All Six, Gradient Boosting | 0.9887 | 5 | 0.9691 | 1.0 | 0.0309 | 0.9932 | -0.0045 |

> A rank statistic does not decompose over a partition. The pooled AUROC scores one ranking over all evaluable patients; each per-fold AUROC scores a ranking within one held-out site. The field pooled_minus_mean_of_folds is reported so the gap is visible rather than assumed away, and a figure built from this must draw the pooled value as its own mark, labelled as the reported statistic, never as the centre of the per-fold points.

> B0, concatenate-impute-2-means, clusters all 528 patients at once. It has no training fold and no held-out fold, so it has no per-fold value. Nine arms are scored here, not ten.

> Five values per arm. A density curve estimated from five points is decoration and a box plot on five is barely better; the house standard plots every point below about twenty per group. The panel should be a per-fold scatter with the pooled mark, not a raincloud.
