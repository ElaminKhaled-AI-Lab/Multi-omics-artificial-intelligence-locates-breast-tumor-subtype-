#!/usr/bin/env python3
"""
Project 2, stage 17b - G5, POST-FAILURE DIAGNOSTIC.

Stage 17's composite criterion FAILED (8 of 9 marker directions held, KRT14 did
not: medians 6.176 LumA vs 6.261 Basal, correct direction, p = 0.011 against a
0.01 bar). That verdict STANDS and is not reopened.

The composite was ill-specified, for a reason now familiar in this programme: it
was a conjunction of nine tests of unequal discriminative power with no
multiplicity accounting, so one failure was likely even for a perfect label
file. Session 13's Refusal 23 would have caught it.

This file is NOT a repair. It is the single omnibus statistic that protects what
Gate C actually needs protection from - a wrong, stale or row-shuffled label
file - together with the null that such a file would produce. It is specified
AFTER seeing the failure and is therefore reported as a DIAGNOSTIC, never as a
gate pass. G5 stays open and blocking for published numbers either way, because
nothing here touches provenance.
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import balanced_accuracy_score

XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")
PAM50 = "/path/to/data/brca_pam50_full.tsv"
MARKERS = ["ESR1", "PGR", "ERBB2", "FOXC1", "MKI67", "KRT5", "KRT14", "MYBL2"]
N_PERM = 500
SEED = 20261122

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = os.path.join(root, "results", "17_g5_label")
    lab = {r["sample"]: r["PAM50"] for r in csv.DictReader(open(PAM50), delimiter="\t")}
    sym2ens = {}
    with open(os.path.join(XENA, "gencode.v36.annotation.gtf.gene.probemap")) as fh:
        next(fh)
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1] in MARKERS: sym2ens.setdefault(p[1], []).append(p[0])
    ens2sym = {e: s for s, es in sym2ens.items() for e in es}
    with gzip.open(os.path.join(XENA, "TCGA-BRCA.star_tpm.tsv.gz"), "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        rows = {}
        for ln in fh:
            gid, _, rest = ln.partition("\t")
            s = ens2sym.get(gid.strip())
            if s is None: continue
            v = rest.rstrip("\n").split("\t")
            rows[s] = np.array([np.nan if x in ("", "NA") else float(x) for x in v])
            if len(rows) == len(sym2ens): break
    pat, keepi = [], []
    for i, c in enumerate(cols):
        if len(c) >= 15 and c[13:15] == "01" and c[:12] in lab:
            pat.append(c[:12]); keepi.append(i)
    keepi = np.array(keepi)
    y = np.array([lab[p] for p in pat])
    X = np.column_stack([rows[m][keepi] for m in MARKERS])
    good = ~np.isnan(X).any(axis=1)
    X, y = X[good], y[good]
    print(f"omnibus set: {X.shape[0]} patients x {X.shape[1]} markers, {len(set(y))} classes")

    def cv_bacc(Xs, ys, seed):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        pred = np.empty(len(ys), dtype=object)
        for tr, te in skf.split(Xs, ys):
            m = make_pipeline(StandardScaler(),
                              LogisticRegression(max_iter=5000))
            m.fit(Xs[tr], ys[tr]); pred[te] = m.predict(Xs[te])
        return float(balanced_accuracy_score(ys, pred))

    obs = cv_bacc(X, y, SEED)
    rng = np.random.default_rng(SEED)
    null = np.array([cv_bacc(X, rng.permutation(y), SEED) for _ in range(N_PERM)])
    p = float((null >= obs).mean())
    chance = 1.0 / len(set(y))
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "status": "POST-FAILURE DIAGNOSTIC. Stage 17's composite FAIL stands. This is not a gate.",
      "statistic": "5-fold cross-validated balanced accuracy of a multinomial logistic model "
                   "predicting the PAM50 label from 8 marker genes",
      "n_patients": int(X.shape[0]), "n_classes": int(len(set(y))),
      "chance_balanced_accuracy": round(chance, 4),
      "observed": round(obs, 4),
      "label_permutation_null": {"n_permutations": N_PERM,
        "mean": round(float(null.mean()), 4), "sd": round(float(null.std()), 4),
        "p95": round(float(np.percentile(null, 95)), 4), "max": round(float(null.max()), 4)},
      "p_value": p,
      "null_destroys_what_it_should": ("the permutation breaks the patient-to-label "
        "correspondence, which is exactly the corruption a wrong or row-shuffled label file "
        "would introduce. A shuffled file scores at the null by construction."),
      "reading": ("the label carries marker information far beyond what a shuffled file could, "
                  "so the catastrophic failure mode is excluded" if p < 0.01 else
                  "the label is not distinguishable from a shuffled file and must not be used"),
      "what_it_still_does_not_establish": (
        "which PAM50 implementation produced these calls, and whether this file is identical to "
        "the source it is attributed to. G5 REMAINS OPEN AND BLOCKING for any published subtype "
        "number.")}
    json.dump(rep, open(os.path.join(out, "G5_OMNIBUS_DIAGNOSTIC.json"), "w"), indent=2)
    print(f"observed balanced accuracy {obs:.4f} vs chance {chance:.4f}")
    print(f"permutation null mean {null.mean():.4f} (sd {null.std():.4f}), max {null.max():.4f}")
    print(f"p = {p:.4g}")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
