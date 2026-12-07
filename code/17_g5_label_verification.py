#!/usr/bin/env python3
"""
Project 2, stage 17 - G5: verify the PAM50 label file is fit for purpose.

`brca_pam50_full.tsv` has no download record. Its label vocabulary
(BRCA_LumA, BRCA_LumB, BRCA_Basal, BRCA_Her2, BRCA_Normal) and its composition
(981 patients: 499/197/171/78/36) are characteristic of the UCSC Xena
PanCanAtlas subtype table, but ATTRIBUTION IS NOT PROVENANCE and this file is
not what we can cite.

What we CAN do locally is test the failure mode that would actually wreck a
gate: a wrong, stale or row-shuffled file. PAM50 classes have known marker
behaviour, so if the labels carry no marker signal, the file is unusable
whatever its origin; if they do, the file is fit for purpose and the
PROVENANCE gap remains open as a citation problem, not a data problem.

Pre-stated expectations, from the PAM50 construction itself - these are
textbook directions, not a trained model:
  Basal : LOW ESR1, LOW PGR, HIGH FOXC1, HIGH KRT5/KRT14, HIGH MKI67
  LumA  : HIGH ESR1, LOW MKI67
  LumB  : HIGH ESR1, HIGHER MKI67/MYBL2 than LumA
  Her2  : HIGH ERBB2
PASS requires every one of these directions to hold. Any failure means the
label file does not describe these patients.

Reads only. Writes only inside Project_2.
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
import numpy as np
from scipy import stats

XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")
PAM50 = "/path/to/data/brca_pam50_full.tsv"
MARKERS = ["ESR1", "PGR", "ERBB2", "FOXC1", "MKI67", "KRT5", "KRT14", "MYBL2"]

def md5(p, cap=None):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        n = 0
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch); n += len(ch)
            if cap and n >= cap: break
    return h.hexdigest()

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    out = os.path.join(root, "results", "17_g5_label"); os.makedirs(out, exist_ok=True)

    lab = {r["sample"]: r["PAM50"] for r in csv.DictReader(open(PAM50), delimiter="\t")}
    print(f"labels: {len(lab)} patients")

    # gene symbol -> Ensembl id, from the probemap shipped with the cohort
    sym2ens = {}
    with open(os.path.join(XENA, "gencode.v36.annotation.gtf.gene.probemap")) as fh:
        next(fh)
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1] in MARKERS:
                sym2ens.setdefault(p[1], []).append(p[0])
    ens2sym = {e: s for s, es in sym2ens.items() for e in es}
    print(f"marker probes located: {len(ens2sym)} for {len(sym2ens)} symbols")
    missing = [m for m in MARKERS if m not in sym2ens]
    if missing:
        print("markers absent from probemap:", missing)

    # one streaming pass over the expression matrix, keeping marker rows only
    tpm_path = os.path.join(XENA, "TCGA-BRCA.star_tpm.tsv.gz")
    with gzip.open(tpm_path, "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        rows = {}
        for ln in fh:
            gid, _, rest = ln.partition("\t")
            s = ens2sym.get(gid.strip())
            if s is None: continue
            v = rest.rstrip("\n").split("\t")
            rows[s] = np.array([np.nan if x in ("", "NA") else float(x) for x in v])
            if len(rows) == len(sym2ens): break
    print(f"expression: {len(cols)} samples, {len(rows)} marker rows read")

    # primary tumour samples only, mapped to patient
    pat, keepi = [], []
    for i, c in enumerate(cols):
        if len(c) >= 15 and c[13:15] == "01":
            p = c[:12]
            if p in lab:
                pat.append(p); keepi.append(i)
    keepi = np.array(keepi)
    grp = np.array([lab[p] for p in pat])
    print(f"matched primary tumours with a label: {len(pat)}")
    from collections import Counter
    print("  composition:", dict(Counter(grp).most_common()))

    E = {s: rows[s][keepi] for s in rows}
    def med(s, g): return float(np.nanmedian(E[s][grp == g]))

    checks = []
    def chk(name, stat, lo_g, hi_g, marker):
        a = E[marker][grp == hi_g]; b = E[marker][grp == lo_g]
        u = stats.mannwhitneyu(a, b, alternative="greater", nan_policy="omit")
        checks.append({"check": name, "marker": marker,
            "higher_in": hi_g, "lower_in": lo_g,
            "median_higher": round(float(np.nanmedian(a)), 3),
            "median_lower": round(float(np.nanmedian(b)), 3),
            "one_sided_p": float(u.pvalue),
            "verdict": "PASS" if (np.nanmedian(a) > np.nanmedian(b) and u.pvalue < 0.01) else "FAIL"})

    chk("Basal is ESR1-low", None, "BRCA_Basal", "BRCA_LumA", "ESR1")
    chk("Basal is PGR-low", None, "BRCA_Basal", "BRCA_LumA", "PGR")
    chk("Basal is FOXC1-high", None, "BRCA_LumA", "BRCA_Basal", "FOXC1")
    chk("Basal is KRT5-high", None, "BRCA_LumA", "BRCA_Basal", "KRT5")
    chk("Basal is KRT14-high", None, "BRCA_LumA", "BRCA_Basal", "KRT14")
    chk("Basal is proliferative", None, "BRCA_LumA", "BRCA_Basal", "MKI67")
    chk("Her2 class is ERBB2-high", None, "BRCA_LumA", "BRCA_Her2", "ERBB2")
    chk("LumB is more proliferative than LumA", None, "BRCA_LumA", "BRCA_LumB", "MKI67")
    chk("LumB is MYBL2-higher than LumA", None, "BRCA_LumA", "BRCA_LumB", "MYBL2")

    allpass = all(c["verdict"] == "PASS" for c in checks)
    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "gap": "G5", "file_under_test": PAM50,
      "file_md5": md5(PAM50), "file_bytes": os.path.getsize(PAM50),
      "file_mtime": datetime.datetime.fromtimestamp(os.path.getmtime(PAM50)).isoformat(timespec="seconds"),
      "expression_source": {"path": tpm_path, "bytes": os.path.getsize(tpm_path),
        "md5_first_64MB": md5(tpm_path, cap=64 << 20),
        "note": "digest of the first 64 MB only; the file is 342 MB and was not acquired by this "
                "programme. This records WHAT WE READ, not a verified acquisition."},
      "attribution_not_provenance": {
        "inferred_source": "UCSC Xena PanCanAtlas subtype table (TCGASubtype.20170308), on the "
          "basis of the BRCA_* label vocabulary and the 981-patient composition "
          "(LumA 499, LumB 197, Basal 171, Her2 78, Normal 36)",
        "evidence_grade": "CIRCUMSTANTIAL. No URL, no download record, no checksum from "
          "acquisition time. The sibling Xena GDC cohort directory contains no subtype column "
          "(85 clinical columns checked, none matching pam50/subtype/mrna), so this file did NOT "
          "come from the clinical matrix on disk.",
        "what_would_close_it": "download TCGASubtype.20170308.tsv.gz from the PanCanAtlas hub and "
          "test for exact identity on all 981 calls. BLOCKED: network egress to the hub was "
          "denied in this session and needs the operator's permission."},
      "fitness_checks": checks,
      "n_patients_tested": len(pat),
      "verdict": "FIT FOR PURPOSE" if allpass else "UNUSABLE",
      "what_this_licenses": (
        "a gate may be run against this label, because the label demonstrably describes these "
        "patients' expression. It does NOT license a published subtype number citing this file: "
        "that still needs the identity test above. Any manuscript must cite the source we verify, "
        "never this file." if allpass else
        "nothing. The label does not describe these patients and every subtype statement in the "
        "programme must be withdrawn."),
      "limitation_stated": (
        "these checks confirm the labels are a real PAM50-like call on these patients. They "
        "CANNOT distinguish one PAM50 implementation from another, so they do not establish which "
        "classifier produced the calls.")}
    json.dump(rep, open(os.path.join(out, "G5_LABEL_VERIFICATION.json"), "w"), indent=2)
    print()
    for c in checks:
        print(f"  {c['verdict']:4s} {c['check']:42s} {c['marker']:6s} "
              f"{c['median_lower']:8.3f} -> {c['median_higher']:8.3f}  p={c['one_sided_p']:.2e}")
    print(f"\nG5 label verification: {rep['verdict']}")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
