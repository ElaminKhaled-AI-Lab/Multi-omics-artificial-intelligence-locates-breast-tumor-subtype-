#!/usr/bin/env python3
"""
Project 2, stage 19b - G5-3: identify the rule that takes the PanCanAtlas BRCA
primary-tumour set (1,097 patients) down to brca_pam50_full.tsv (981).

G5-1 and G5-2 PASSED: all 981 are present and all 981 labels match exactly. So
the label VALUES are provenance-verified. What is unexplained is which 116
patients were dropped. Tested against the data actually on disk rather than
guessed.
"""
from __future__ import annotations
import csv, gzip, json, os, sys
from collections import Counter

XENA = ("/path/to/data/"
        "xenabrowser_UCS_cohort: GDC TCGA Breast Cancer (BRCA)")
PAM50 = "/path/to/data/brca_pam50_full.tsv"

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = os.path.join(root, "results", "19_g5_identity")
    SRC = os.path.join(root, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    ours = {r["sample"]: r["PAM50"] for r in csv.DictReader(open(PAM50), delimiter="\t")}
    ref = {}
    for r in csv.DictReader(gzip.open(SRC, "rt", errors="replace"), delimiter="\t"):
        s = r.get("Subtype_Selected", "")
        if s.startswith("BRCA.") and r["sampleID"][13:15] == "01":
            ref[r["sampleID"][:12]] = "BRCA_" + s.split(".", 1)[1]
    dropped = sorted(set(ref) - set(ours))
    print(f"reference primary-tumour patients {len(ref)}; ours {len(ours)}; dropped {len(dropped)}")

    def tsv_gz_patients(path, primary_only=True):
        with gzip.open(path, "rt", errors="replace") as fh:
            cols = fh.readline().rstrip("\n").split("\t")[1:]
        ps = set()
        for c in cols:
            c = c.strip()
            if len(c) >= 15 and (not primary_only or c[13:15] == "01"): ps.add(c[:12])
            elif len(c) == 12 and not primary_only: ps.add(c)
        return ps

    cands = {}
    try:
        cands["Xena GDC star_tpm, primary tumours"] = tsv_gz_patients(
            os.path.join(XENA, "TCGA-BRCA.star_tpm.tsv.gz"))
    except Exception as e: print("star_tpm:", e)
    try:
        sv = set()
        with gzip.open(os.path.join(XENA, "TCGA-BRCA.survival.tsv.gz"), "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["sample"][13:15] == "01": sv.add(r["_PATIENT"])
        cands["Xena GDC survival, primary tumours"] = sv
    except Exception as e: print("survival:", e)
    try:
        cands["Xena GDC methylation27"] = tsv_gz_patients(
            os.path.join(XENA, "TCGA-BRCA.methylation27.tsv.gz"))
    except Exception as e: print("meth27:", e)
    try:
        cands["Xena GDC mirna"] = tsv_gz_patients(os.path.join(XENA, "TCGA-BRCA.mirna.tsv.gz"))
    except Exception as e: print("mirna:", e)
    try:
        cands["Xena GDC protein (RPPA)"] = tsv_gz_patients(
            os.path.join(XENA, "TCGA-BRCA.protein.tsv.gz"))
    except Exception as e: print("protein:", e)
    try:
        cands["Xena GDC somatic mutation wxs"] = tsv_gz_patients(
            os.path.join(XENA, "TCGA-BRCA.somaticmutation_wxs.tsv.gz"), primary_only=False)
    except Exception as e: print("mutation:", e)

    ourset = set(ours); res = {}
    print("\ncandidate restriction sets:")
    for nm, s in cands.items():
        inter = ourset & s
        res[nm] = {"set_size": len(s),
          "equals_our_set": s & set(ref) == ourset,
          "our_patients_covered": len(inter),
          "our_patients_not_in_it": len(ourset - s),
          "dropped_patients_that_ARE_in_it": len(set(dropped) & s)}
        print(f"  {nm:40s} n={len(s):5d}  covers {len(inter):4d}/981  "
              f"ours missing {len(ourset - s):4d}  dropped-but-present {len(set(dropped) & s):4d}"
              f"{'   <== EXACT MATCH' if res[nm]['equals_our_set'] else ''}")

    # is the drop selective on subtype?
    ourc = Counter(ours.values()); refc = Counter(ref.values())
    dropc = Counter(ref[p] for p in dropped)
    comp = {k: {"reference_primary": refc[k], "ours": ourc.get(k, 0), "dropped": dropc.get(k, 0),
                "reference_share": round(refc[k] / len(ref), 4),
                "our_share": round(ourc.get(k, 0) / len(ours), 4)}
            for k in sorted(refc)}
    print("\ncomposition, reference primary tumours vs ours:")
    for k, v in comp.items():
        print(f"  {k:12s} ref {v['reference_primary']:4d} ({v['reference_share']:.3f})  "
              f"ours {v['ours']:4d} ({v['our_share']:.3f})  dropped {v['dropped']:3d}")
    try:
        from scipy import stats
        tab = [[ourc.get(k, 0) for k in sorted(refc)], [dropc.get(k, 0) for k in sorted(refc)]]
        chi = stats.chi2_contingency(tab)
        sel = {"chi2": round(float(chi.statistic), 4), "p": float(chi.pvalue),
               "reading": "p > 0.05 means the 116 dropped patients are not selected on subtype"}
    except Exception as e:
        sel = {"error": str(e)}
    print("\nis the drop subtype-selective?", json.dumps(sel))

    rep = {"G5_1": "PASS (0 of 981 missing)", "G5_2": "PASS (0 of 981 labels differ)",
      "G5_3_question": "which rule drops 116 of the 1,097 reference primary tumours?",
      "dropped_n": len(dropped), "dropped_examples": dropped[:10],
      "candidate_sets_on_disk": res, "composition": comp,
      "drop_is_subtype_selective": sel}
    json.dump(rep, open(os.path.join(out, "G5_RESTRICTION_SEARCH.json"), "w"), indent=2)
    print("\nwritten:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
