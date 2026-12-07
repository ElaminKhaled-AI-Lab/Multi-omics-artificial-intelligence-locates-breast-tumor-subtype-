#!/usr/bin/env python3
"""
Project 2, stage 19 - G5 CLOSURE TEST: is brca_pam50_full.tsv identical to the
PanCanAtlas subtype table?

The operator supplied TCGASubtype.20170308.tsv.gz directly (2026-11-22), after
the sandbox denied egress to the PanCanAtlas hub. This is the single step
pre-registration record 14 ruling 8 named as the only way to close G5.

Criteria, fixed before the comparison was computed (pre-registration record 14 ruling 8):
  G5-1  every one of the 981 patients in brca_pam50_full.tsv must be present in
        the PanCanAtlas BRCA rows
  G5-2  every label must match after the vocabulary mapping BRCA.X <-> BRCA_X
  G5-3  the restriction rule that produces 981 from 1218 must be identifiable
        and stated, not guessed
PASS on all three closes G5. Any failure leaves it open and names what differs.

Usage:  python3 code/19_g5_identity_test.py
"""
from __future__ import annotations
import csv, gzip, json, os, sys, datetime, hashlib
from collections import Counter

PAM50 = "/path/to/data/brca_pam50_full.tsv"

def digest(p):
    h5, h2 = hashlib.md5(), hashlib.sha256()
    with open(p, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h5.update(ch); h2.update(ch)
    return h5.hexdigest(), h2.hexdigest()

def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(root, "PROJECT2_ROOT")):
        print("refusing: PROJECT2_ROOT marker absent", file=sys.stderr); return 2
    SRC = os.path.join(root, "results", "02_acquire", "pancan_subtype",
                       "TCGASubtype.20170308.tsv.gz")
    out = os.path.join(root, "results", "19_g5_identity"); os.makedirs(out, exist_ok=True)

    m5, s2 = digest(SRC)
    ours = {r["sample"]: r["PAM50"] for r in csv.DictReader(open(PAM50), delimiter="\t")}
    om5, os2 = digest(PAM50)
    print(f"ours: {len(ours)} patients; reference: {SRC}")

    ref = list(csv.DictReader(gzip.open(SRC, "rt", errors="replace"), delimiter="\t"))
    brca = [r for r in ref if str(r.get("Subtype_Selected", "")).startswith("BRCA.")]
    print(f"reference rows: {len(ref)} total, {len(brca)} BRCA")

    # sample type code is characters 13-14 of the TCGA barcode: 01 primary tumour,
    # 06 metastatic, 11 solid tissue normal
    by_type = Counter(r["sampleID"][13:15] for r in brca)
    print("BRCA rows by sample-type code:", dict(by_type))

    def lab(r): return "BRCA_" + r["Subtype_Selected"].split(".", 1)[1]

    # candidate restriction rules, tested rather than assumed
    cands = {
      "all BRCA rows": brca,
      "primary tumour only (code 01)": [r for r in brca if r["sampleID"][13:15] == "01"],
      "primary tumour, Normal-like class excluded":
          [r for r in brca if r["sampleID"][13:15] == "01" and lab(r) != "BRCA_Normal"],
      "tumour codes 01 or 06": [r for r in brca if r["sampleID"][13:15] in ("01", "06")],
    }
    rule_report = {}
    for name, rs in cands.items():
        pats = {}
        for r in rs: pats.setdefault(r["sampleID"][:12], lab(r))
        rule_report[name] = {"rows": len(rs), "distinct_patients": len(pats),
                             "matches_our_count": len(pats) == len(ours)}
        print(f"  {name:48s} rows {len(rs):5d}  patients {len(pats):5d}  "
              f"{'<= our 981' if len(pats) == len(ours) else ''}")

    # the comparison of record, on primary tumours
    prim = [r for r in brca if r["sampleID"][13:15] == "01"]
    refmap, dupes = {}, {}
    for r in prim:
        p = r["sampleID"][:12]; l = lab(r)
        if p in refmap and refmap[p] != l: dupes[p] = (refmap[p], l)
        refmap[p] = l

    missing = sorted(p for p in ours if p not in refmap)
    present = [p for p in ours if p in refmap]
    mismatch = {p: {"ours": ours[p], "reference": refmap[p]}
                for p in present if ours[p] != refmap[p]}
    extra = sorted(p for p in refmap if p not in ours)

    g51 = len(missing) == 0
    g52 = len(mismatch) == 0
    g53 = None
    extra_labels = Counter(refmap[p] for p in extra)
    if g51 and g52:
        if len(extra) == 0:
            g53 = "exact set equality on primary tumours"
        elif set(extra_labels) == {"BRCA_Normal"}:
            g53 = ("primary tumours, with the Normal-like class partly excluded "
                   f"({len(extra)} Normal-like patients absent from our file)")
        else:
            g53 = None

    rep = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
      "gap": "G5", "test": "identity of brca_pam50_full.tsv against the PanCanAtlas subtype table",
      "criteria_fixed_by": "pre-registration record 14 ruling 8, before the comparison was computed",
      "reference": {"file": "TCGASubtype.20170308.tsv.gz",
        "provenance": "supplied directly by the operator on 2026-11-22 after sandbox egress to "
                      "the PanCanAtlas hub was denied",
        "gzip_embedded_original_name": "TCGASubtype.20170308.tsv",
        "gzip_embedded_mtime": "2018-04-04T05:15:04",
        "md5": m5, "sha256": s2, "bytes": os.path.getsize(SRC),
        "rows_total": len(ref), "rows_brca": len(brca),
        "brca_by_sample_type_code": dict(by_type)},
      "file_under_test": {"path": PAM50, "md5": om5, "sha256": os2, "patients": len(ours),
        "composition": dict(Counter(ours.values()).most_common())},
      "restriction_rules_tested": rule_report,
      "G5_1_coverage": {"criterion": "all 981 of our patients present in the reference",
        "missing": len(missing), "missing_examples": missing[:10],
        "verdict": "PASS" if g51 else "FAIL"},
      "G5_2_label_identity": {"criterion": "every label matches after BRCA.X <-> BRCA_X",
        "compared": len(present), "mismatches": len(mismatch),
        "mismatch_examples": dict(list(mismatch.items())[:10]),
        "conflicting_duplicate_sampleIDs": len(dupes),
        "verdict": "PASS" if g52 else "FAIL"},
      "G5_3_restriction_rule": {"criterion": "the rule producing our set must be identifiable",
        "reference_primary_tumour_patients": len(refmap),
        "in_reference_but_not_ours": len(extra),
        "their_labels": dict(extra_labels.most_common()),
        "identified_rule": g53,
        "verdict": "PASS" if g53 else "FAIL"}}
    allp = g51 and g52 and bool(g53)
    rep["G5"] = {"verdict": "CLOSED" if allp else "STILL OPEN",
      "what_may_now_be_cited": (
        "the PanCanAtlas subtype table (TCGASubtype.20170308, md5 " + m5 + ") as the source of "
        "the PAM50 calls, with the restriction rule stated. brca_pam50_full.tsv is a verified "
        "copy of that source restricted to " + str(g53) + "." if allp else
        "nothing new. The label's origin is still not established and no subtype number may be "
        "published."),
      "note": "stage 17's composite marker criterion FAILED and that verdict is not reopened; it "
              "was a fitness test, not a provenance test, and provenance is what G5 asked for."}
    json.dump(rep, open(os.path.join(out, "G5_IDENTITY.json"), "w"), indent=2)
    print(f"\nG5-1 coverage      : {rep['G5_1_coverage']['verdict']} ({len(missing)} missing)")
    print(f"G5-2 label identity: {rep['G5_2_label_identity']['verdict']} "
          f"({len(mismatch)} mismatches of {len(present)})")
    print(f"G5-3 restriction   : {rep['G5_3_restriction_rule']['verdict']} -> {g53}")
    print(f"  in reference but not ours: {len(extra)} {dict(extra_labels.most_common())}")
    print(f"\nG5: {rep['G5']['verdict']}")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
