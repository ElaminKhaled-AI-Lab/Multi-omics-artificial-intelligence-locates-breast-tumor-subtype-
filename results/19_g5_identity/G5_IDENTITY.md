# G5 — closure test: is `brca_pam50_full.tsv` the PanCanAtlas subtype table?

Run 2026-11-22. Criteria fixed by **pre-registration record 14 ruling 8**, before the
comparison was computed. The operator supplied the reference file directly after
sandbox egress to the PanCanAtlas hub was denied.

## The reference is genuine

| | |
|---|---|
| gzip-embedded original name | `TCGASubtype.20170308.tsv` |
| gzip-embedded mtime | 2018-04-04T05:15:04 |
| md5 | `b1d07433e6009878ef2d3a14526535cb` |
| sha256 | `fa8f77e8b1075805befb6b39c0196b66c588c97fcb057d8ab1a2e321c6041975` |
| rows | 7,734 pan-cancer; **1,218 BRCA** |
| BRCA by sample-type code | **01 primary 1,097**; 11 normal 114; 06 metastatic 7 |

Its vocabulary is `Subtype_mRNA = LumA` and `Subtype_Selected = BRCA.LumA`. Our
file reads `BRCA_LumA`, so it passed through a transformation — itself evidence
that it is a derived copy rather than the source.

## Result

| | Criterion | Observed | Verdict |
|---|---|---|---|
| **G5-1** | all 981 of our patients present | **0 missing** | **PASS** |
| **G5-2** | every label matches after `BRCA.X` ↔ `BRCA_X` | **0 mismatches of 981**, 0 conflicting duplicate sampleIDs | **PASS** |
| **G5-3** | the rule producing 981 from 1,097 is identifiable | not identified | **FAIL** |

**G5-2 answers the question G5 asked.** Nine hundred and eighty-one of nine
hundred and eighty-one, exact. The label values are PanCanAtlas PAM50 calls,
verified against a digest, and **citable** — citing the PanCanAtlas table with
the rule *"BRCA primary tumours, sample-type code 01"*, never our file.

## What G5-3 found: an unreproducible subset

**116 of the 1,097** reference primary tumours are absent from our file. No
dataset on disk reproduces the restriction:

| candidate set on disk | n | covers our 981 | dropped patients it also holds |
|---|---:|---:|---:|
| Xena GDC star_tpm, primary tumours | 1,095 | **981 / 981** | **114** |
| Xena GDC miRNA | 1,078 | 965 | 111 |
| Xena GDC survival, primary tumours | 1,076 | 961 | 113 |
| Xena GDC RPPA | 881 | 793 | 86 |
| Xena GDC methylation27 | 314 | 292 | 22 |

Every candidate that covers our set also holds most of the dropped patients, so
none of them is the rule.

The drop is **not subtype-selective**:

| class | reference primary | share | ours | share | dropped |
|---|---:|---:|---:|---:|---:|
| Basal | 192 | 0.175 | 171 | 0.174 | 21 |
| Her2 | 82 | 0.075 | 78 | 0.080 | 4 |
| LumA | 566 | 0.516 | 499 | 0.509 | 67 |
| LumB | 217 | 0.198 | 197 | 0.201 | 20 |
| Normal | 40 | 0.036 | 36 | 0.037 | 4 |

χ² = **4.2325**, p = **0.3755**. But *not selective on subtype* is not *not
selective*, and selectivity cannot be tested on a variable nobody thought of.

## Resolved by replacement, not explanation

`brca_pam50_full.tsv` is **deprecated as a label source**. `config/paths.json`
now points at the verified reference, with the old key kept as
`pam50_full_DEPRECATED` and the reason beside it. On the harmonised cohort:

| | via `brca_pam50_full.tsv` | via the verified source |
|---|---:|---:|
| patients labelled | 509 (19 `NO_CALL`) | **528 (0 `NO_CALL`)** |
| **label conflicts** | — | **0** |
| basal-like | 86 | **88** |

All 19 differences are `NO_CALL` gaining a call. **No label changes.** The 19
unlabelled patients were exactly casualties of the undocumented drop.

**Refusal 26** follows: no derived copy of an external annotation may serve as a
label source when the authoritative source can be obtained.

Stage 17's nine-marker composite FAIL is **not reopened** — it tested fitness,
and G5 asked about provenance, which G5-2 answers.

**Consequence:** Gate C's E1 is re-run on the corrected label at
`../20_gate_c_amended/`, criteria unchanged. E2 does not use PAM50 and its NO
VERDICT stands.
