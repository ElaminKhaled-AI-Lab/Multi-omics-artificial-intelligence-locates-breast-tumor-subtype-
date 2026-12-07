#!/usr/bin/env python3
"""
Project 2, stage 01 - HARMONISATION (module M2, Phase 1).

Freezes the analysis cohort, annotates batch, attaches measured tumour purity,
and - before any preprocessing statistic is computed - writes the
cross-validation splits to disk. Then builds the two layers Project 1 never
used (microRNA and RPPA protein) and records index maps into Project 1's
existing matrices rather than copying 1.9 GB of data.

Gate L (leakage) is enforced structurally, not by discipline: the splits file is
written before any matrix is touched, and this module computes no scaling,
centring, imputation or feature-selection statistic of any kind. Those belong
inside a training fold, which is a later stage's problem.

Order of operations is load-bearing:
    1  resolve paths, assert the root marker
    2  derive per-layer patient sets from source headers
    3  freeze the cohort
    4  annotate batch and purity
    5  WRITE SPLITS                      <- nothing numeric happens before this
    6  build miRNA and RPPA matrices
    7  record index maps into Project 1
    8  write the Gate L verdict

Outputs, all under results/01_harmonise/:
    cohort_definition.json      frozen membership, with a digest
    sample_annotation.tsv       patient, TSS, purity, ploidy, PAM50
    splits_primary.tsv          grouped by tissue source site
    splits_secondary.tsv        stratified random, a diagnostic only
    mirna_tumor.npy/.rows/.cols
    protein_rppa_tumor.npy/.rows/.cols
    project1_index_map.json     cohort -> column indices in Project 1 matrices
    HARMONISE.md                the readable report, including what was dropped
    GATE_L_VERDICT.json

Usage:  python3 code/01_harmonise.py [--config config/paths.json] [--folds 5]
"""
from __future__ import annotations
import argparse, csv, gzip, hashlib, json, os, statistics, sys, datetime
from collections import Counter, defaultdict

try:
    import numpy as np
except ImportError:
    sys.exit("numpy is required for stage 01")

SEED_PRIMARY = 20261121
SEED_SECONDARY = 20261122

# ---------------------------------------------------------------- helpers

def opener(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")

def patient_of(sample: str) -> str:
    return sample[:12]

def tss_of(patient: str) -> str:
    """Tissue source site: barcode field 2. The only batch proxy available."""
    parts = patient.split("-")
    return parts[1] if len(parts) > 1 else "??"

def is_primary(sample: str) -> bool:
    return len(sample) >= 15 and sample[13:15] == "01"

def header_samples(path: str) -> list[str]:
    with opener(path) as f:
        return [s for s in f.readline().rstrip("\n").split("\t")[1:] if s]

def firstcol_samples(path: str) -> list[str]:
    out = set()
    with opener(path) as f:
        f.readline()
        for line in f:
            out.add(line.split("\t", 1)[0])
    return sorted(out)

def digest_list(items) -> str:
    h = hashlib.sha256()
    for i in items:
        h.update(i.encode() + b"\n")
    return h.hexdigest()[:16]

def read_absolute_purity(path: str) -> tuple[dict, dict]:
    """patient -> median ABSOLUTE purity / ploidy across that patient's aliquots."""
    pur, plo = defaultdict(list), defaultdict(list)
    if not os.path.exists(path):
        return {}, {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        low = [c.strip().lower() for c in head]
        s_i = next((i for i, c in enumerate(low) if c in ("sample", "array")), None)
        p_i = low.index("purity") if "purity" in low else None
        l_i = low.index("ploidy") if "ploidy" in low else None
        if s_i is None or p_i is None:
            return {}, {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(s_i, p_i):
                continue
            p = patient_of(f[s_i])
            try:
                pur[p].append(float(f[p_i]))
            except ValueError:
                pass
            if l_i is not None and len(f) > l_i:
                try:
                    plo[p].append(float(f[l_i]))
                except ValueError:
                    pass
    return ({k: statistics.median(v) for k, v in pur.items() if v},
            {k: statistics.median(v) for k, v in plo.items() if v})

def build_patient_matrix(path: str, cohort: list[str]) -> tuple[np.ndarray, list[str], dict]:
    """Rows = features, columns = cohort patients, median across a patient's aliquots."""
    with opener(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        samples = hdr[1:]
        keep = [(j, patient_of(s)) for j, s in enumerate(samples)
                if is_primary(s) and patient_of(s) in set(cohort)]
        by_pat = defaultdict(list)
        for j, p in keep:
            by_pat[p].append(j)
        rows, data = [], []
        for line in f:
            f2 = line.rstrip("\n").split("\t")
            rows.append(f2[0])
            vals = f2[1:]
            row = np.full(len(cohort), np.nan, dtype=np.float32)
            for ci, p in enumerate(cohort):
                cols = by_pat.get(p)
                if not cols:
                    continue
                acc = []
                for j in cols:
                    if j < len(vals):
                        v = vals[j]
                        if v not in ("", "NA", "NaN", "nan"):
                            try:
                                acc.append(float(v))
                            except ValueError:
                                pass
                if acc:
                    row[ci] = statistics.median(acc)
            data.append(row)
    M = np.vstack(data) if data else np.zeros((0, len(cohort)), dtype=np.float32)
    stats = {
        "features": M.shape[0],
        "patients": M.shape[1],
        "aliquots_used": sum(len(v) for v in by_pat.values()),
        "patients_with_multiple_aliquots": sum(1 for v in by_pat.values() if len(v) > 1),
        "patients_absent_from_this_layer": int(sum(1 for p in cohort if p not in by_pat)),
        "overall_missing_fraction": float(np.isnan(M).mean()) if M.size else None,
    }
    return M, rows, stats

# ---------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--folds", type=int, default=5)
    args = ap.parse_args()

    root_guess = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cfg_path = args.config or os.path.join(root_guess, "config", "paths.json")
    cfg = json.load(open(cfg_path))
    root, p1 = cfg["project2_root"], cfg["project1_root"]
    if not os.path.exists(os.path.join(root, cfg["project2_marker"])):
        sys.exit(f"REFUSE: marker {cfg['project2_marker']} missing under {root}")
    src = cfg["tcga_source_dir"]
    if not os.path.isdir(src):
        sys.exit(f"REFUSE: source directory not mounted: {src}")
    out = os.path.join(root, "results", "01_harmonise")
    os.makedirs(out, exist_ok=True)
    L = cfg["layers"]
    rep: dict = {"generated": datetime.datetime.now().isoformat(timespec="seconds"),
                 "seeds": {"primary": SEED_PRIMARY, "secondary": SEED_SECONDARY}}

    # --- 2. per-layer patient sets ------------------------------------
    print("deriving per-layer patient sets ...")
    sets = {}
    for name, fname, orient in [
        ("expression",   L["expression_tpm"],   "header"),
        ("methylation",  L["methylation450"],   "header"),
        ("cnv",          L["cnv_gene_ascat3"],  "header"),
        ("mutation",     L["mutation_wxs"],     "firstcol"),
        ("mirna",        L["mirna"],            "header"),
        ("protein_rppa", L["protein_rppa"],     "header"),
    ]:
        path = os.path.join(src, fname)
        s = header_samples(path) if orient == "header" else firstcol_samples(path)
        sets[name] = {patient_of(x) for x in s if is_primary(x)}
        print(f"  {name:13s} {len(sets[name]):5d} patients")

    # --- 3. freeze the cohort, recording the loss at each join --------
    order = ["expression", "methylation", "cnv", "mutation", "mirna", "protein_rppa"]
    running = set(sets[order[0]])
    joins = [{"after": order[0], "n": len(running), "lost": 0}]
    for nm in order[1:]:
        before = len(running)
        running &= sets[nm]
        joins.append({"after": nm, "n": len(running), "lost": before - len(running)})
    cohort = sorted(running)
    rep["layer_patients"] = {k: len(v) for k, v in sets.items()}
    rep["join_cascade"] = joins
    rep["cohort_n"] = len(cohort)
    rep["cohort_digest"] = digest_list(cohort)
    print(f"cohort frozen: {len(cohort)} patients, digest {rep['cohort_digest']}")

    # --- 4. batch and purity ------------------------------------------
    pam = {}
    # THIS STAGE REFUSES TO RE-RUN, deliberately, and says why rather than raising
    # KeyError on its own config. It read `cfg["external"]["pam50_full"]`, a key
    # removed when G5 closed and the derived annotation was deprecated as a label
    # source (refusal 26). Repointing it at the verified PanCanAtlas table is NOT
    # the right fix here: this stage writes sample_annotation.tsv, whose PAM50
    # column other stages read, and silently changing a frozen artifact's labels
    # under consumers that cite it by digest is worse than stopping. The cohort
    # itself is not lost - code/35_availability_patterns.py re-derives the
    # six-layer intersection from the raw sources and reproduces this stage's
    # frozen digest byte-identically - so what is unavailable is a re-run, not the
    # cohort. A re-run needs a decision about the label column first, and that
    # decision belongs in the decision log, not in a default.
    pp = cfg["external"].get("pam50_full")
    if pp is None:
        sys.exit(
            "REFUSE: config has no external.pam50_full. That key was removed when G5 "
            "closed: the derived annotation it named silently drops 116 of the 1,097 "
            "BRCA primary tumours by a rule no dataset on disk reproduces, and is "
            "deprecated as a label source (refusal 26). This stage will NOT fall back "
            "to it and will not quietly substitute the verified PanCanAtlas table, "
            "because it writes sample_annotation.tsv's PAM50 column and downstream "
            "stages read it. To re-run stage 01, first decide and record which label "
            "this cohort's annotation should carry; the frozen cohort is reproducible "
            "without this stage via code/35_availability_patterns.py.")
    if os.path.exists(pp):
        for line in open(pp):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "sample":
                pam[patient_of(f[0])] = f[1]
    pur, plo = read_absolute_purity(os.path.join(p1, "reference",
                                   "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))
    tss = {p: tss_of(p) for p in cohort}
    tss_sizes = Counter(tss.values())
    rep["batch"] = {
        "proxy": "tissue source site (TCGA barcode field 2)",
        "note": "Plate and portion are NOT recoverable: the Xena matrices are "
                "collapsed to sample level, and Project 1's matrices to patient "
                "level. TSS is therefore the only batch proxy available, and it "
                "is a weaker one than plate.",
        "n_sites": len(tss_sizes),
        "site_sizes": dict(sorted(tss_sizes.items(), key=lambda kv: -kv[1])),
        "singleton_sites": [s for s, n in tss_sizes.items() if n == 1],
    }
    rep["purity"] = {
        "source": "ABSOLUTE consensus (TCGA_mastercalls.abs_tables_JSedit.fixed.txt), "
                  "read-only from Project 1's reference directory",
        "patients_with_call": sum(1 for p in cohort if p in pur),
        "patients_without_call": sum(1 for p in cohort if p not in pur),
    }
    rep["pam50"] = {"distribution": dict(Counter(pam.get(p, "NO_CALL") for p in cohort)),
                    "provenance": "UNVERIFIED - gap G5"}

    with open(os.path.join(out, "sample_annotation.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["patient", "tss", "purity_absolute", "ploidy_absolute", "pam50"])
        for p in cohort:
            w.writerow([p, tss[p],
                        f"{pur[p]:.4f}" if p in pur else "NA",
                        f"{plo[p]:.4f}" if p in plo else "NA",
                        pam.get(p, "NO_CALL")])

    json.dump({"cohort": cohort, "n": len(cohort), "digest": rep["cohort_digest"],
               "definition": "primary-tumour patients carrying expression, methylation, "
                             "copy number, somatic mutation, microRNA and RPPA protein",
               "frozen": rep["generated"]},
              open(os.path.join(out, "cohort_definition.json"), "w"), indent=2)

    # --- 5. SPLITS, before anything numeric ---------------------------
    print("writing splits BEFORE any matrix is read ...")
    import random
    # primary: grouped by TSS, greedy balanced assignment of whole sites
    sites = sorted(tss_sizes.items(), key=lambda kv: (-kv[1], kv[0]))
    fold_of_site, loads = {}, [0] * args.folds
    for site, n in sites:
        k = loads.index(min(loads))
        fold_of_site[site] = k
        loads[k] += n
    with open(os.path.join(out, "splits_primary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["patient", "tss", "fold"])
        for p in cohort:
            w.writerow([p, tss[p], fold_of_site[tss[p]]])
    # secondary: stratified random by PAM50, a diagnostic only
    rnd = random.Random(SEED_SECONDARY)
    by_sub = defaultdict(list)
    for p in cohort:
        by_sub[pam.get(p, "NO_CALL")].append(p)
    fold_of_pat = {}
    for sub, ps in by_sub.items():
        ps = sorted(ps)
        rnd.shuffle(ps)
        for i, p in enumerate(ps):
            fold_of_pat[p] = i % args.folds
    with open(os.path.join(out, "splits_secondary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["patient", "pam50", "fold"])
        for p in cohort:
            w.writerow([p, pam.get(p, "NO_CALL"), fold_of_pat[p]])
    rep["splits"] = {
        "primary": {"design": "grouped by tissue source site, whole sites held out",
                    "folds": args.folds, "patients_per_fold": dict(Counter(fold_of_site[tss[p]] for p in cohort)),
                    "sites_per_fold": dict(Counter(fold_of_site.values()))},
        "secondary": {"design": "stratified random by PAM50; a diagnostic, NOT a validation",
                      "folds": args.folds, "seed": SEED_SECONDARY,
                      "patients_per_fold": dict(Counter(fold_of_pat.values()))},
    }
    splits_written_at = datetime.datetime.now().isoformat(timespec="seconds")

    # --- 6. the two new layers ----------------------------------------
    print("building miRNA matrix ...")
    Mi, mi_rows, mi_stats = build_patient_matrix(os.path.join(src, L["mirna"]), cohort)
    np.save(os.path.join(out, "mirna_tumor.npy"), Mi)
    open(os.path.join(out, "mirna_tumor.rows.txt"), "w").write("\n".join(mi_rows) + "\n")
    open(os.path.join(out, "mirna_tumor.cols.txt"), "w").write("\n".join(cohort) + "\n")
    print(f"  {Mi.shape[0]} miRNAs x {Mi.shape[1]} patients")

    print("building RPPA protein matrix ...")
    Mp, pr_rows, pr_stats = build_patient_matrix(os.path.join(src, L["protein_rppa"]), cohort)
    np.save(os.path.join(out, "protein_rppa_tumor.npy"), Mp)
    open(os.path.join(out, "protein_rppa_tumor.rows.txt"), "w").write("\n".join(pr_rows) + "\n")
    open(os.path.join(out, "protein_rppa_tumor.cols.txt"), "w").write("\n".join(cohort) + "\n")
    print(f"  {Mp.shape[0]} antibodies x {Mp.shape[1]} patients")
    rep["new_layers"] = {"mirna": mi_stats, "protein_rppa": pr_stats}
    rep["new_layers"]["protein_rppa"]["caveat"] = (
        f"{Mp.shape[0]} antibodies. This is a reverse-phase protein array panel, "
        "not a proteome, and must never be described as proteomics.")

    # --- 7. index maps into Project 1's matrices -----------------------
    print("recording index maps into Project 1 matrices (no data copied) ...")
    imap, pos = {}, {p: i for i, p in enumerate(cohort)}
    for key, colfile in [("expression_tumor", "expression_tumor.cols.txt"),
                         ("methylation_tumor", "methylation_tumor.cols.txt"),
                         ("cnv_tumor_ploidy_log2", "cnv_tumor.cols.txt"),
                         ("mutation_tumor", "mutation_tumor.cols.txt")]:
        cp = os.path.join(p1, "results", "03_matrices", colfile)
        if not os.path.exists(cp):
            imap[key] = {"status": "ABSENT", "path": cp}
            continue
        cols = [l.strip() for l in open(cp) if l.strip()]
        idx = {c: j for j, c in enumerate(cols)}
        cohort_idx = [idx.get(p, -1) for p in cohort]
        missing = [cohort[i] for i, v in enumerate(cohort_idx) if v < 0]
        imap[key] = {
            "status": "ok",
            "source_cols_file": os.path.relpath(cp, p1),
            "source_n_cols": len(cols),
            "cohort_column_indices": cohort_idx,
            "cohort_patients_not_in_source": missing,
            "unmapped_fraction": round(len(missing) / len(cohort), 6),
        }
        print(f"  {key:24s} {len(cols):5d} cols, {len(missing)} of {len(cohort)} unmapped")
    json.dump({"cohort_order": cohort, "maps": imap},
              open(os.path.join(out, "project1_index_map.json"), "w"), indent=2)
    rep["project1_index_map"] = {k: {kk: vv for kk, vv in v.items()
                                     if kk != "cohort_column_indices"}
                                 for k, v in imap.items()}

    # --- 8. Gate L verdict --------------------------------------------
    gate_l = {
        "gate": "L (leakage)",
        "criterion": "splits are written to disk before any matrix is read, and this "
                     "module computes no scaling, centring, imputation or "
                     "feature-selection statistic",
        "splits_written_at": splits_written_at,
        "matrices_built_after_splits": True,
        "preprocessing_statistics_computed_here": [],
        "aggregation_performed": "median across a patient's own aliquots within one layer "
                                 "- a within-patient operation, not a cross-patient statistic",
        "verdict": "PASS",
        "what_this_does_not_guarantee": [
            "Downstream stages must still fit every scaler, imputer and feature filter "
            "inside the training fold. This gate only certifies that stage 01 did not.",
            "The batch proxy is tissue source site, not plate; residual plate effects "
            "cannot be held out with these inputs.",
            "The primary split holds out whole tissue source sites, so a site-correlated "
            "subtype imbalance across folds is possible and must be reported by the "
            "stage that uses the splits.",
        ],
    }
    json.dump(gate_l, open(os.path.join(out, "GATE_L_VERDICT.json"), "w"), indent=2)
    json.dump(rep, open(os.path.join(out, "harmonise.json"), "w"), indent=2, default=str)

    # --- readable report ----------------------------------------------
    w = open(os.path.join(out, "HARMONISE.md"), "w").write
    w("# Project 2, stage 01 - harmonisation (Phase 1, module M2)\n\n")
    w(f"Generated: {rep['generated']}\n\n")
    w("## Cohort, and what each join cost\n\n| After adding | Patients | Lost at this join |\n|---|---:|---:|\n")
    for j in joins:
        w(f"| {j['after']} | {j['n']} | {j['lost']} |\n")
    w(f"\n**Frozen cohort: {len(cohort)} patients.** Digest `{rep['cohort_digest']}`. "
      "Later stages read `cohort_definition.json`; they do not re-derive membership.\n")
    w("\n## PAM50 composition\n\n")
    for k, v in sorted(rep["pam50"]["distribution"].items(), key=lambda kv: -kv[1]):
        w(f"- {k}: {v}\n")
    w("\nPAM50 provenance is **unverified** (gap G5) and no published number may rest on it yet.\n")
    w("\n## Batch\n\n")
    w(f"Proxy: {rep['batch']['proxy']}. {rep['batch']['n_sites']} sites.\n\n")
    w(f"> {rep['batch']['note']}\n\n")
    if rep["batch"]["singleton_sites"]:
        w(f"Sites contributing exactly one patient: {len(rep['batch']['singleton_sites'])}. "
          "These cannot be held out individually and travel with whichever fold they land in.\n")
    w("\n## Purity\n\n")
    w(f"- with an ABSOLUTE call: **{rep['purity']['patients_with_call']}**\n")
    w(f"- without: **{rep['purity']['patients_without_call']}** - to be dropped rather than "
      "imputed wherever purity enters a model, following Project 1's rule\n")
    w("\n## Splits, written before any matrix was read\n\n")
    w(f"- **Primary**: {rep['splits']['primary']['design']}, {args.folds} folds. "
      f"Patients per fold: {rep['splits']['primary']['patients_per_fold']}\n")
    w(f"- **Secondary**: {rep['splits']['secondary']['design']}, seed {SEED_SECONDARY}. "
      f"Patients per fold: {rep['splits']['secondary']['patients_per_fold']}\n")
    w("\n## The two layers Project 1 did not use\n\n| Layer | Features | Patients | Missing fraction | Patients with >1 aliquot |\n|---|---:|---:|---:|---:|\n")
    for k, s in rep["new_layers"].items():
        w(f"| {k} | {s['features']} | {s['patients']} | {s['overall_missing_fraction']:.4f} | {s['patients_with_multiple_aliquots']} |\n")
    w(f"\n> {rep['new_layers']['protein_rppa']['caveat']}\n")
    w("\n## Index maps into Project 1\n\n")
    w("Project 1's matrices are read, never copied or modified. Each entry below gives "
      "the column indices this cohort occupies in them.\n\n| Matrix | Source columns | Unmapped |\n|---|---:|---:|\n")
    for k, v in rep["project1_index_map"].items():
        if v.get("status") != "ok":
            w(f"| {k} | - | **{v['status']}** |\n"); continue
        w(f"| {k} | {v['source_n_cols']} | {len(v['cohort_patients_not_in_source'])} "
          f"({v['unmapped_fraction']:.4%}) |\n")
    w("\n## Gate L\n\n**PASS.** ")
    w(gate_l["criterion"] + ".\n\nWhat it does not guarantee:\n\n")
    for s in gate_l["what_this_does_not_guarantee"]:
        w(f"- {s}\n")
    print("\nGate L: PASS")
    print("written:", out)
    return 0

if __name__ == "__main__":
    sys.exit(main())
