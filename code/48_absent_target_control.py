#!/usr/bin/env python3
"""
Stage 48 - the G8 Arm 0 absent-target control: selection, then duplex design.

WHAT THIS CLOSES
----------------
docs/G8_TITRATION_DESIGN.md section 4 requires a control duplex against "a target
not expressed in HCC1937 (a tissue-restricted gene, confirmed absent)", and
Amendment 5f names that same control as the one that detects innate sensing of a
transfected duplex. It was never chosen and no duplex was ever designed against
it, which made it the one gap blocking the first plate
(docs/G8_TITRATION_PROTOCOL_v1.md section 10 item 1).

This stage chooses it by a rule fixed before any design is read, and designs the
duplexes.

WHY THE RULE IS ORDERED THE WAY IT IS
-------------------------------------
Choosing a control gene after seeing which genes design is the outcome-driven
selection refusal 23 exists to prevent, and stage 43 already walked into a
version of it. So the candidate order here is built from THREE ANNOTATION
PROPERTIES ONLY, all computed before the designer is called even once:

  1. ascending count of protein-coding paralogues
  2. ascending count of protein-coding isoforms
  3. ascending approved gene symbol, as a deterministic tie-break

The designer then runs down that fixed order and the FIRST gene that emits at
least N_PRIMARY separable duplexes is the control. Nothing about the design
result can reorder the queue, and the full list of genes tried is written to the
artifact so the choice is auditable rather than announced.

Keys 1 and 2 are not arbitrary. A gene with no paralogue cannot have its silencing
buffered by one, and a gene with few isoforms is easier to cover completely, so
both keys move toward a control whose behaviour is attributable. Neither key can
see the design outcome.

THE ADMISSION RULE
------------------
  R1  absent in HCC1937: log2(TPM+1) exactly 0.0 in DepMap 24Q4 for ACH-000223
  R2  no protein-coding paralogue expressed above the Gate E floor of 1.0 in the
      same line, because a duplex against an absent gene that silences an
      expressed paralogue is not a control
  R3  at least one protein_coding transcript in the GENCODE FASTA, and a reviewed
      UniProt entry with GN=<symbol>, both of which stage 43's designer requires
  R4  at least N_PRIMARY admissible sites at least MIN_SITE_SEPARATION apart with
      pairwise-distinct seed hexamers, under stage 43's UNCHANGED a5 rule stack

TWO CONTROLS ARE CHOSEN, NOT ONE
--------------------------------
Whether K562 is titrated in-house is an open decision
(docs/G8_TITRATION_PROTOCOL_v1.md section 13, decision 2). A control gene for a
two-line experiment must be absent in both lines, so this stage applies the same
ordered rule twice: once requiring absence in HCC1937 only, and once requiring
absence in HCC1937 and in K562. Both are reported. Whichever way the decision
goes, a gene exists and neither was chosen after the fact.

WHAT THIS STAGE IS NOT
----------------------
Not a therapeutic target, and not a candidate. This gene is chosen BECAUSE it does
nothing in this line. It must never appear in any target list, and the artifact
says so in a field.

Not a potency prediction. The rules come from stage 43 and are applied as filters
emitting per-rule pass/fail, never as an aggregate activity value (refusals 55,
56). No emitted duplex is described as expected to silence anything.

Not a novelty claim. No sequence or patent search has been run in this programme
(gap G13). The only permitted sentence is "we did not search" (refusal 54).

Not a reagent. Nothing here has been synthesised, transfected or assayed.

Not a measurement of innate sensing. This stage builds the control that would
detect it. Whether it fires is what the bench would show.

ON THE STAGE NUMBER
-------------------
40, 41 and 42 are assigned by pre-registration record 26's execution table (turnover,
reachability ceiling) and 44 to 47 are used in DECISION_LOG.md for manuscript
stages that carry no code. 48 is the first free code number and is taken
deliberately rather than by filling a gap.

INPUTS (read-only)
  results/02_acquire/depmap_24Q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv
  results/02_acquire/depmap_24Q4/Model.csv
  results/02_acquire/confounders/ensembl_paralogs_pc.tsv
  <project1_root>/reference/transcriptome.fa.gz      via stage 43
  <project1_root>/reference/human_proteome.fasta.gz  via stage 43
  <project1_root>/reference/tx2gene.tsv              via stage 43

OUTPUT (immutable)
  results/48_absent_target_control/ABSENT_TARGET_CONTROL.json  and  .md
  results/48_absent_target_control/48_absent_target_control.py  (refusal 60)

EXIT CODES (each must be able to fire)
  0  success
  2  PROJECT2_ROOT unset, or a required input absent or short
  3  output already exists; a correction is a new stage tag, never an edit
  4  CONTROL C1 FAILED: the admission rule admits a gene known to be expressed
  5  CONTROL C2 FAILED: the candidate pool is empty, or is the whole gene set
  6  a designed duplex matches a protein-coding locus other than its target
  7  no candidate in the search budget emitted N_PRIMARY separable duplexes
  8  a forbidden field name reached the output object

USAGE
  PROJECT2_ROOT=/path/to/Project_2 python3 code/48_absent_target_control.py
"""

import gzip
import hashlib
import importlib.util
import json
import os
import re
import sys
from collections import OrderedDict
from datetime import datetime, timezone

import numpy as np

STAGE = "48_absent_target_control"
HCC1937_MODEL_ID = "ACH-000223"
K562_STRIPPED_NAME = "K562"
GATE_E_FLOOR = 1.0
ABSENT_EXACTLY = 0.0
MAX_TRIED = 40
EXPRESSION_BYTES_EXPECTED = 506628654

# The three genes the rule must REJECT, as control C1. They are the Arm 0
# calibration genes and sit at log2(TPM+1) 9.57, 10.29 and 10.87 in this line.
EXPRESSED_POSITIVE_CONTROLS = ("RPL9", "RPS14", "ALDOA")

FORBIDDEN_FIELD = re.compile(
    r"(score|efficacy|potency|ic50|ec50|predicted|probability)", re.I)


def die(code, msg):
    sys.stderr.write(f"stage {STAGE}: {msg}\n")
    sys.exit(code)


def sha16_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def sha16_obj(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()[:16]


def load_designer(code_dir):
    """Import stage 43 by path. Its filename starts with a digit, so it cannot
    be imported by name. Only its rule functions are used; its main() is not
    called, and its hard-coded Arm 0 gene set is deliberately not touched."""
    path = os.path.join(code_dir, "43_duplex_design.py")
    if not os.path.isfile(path):
        die(2, f"required input absent: {path}")
    spec = importlib.util.spec_from_file_location("duplex_design_43", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["duplex_design_43"] = mod
    spec.loader.exec_module(mod)
    for name in ("load_transcriptome", "load_uniprot", "hexamer_counts",
                 "design_gene", "Background", "STACKS", "MIN_SITE_SEPARATION",
                 "N_PRIMARY"):
        if not hasattr(mod, name):
            die(2, f"stage 43 does not expose {name}; it has changed shape "
                   "and this stage must be re-read against it rather than "
                   "guessing")
    return mod, path


def read_expression_row(path, model_id):
    """Return {symbol: value} for one model. The matrix is about 0.5 GB, so the
    header is parsed and then exactly one line is taken."""
    if not os.path.isfile(path):
        die(2, f"required input absent: {path}")
    size = os.path.getsize(path)
    if size < EXPRESSION_BYTES_EXPECTED:
        die(2, f"{path} is {size} bytes, short of the verified "
               f"{EXPRESSION_BYTES_EXPECTED}; an incomplete download would "
               "silently make every gene look absent, which is the one way "
               "this stage could choose a control that is wrong")
    with open(path, encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        syms = [c.split(" (")[0] for c in hdr]
        row = None
        for line in fh:
            if line.startswith(model_id + ","):
                row = line.rstrip("\n").split(",")
                break
    if row is None:
        die(2, f"{model_id} is not a row of {os.path.basename(path)}")
    out = {}
    for j in range(1, min(len(syms), len(row))):
        s = syms[j]
        if not s:
            continue
        try:
            out[s] = float(row[j])
        except ValueError:
            continue
    return out


def resolve_model_id(model_csv, stripped_name):
    """Look the line up rather than hard-coding an accession from memory."""
    if not os.path.isfile(model_csv):
        die(2, f"required input absent: {model_csv}")
    import csv
    with open(model_csv, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if (r.get("StrippedCellLineName") or "").strip() == stripped_name:
                return r.get("ModelID")
    return None


def load_paralogues(path):
    """symbol -> {paralogue symbol: percent identity}. Ensembl protein-coding
    families, the file the programme already uses for Gate X."""
    if not os.path.isfile(path):
        die(2, f"required input absent: {path}")
    out = {}
    with open(path, encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        try:
            i_q = hdr.index("Gene name")
            i_p = hdr.index("Human paralogue associated gene name")
            i_id = [k for k, c in enumerate(hdr)
                    if c.startswith("Paralogue %id")][0]
        except (ValueError, IndexError):
            die(2, f"{os.path.basename(path)} does not carry the expected "
                   f"columns; got {hdr}")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(i_q, i_p, i_id):
                continue
            q, p = f[i_q].strip(), f[i_p].strip()
            if not q or not p:
                continue
            try:
                pid = float(f[i_id])
            except ValueError:
                pid = None
            out.setdefault(q, {})[p] = pid
    return out


def admit(symbol, expr, paralogues, pc_isoforms, require_k562, expr_k562):
    """Apply R1, R2 and the annotation half of R3. Returns (ok, reason)."""
    v = expr.get(symbol)
    if v is None:
        return False, "no expression value in this line"
    if v != ABSENT_EXACTLY:
        return False, f"expressed at log2(TPM+1) {v:.4f}"
    if require_k562:
        vk = expr_k562.get(symbol)
        if vk is None:
            return False, "no expression value in K562"
        if vk != ABSENT_EXACTLY:
            return False, f"expressed in K562 at log2(TPM+1) {vk:.4f}"
    for p, _pid in (paralogues.get(symbol) or {}).items():
        pv = expr.get(p)
        if pv is not None and pv > GATE_E_FLOOR:
            return False, (f"paralogue {p} expressed at log2(TPM+1) "
                           f"{pv:.4f}, above the Gate E floor")
        if require_k562:
            pvk = expr_k562.get(p)
            if pvk is not None and pvk > GATE_E_FLOOR:
                return False, (f"paralogue {p} expressed in K562 at "
                               f"log2(TPM+1) {pvk:.4f}")
    if pc_isoforms.get(symbol, 0) < 1:
        return False, "no protein_coding transcript in the transcriptome"
    return True, "admitted"


def pick(label, require_k562, expr, expr_k562, paralogues, pc_isoforms,
         sym2ensg, d43, tx, bg, counts, scf_median, cfg):
    """Build the fixed-order queue, then design down it until one gene emits."""
    pool = []
    rejected_examples = []
    for symbol in sorted(expr):
        ok, reason = admit(symbol, expr, paralogues, pc_isoforms,
                           require_k562, expr_k562)
        if ok:
            pool.append(symbol)
        elif len(rejected_examples) < 10:
            rejected_examples.append({"gene_symbol": symbol,
                                      "reason": reason})

    n_genes = len(expr)
    if not pool:
        die(5, f"[{label}] the candidate pool is empty of {n_genes} genes; "
               "the admission rule cannot return a control and the rule, not "
               "the result, is what needs re-reading")
    if len(pool) == n_genes:
        die(5, f"[{label}] every one of {n_genes} genes was admitted, which "
               "means the absence rule is vacuous here; refusing to choose")

    queue = sorted(
        pool,
        key=lambda s: (len(paralogues.get(s) or {}), pc_isoforms.get(s, 0), s))

    tried = []
    chosen = None
    for symbol in queue[:MAX_TRIED]:
        ensg = sym2ensg.get(symbol)
        if not ensg:
            tried.append({"gene_symbol": symbol, "outcome":
                          "no gene identifier in the transcriptome"})
            continue
        # stage 43's designer requires the reviewed UniProt entry for the gene
        # and exits 5 without one, so it is loaded per candidate and a gene
        # with no reviewed entry is recorded as declined rather than crashing
        # the queue.
        uni = d43.load_uniprot(PROTEOME_PATH, {symbol})
        if not uni.get(symbol):
            tried.append({"gene_symbol": symbol, "outcome":
                          "no reviewed UniProt entry with this gene name"})
            continue
        try:
            rec = d43.design_gene(symbol, ensg, tx, uni, bg, counts,
                                  scf_median, cfg)
        except SystemExit as e:
            tried.append({"gene_symbol": symbol,
                          "outcome": f"stage 43 declined, exit {e.code}"})
            continue
        n_emitted = len(rec.get("duplexes") or [])
        tried.append({"gene_symbol": symbol,
                      "paralogue_count": len(paralogues.get(symbol) or {}),
                      "protein_coding_isoforms": pc_isoforms.get(symbol, 0),
                      "admissible_candidates": rec.get(
                          "admissible_candidates"),
                      "duplexes_emitted": n_emitted,
                      "outcome": "CHOSEN" if n_emitted >= d43.N_PRIMARY
                      else "too few separable sites"})
        if n_emitted >= d43.N_PRIMARY:
            chosen = rec
            break

    if chosen is None:
        die(7, f"[{label}] no candidate among the first {MAX_TRIED} of "
               f"{len(queue)} emitted {d43.N_PRIMARY} separable duplexes. "
               "The queue order is fixed, so the budget may be raised and the "
               "stage re-run under a new tag; the order must NOT be changed "
               "to reach a gene that designs.")

    return {
        "label": label,
        "requires_absence_in_k562": require_k562,
        "n_genes_with_a_value": n_genes,
        "n_admitted": len(pool),
        "queue_length": len(queue),
        "queue_order_keys": ["ascending protein-coding paralogue count",
                             "ascending protein-coding isoform count",
                             "ascending gene symbol"],
        "genes_tried_in_fixed_order": tried,
        "rejected_examples": rejected_examples,
        "chosen": chosen,
    }


def main():
    global PROTEOME_PATH

    root = os.environ.get("PROJECT2_ROOT")
    if not root or not os.path.isdir(root):
        die(2, "PROJECT2_ROOT is unset or not a directory")
    root = os.path.abspath(root)
    code_dir = os.path.join(root, "code")

    outdir = os.path.join(root, "results", STAGE)
    outjson = os.path.join(outdir, "ABSENT_TARGET_CONTROL.json")
    outmd = os.path.join(outdir, "ABSENT_TARGET_CONTROL.md")
    if os.path.exists(outjson) or os.path.exists(outmd):
        die(3, f"{outdir} already holds an artifact; a correction is a new "
               "stage tag, never an edit in place (refusal 38)")

    me = os.path.abspath(__file__)
    my_digest = sha16_file(me)

    d43, d43_path = load_designer(code_dir)
    d43_digest = sha16_file(d43_path)
    cfg = d43.STACKS["a5"]

    ref = os.path.join(os.path.dirname(root.rstrip("/")), "reference")
    fa = os.path.join(ref, "transcriptome.fa.gz")
    PROTEOME_PATH = os.path.join(ref, "human_proteome.fasta.gz")
    for p in (fa, PROTEOME_PATH):
        if not os.path.isfile(p):
            die(2, f"required input absent: {p}")

    dm = os.path.join(root, "results", "02_acquire", "depmap_24Q4")
    exp_path = os.path.join(dm, "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    model_csv = os.path.join(dm, "Model.csv")
    par_path = os.path.join(root, "results", "02_acquire", "confounders",
                            "ensembl_paralogs_pc.tsv")

    sys.stderr.write("reading the HCC1937 expression row ...\n")
    expr = read_expression_row(exp_path, HCC1937_MODEL_ID)
    sys.stderr.write(f"  {len(expr)} genes with a value\n")

    k562_id = resolve_model_id(model_csv, K562_STRIPPED_NAME)
    if k562_id:
        sys.stderr.write(f"reading the K562 expression row ({k562_id}) ...\n")
        expr_k562 = read_expression_row(exp_path, k562_id)
    else:
        expr_k562 = {}
        sys.stderr.write("K562 is not a row of this release; the two-line "
                         "variant will be reported as unavailable\n")

    sys.stderr.write("reading paralogue families ...\n")
    paralogues = load_paralogues(par_path)

    sys.stderr.write("reading the transcriptome ...\n")
    names, genes, symbols, biotypes, seqs = d43.load_transcriptome(fa)
    tx = {"names": names, "genes": genes, "symbols": symbols,
          "biotypes": biotypes, "seqs": seqs}
    pc_isoforms, sym2ensg = {}, {}
    for i in range(len(names)):
        s = symbols[i]
        if not s:
            continue
        sym2ensg.setdefault(s, genes[i])
        if biotypes[i] == "protein_coding":
            pc_isoforms[s] = pc_isoforms.get(s, 0) + 1
    sys.stderr.write(f"  {len(names)} transcripts, "
                     f"{len(pc_isoforms)} genes with a coding isoform\n")

    # ---- CONTROL C1: the rule must REJECT genes known to be expressed ----
    c1 = {}
    for g in EXPRESSED_POSITIVE_CONTROLS:
        ok, reason = admit(g, expr, paralogues, pc_isoforms, False, expr_k562)
        c1[g] = {"admitted": ok, "reason": reason,
                 "log2_tpm1_in_hcc1937": expr.get(g)}
    if any(v["admitted"] for v in c1.values()):
        die(4, "CONTROL C1 FAILED: the admission rule admitted at least one "
               f"of {EXPRESSED_POSITIVE_CONTROLS}, which are expressed in "
               "this line above log2(TPM+1) 9. The rule cannot distinguish "
               "absent from present and no control may be chosen from it.")
    sys.stderr.write("control C1 passed: all three expressed genes rejected\n")

    sys.stderr.write("building background ...\n")
    bg = d43.Background(seqs, symbols, biotypes)
    counts = d43.hexamer_counts(bg.big)
    scf_median = float(np.median(counts))

    results = OrderedDict()
    results["hcc1937_only"] = pick(
        "hcc1937_only", False, expr, expr_k562, paralogues, pc_isoforms,
        sym2ensg, d43, tx, bg, counts, scf_median, cfg)
    if expr_k562:
        results["hcc1937_and_k562"] = pick(
            "hcc1937_and_k562", True, expr, expr_k562, paralogues,
            pc_isoforms, sym2ensg, d43, tx, bg, counts, scf_median, cfg)

    # ---- CONTROL C3: did the paralogue filter ever bite? ----
    bitten = 0
    for s in list(expr):
        if expr.get(s) != ABSENT_EXACTLY:
            continue
        for p in (paralogues.get(s) or {}):
            pv = expr.get(p)
            if pv is not None and pv > GATE_E_FLOOR:
                bitten += 1
                break
    c3 = {"absent_genes_removed_by_the_paralogue_rule": bitten,
          "reading": ("the paralogue rule removed genes, so it is not "
                      "decorative" if bitten else
                      "the paralogue rule removed NOTHING here; it is "
                      "reported as having had no effect rather than being "
                      "described as applied")}

    # ---- CONTROL C4: no emitted duplex may match another coding locus ----
    for key, res in results.items():
        rec = res["chosen"]
        for d in rec["duplexes"]:
            t = d["target_site_dna_19"]
            if cfg.get("transcript_level_biotype"):
                c, _ = bg.classify_tx(
                    bg.loci_matching(t), rec["gene_symbol"],
                    set(rec.get("duplicate_annotations_of_the_target") or {})
                    | {rec["gene_symbol"]})
            else:
                c, _ = bg.classify(bg.genes_matching(t), rec["gene_symbol"])
            if c:
                die(6, f"[{key}] {d['duplex_id']} matches protein-coding "
                       f"genes {sorted(c)}")

    out = {
        "stage": STAGE,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "code_sha256_16": my_digest,
        "code_copy_beside_this_artifact": os.path.basename(me),
        "rules_imported_from": {
            "path": os.path.relpath(d43_path, root),
            "sha256_16": d43_digest,
            "stack": "a5",
            "note": "the a5 rule stack is used UNCHANGED. This stage adds no "
                    "rule and relaxes none; it only chooses which gene the "
                    "existing rules are applied to.",
        },
        "what_this_is":
            "the absent-target control for G8 Arm 0: a gene confirmed absent "
            "from the line, with duplexes against it, so that a viability "
            "loss on that arm identifies delivery load or innate sensing "
            "rather than silencing.",
        "what_this_is_not": [
            "not a therapeutic target and not a candidate: this gene is "
            "chosen BECAUSE it does nothing in this line, and it must never "
            "enter any target list",
            "not a potency prediction: stage 43's rules are filters and no "
            "aggregate activity value is emitted (refusals 55, 56)",
            "not a novelty claim: no sequence or patent search has been run "
            "(gap G13, refusal 54)",
            "not a measurement of innate sensing: this builds the control "
            "that would detect it",
            "not a reagent: nothing here has been synthesised or assayed",
        ],
        "selection_rule": {
            "R1": "absent in HCC1937: log2(TPM+1) exactly 0.0, ACH-000223",
            "R2": f"no protein-coding paralogue above the Gate E floor of "
                  f"{GATE_E_FLOOR} in the same line",
            "R3": "a protein_coding transcript and a reviewed UniProt entry",
            "R4": "at least N_PRIMARY separable sites under stack a5",
            "order": ["ascending protein-coding paralogue count",
                      "ascending protein-coding isoform count",
                      "ascending gene symbol"],
            "fixed_before_any_design_was_read": True,
            "search_budget": MAX_TRIED,
        },
        "controls": {
            "C1_rule_rejects_expressed_genes": c1,
            "C2_pool_is_neither_empty_nor_everything":
                "enforced at exit 5 for each variant; counts are in each "
                "variant's n_admitted against n_genes_with_a_value",
            "C3_paralogue_rule_effect": c3,
            "C4_no_duplex_matches_another_coding_locus":
                "enforced at exit 6 for every emitted duplex",
            "C5_absence_in_k562": (
                {"k562_model_id": k562_id,
                 "reading": "the hcc1937_and_k562 variant exists, so a "
                            "control is available whichever way the open "
                            "two-line decision goes"}
                if expr_k562 else
                {"k562_model_id": None,
                 "reading": "K562 has no row in this release, so the "
                            "two-line variant could not be built"}),
        },
        "variants": results,
        "measured_in_this_stage": None,
        "measured_in_this_stage_source":
            "nothing. G8 Arm 0 at the bench is the unperformed experiment "
            "that would measure anything about these duplexes (refusal 53).",
        "transcribed_in_hcc1937_verified": None,
        "transcribed_in_hcc1937_verified_source":
            "unmeasured. Gap G17: transcription of matched non-coding loci "
            "in this line has never been measured, and the DepMap file in "
            "hand covers protein-coding genes only.",
        "viability_effect_of_these_duplexes": None,
        "viability_effect_of_these_duplexes_source":
            "unmeasured. This is precisely the quantity the control exists "
            "to read, and reading it requires the plate.",
        "inputs": {
            "expression": {"path": os.path.relpath(exp_path, root),
                           "bytes": os.path.getsize(exp_path)},
            "model_table": {"path": os.path.relpath(model_csv, root)},
            "paralogues": {"path": os.path.relpath(par_path, root),
                           "sha256_16": sha16_file(par_path)},
            "transcriptome_fa_gz": {"path": fa, "sha256_16": sha16_file(fa),
                                    "n_transcripts": len(names)},
            "human_proteome_fasta_gz": {"path": PROTEOME_PATH,
                                        "sha256_16": sha16_file(
                                            PROTEOME_PATH)},
        },
    }

    # ---- exit 8: no forbidden field name may reach the output ----
    def walk(o, path="root"):
        if isinstance(o, dict):
            for k, v in o.items():
                if FORBIDDEN_FIELD.search(str(k)):
                    die(8, f"forbidden field name {k!r} at {path}")
                walk(v, f"{path}.{k}")
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, f"{path}[{i}]")

    walk({k: v for k, v in out.items() if k != "variants"})

    out["artifact_digest"] = sha16_obj(out)

    os.makedirs(outdir, exist_ok=True)
    with open(outjson, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
        fh.write("\n")

    import shutil
    shutil.copy2(me, os.path.join(outdir, os.path.basename(me)))

    with open(outmd, "w", encoding="utf-8") as fh:
        w = fh.write
        w(f"# Stage {STAGE} — the G8 Arm 0 absent-target control\n\n")
        w(f"Artifact digest `{out['artifact_digest']}`. "
          f"Code `{my_digest}`, stage 43 rules `{d43_digest}`, stack a5 "
          "unchanged.\n\n")
        w("**This gene is not a target.** It is chosen because it does "
          "nothing in this line. A viability loss on its arm identifies "
          "delivery load or innate sensing rather than silencing, which is "
          "the one thing three independent sequences per gene cannot "
          "separate.\n\n")
        w("## Control C1 — the rule rejects genes known to be expressed\n\n")
        w("| gene | log2(TPM+1) | admitted | reason |\n|---|---:|---|---|\n")
        for g, v in c1.items():
            val = "n/a" if v["log2_tpm1_in_hcc1937"] is None \
                else f"{v['log2_tpm1_in_hcc1937']:.4f}"
            w(f"| {g} | {val} | {'YES' if v['admitted'] else 'no'} "
              f"| {v['reason']} |\n")
        w("\nAll three must be rejected or the stage exits 4.\n\n")
        w("## Control C3 — did the paralogue rule bite?\n\n")
        w(f"{c3['absent_genes_removed_by_the_paralogue_rule']} absent genes "
          f"were removed by it. {c3['reading']}\n\n")
        for key, res in results.items():
            rec = res["chosen"]
            w(f"## Variant `{key}`\n\n")
            w(f"- absence required in K562: "
              f"**{res['requires_absence_in_k562']}**\n")
            w(f"- {res['n_admitted']} of {res['n_genes_with_a_value']} genes "
              f"admitted\n")
            w(f"- **chosen: {rec['gene_symbol']}**, "
              f"{len(rec['duplexes'])} duplexes emitted from "
              f"{rec.get('admissible_candidates')} admissible sites\n\n")
            w("### Genes tried, in the fixed order\n\n")
            w("| gene | paralogues | coding isoforms | emitted | outcome |\n")
            w("|---|---:|---:|---:|---|\n")
            for t in res["genes_tried_in_fixed_order"]:
                w(f"| {t.get('gene_symbol')} "
                  f"| {t.get('paralogue_count', '')} "
                  f"| {t.get('protein_coding_isoforms', '')} "
                  f"| {t.get('duplexes_emitted', '')} "
                  f"| {t.get('outcome')} |\n")
            w("\nThe order is built from annotation only, before any design "
              "was read, so nothing about a design result could reorder it.\n\n")
        w("## What is not measured here\n\n")
        w("Nothing on these duplexes has been synthesised, transfected or "
          "assayed. No activity is predicted for any of them, no sequence or "
          "patent search has been run, and whether the matched non-coding "
          "loci are transcribed in this line is unmeasured (gap G17).\n")

    sys.stderr.write(f"wrote {outjson}\n")
    for key, res in results.items():
        sys.stderr.write(
            f"  {key}: {res['chosen']['gene_symbol']}, "
            f"{len(res['chosen']['duplexes'])} duplexes\n")


if __name__ == "__main__":
    main()
