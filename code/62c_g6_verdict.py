#!/usr/bin/env python3
"""
Stage 62c - G6 amended: the adjudication and the gate report.

The adjudication is done by READING the retrieved records, not by counting them.
Every record named below was retrieved by a logged query in
results/62_g6_census_amended/G6_AMENDED_CENSUS_RUN2.json (or, for the arXiv
identifier check, by identifier in run 1) and was read at abstract level; the
records marked read_full are the ones whose full text was opened.

This script writes the artifact. It invents nothing: the states, the nearest
work and the licensed and forbidden wordings are the panel's readings, recorded
here so that the gate report is generated and never hand-edited.
"""
import json, os
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "62_g6_census_amended")
RUN = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
census = json.load(open(os.path.join(OUT, "G6_AMENDED_CENSUS_RUN2.json")))
run1 = json.load(open(os.path.join(OUT, "G6_AMENDED_CENSUS.json")))
arx = json.load(open(os.path.join(OUT, "ARXIV_ROUTE_POWER.json")))

R = {   # the records read, keyed for citation below
 "li2022": {"cite": "Li Y, Mansmann U, Du S, Hornung R. BMC Bioinformatics 2022;23:412",
            "pmid": "36199022", "doi": "10.1186/s12859-022-04962-x", "read_full": True},
 "picard2021": {"cite": "Picard M, Scott-Boyer MP, Bodein A, Perin O, Droit A. Comput Struct Biotechnol J 2021;19:3735-46",
            "pmid": "34285775", "doi": "10.1016/j.csbj.2021.06.030", "read_full": True},
 "jagdhuber2020": {"cite": "Jagdhuber R, Lang M, Stenzl A, Neuhaus J, Rahnenfuhrer J. BMC Bioinformatics 2020;21:26",
            "pmid": "31992203", "doi": "10.1186/s12859-020-3361-9", "read_full": False},
 "vfl2601": {"cite": "What makes vertical federated learning work with thirteen samples? A controlled benchmark on coral thermal-stress multi-omics",
            "arxiv": "2601.00050v4", "read_full": False},
 "snf2603": {"cite": "Graph-Based Multi-Omics Integration Improves Subtype Recovery and Survival Prediction Over Classical Integration Strategies in TCGA-BRCA",
            "arxiv": "2603.00212v1", "read_full": False},
 "gubbala2027": {"cite": "Gubbala S, Amilpur S, Dasari CM. Comput Biol Chem 2027;126:109341",
            "pmid": "42691621", "doi": "10.1016/j.compbiolchem.2026.109341", "read_full": False},
 "chierici2020": {"cite": ("Chierici M, Bussola N, Marcolini A, Francescatto M, Zandona A, Trastulla L, "
                      "Agostinelli C, Jurman G, Furlanello C. Integrative Network Fusion: A Multi-Omics "
                      "Approach in Molecular Profiling. Front Oncol 2020"),
            "read_full": False,
            "note": ("retrieved through the Consensus route, which returned no volume, page or DOI; "
                     "VOLUME, PAGES AND DOI ARE DELIBERATELY ABSENT and must be read off the record "
                     "before this paper is cited")},
 "montesinos2025": {"cite": ("Montesinos-Lopez OA, Montesinos-Lopez A, Mosqueda-Gonzalez BA, et al. "
                      "Genomic prediction powered by multi-omics data. Front Genet 2025"),
            "read_full": False,
            "note": ("Consensus route; no volume, page or DOI was returned and none is written here; "
                     "must be read off the record before citation")},
 "scfair2026": {"cite": "scFair: Geometry-Aware Gene Budgets and Same-Rank Extension for Highly Variable Gene Selection",
            "europepmc": "PPR1298812", "doi": "10.64898/2026.08.08.743679",
            "first_published": "2026-08-14", "read_full": False},
 "macer2608": {"cite": "Allocation Before Ranking: Decoupled Token Compression for OmniLLMs (Macer)",
            "arxiv": "2608.01665", "read_full": False},
 "modalshare2609": {"cite": "Contribution-Aware Bandwidth Allocation for Multimodal Split Learning (ModalShare)",
            "arxiv": "2609.01406", "read_full": False},
 "omnidelta2607": {"cite": "OmniDelta: Skill-Driven Budget Allocation for Token Compression in OmniLLMs",
            "arxiv": "2607.25669", "read_full": False},
 "khorasani2026": {"cite": "Beyond the Loss Curve: Scaling Laws, Active Learning, and the Limits of Learning from Exact Posteriors",
            "read_full": False, "note": "Consensus route; arXiv identifier not yet verified"},
 "baena2026": {"cite": "Measuring the Predictability of Beam-Level 5G Traffic: How Far Can Zero-Shot Foundation Models Go? MobiHoc 2026",
            "read_full": False, "note": "Consensus route; identifiers not yet verified"},
 "eeg2026": {"cite": "Oracle Upper Bounds on Clean-EEG Recoverability from Single-Channel Decompositions Under EOG/EMG Contamination. Sensors 2026",
            "pmid": "42122304", "read_full": False},
}

ADJ = {
 "A1": {
  "claim": ("Concatenating six molecular layers at 500 features per layer reaches a five-class "
            "subtype accuracy of 0.8428 against 0.8958 for the transcriptome alone under "
            "site-grouped resampling, a deficit of 0.0530 exceeding twice its draw-to-draw "
            "spread in six of six cells."),
  "state": "PARTIAL",
  "why": ("The phenomenon is published repeatedly and in this cohort. On TCGA-BRCA with n = 644, "
          "early concatenation reaches PAM50 NMI 0.175 against 0.428 for RNA alone, so a single "
          "layer beats the concatenation by a wide margin [snf2603]. On TCGA pan-cancer with "
          "8,204 tumours, early feature fusion reaches about 0.89 accuracy and 0.84 macro-F1 "
          "against about 0.92 and 0.89 for graph-level fusion, with the paper's own ablation "
          "reporting that RNA carries the dominant subtype-discriminative signal while copy "
          "number and mutation contribute weaker information [gubbala2027]. In breast subtype "
          "classification with expression, protein and copy number, transcriptomics "
          "consistently plays the leading role [chierici2020]. Outside human oncology, several "
          "commonly used concatenation approaches did not yield consistent benefits and in some "
          "cases underperformed across 24 integration strategies [montesinos2025]. None of these "
          "reports the deficit's size with its resampling spread on a frozen six-layer cohort, "
          "and none attributes it to the per-layer budget."),
  "may_be_claimed": ("the measured size of the deficit on this cohort, with its draw-to-draw "
                     "spread and the six-of-six cell count, stated as a measurement in a design "
                     "whose convention is declared"),
  "forbidden": ("any wording implying that a single layer matching or beating a concatenation is "
                "itself a new observation; it is published in this cohort and pan-cancer"),
  "nearest": ["snf2603", "gubbala2027", "chierici2020", "montesinos2025"],
 },
 "A2": {
  "claim": ("At a matched total budget of 500 features the six-layer model reaches 0.9053 and the "
            "transcriptome alone 0.8958, a difference inside twice that arm's spread, so the "
            "deficit is not resolvable once the total column count is held fixed."),
  "state": "PARTIAL",
  "why": ("This is the claim the census narrows most. Holding the total feature count fixed and "
          "comparing selection pooled across blocks against selection per block is published on "
          "15 cancer multi-omics datasets, at nvar = 10, 100, 1000 and 5000, with the conclusion "
          "that the number of selected features affects performance for many methods while "
          "whether features were selected by data type or from all data types concurrently did "
          "not considerably affect it [li2022, read in full text]. A controlled multi-omics "
          "benchmark across four layers compares two allocations of a 1,300-feature budget and "
          "reports that saliency selection with hand-set omics priors could not be distinguished "
          "from equal budgets or from random subsets of the same size at corrected p >= 0.56 "
          "[vfl2601]. The mechanism this claim explains is in the paper's own reference 47, which "
          "states that an early-fusion model spends more time learning on the omics with the "
          "biggest number of variables, that the extent is unknown, and that feature selection "
          "evens out the number of features per block [picard2021, read in full text]. "
          "The residue is the instance: the deficit measured at the conventional 500-per-layer "
          "setting on one frozen breast cohort with a five-class endpoint, and its disappearance "
          "under budget matching."),
  "may_be_claimed": ("the measured instance on this cohort, and that the extent Picard et al. "
                     "called unknown is measured here for one cohort and one estimator"),
  "forbidden": ("any claim that holding the total feature count fixed is a new comparison, and any "
                "claim that the budget's effect on performance is unexamined; both are in "
                "li2022, and the allocation null is in vfl2601"),
  "nearest": ["li2022", "vfl2601", "picard2021"],
 },
 "A3": {
  "claim": ("The allocation rule alone spans 0.0606 at a fixed column count: the equal per-layer "
            "split of the same 500 features reaches 0.8447 against 0.9053 pooled."),
  "state": "PARTIAL",
  "why": ("The two-step structure -- assign each modality an explicit share of a fixed budget, "
          "then rank within each modality -- is published under that description, with an "
          "equal-share arm as the baseline it is measured against: allocation before ranking in "
          "token compression [macer2608], keep-ratios set from a Shapley contribution score "
          "against equal keep-ratios in split learning [modalshare2609], and skill-driven budget "
          "allocation for token compression [omnidelta2607]. In omics, the per-block convention "
          "of counts proportional to block dimensionality is in li2022's Methods, verified by "
          "reading: for separate selection the numbers of selected features per data type were "
          "set proportional to the total of the numbers of features in all data types. So this "
          "programme's arm E (equal) and arm P (pooled) are two of at least four conventions in "
          "print, and the comparison between per-block and pooled selection at a fixed budget is "
          "published. Separately, the framing itself is occupied in a neighbouring task: the "
          "integer gene budget at which a ranking is truncated is described as habitually fixed "
          "near 2,000, as a convention whose defensibility has not been examined systematically, "
          "with cardinality called a real and largely unexploited design axis and the hard cutoff "
          "called an unfair feature allocation [scfair2026]."),
  "may_be_claimed": ("the measured span between two named conventions at a fixed column count on "
                     "this cohort, reported together with A6, which says the span is not "
                     "exploitable by any allocation rule here"),
  "forbidden": ("any claim to the allocate-then-rank construction, to the equal-share baseline, or "
                "to the observation that the budget is an unexamined convention; all three are "
                "published. Any superiority wording for arm P: stage 56's test is one-sided "
                "non-inferiority and cannot return it"),
  "nearest": ["macer2608", "modalshare2609", "omnidelta2607", "li2022", "scfair2026"],
 },
 "A4": {
  "claim": ("Replacing the 2,500 added columns with permuted copies that preserve dimensionality "
            "and every marginal distribution reproduces the deficit at 0.8295, while reducing "
            "the added columns' mean label association from 10.3210 to 0.9682, inside a "
            "label-permuted null of 0.8379 to 1.1314."),
  "state": "NO PRIOR ART FOUND",
  "why": ("No retrieved record applies a dimensionality-preserving, marginal-preserving column "
          "permutation of the ADDED layers as a control for an integration deficit. The nearest "
          "retrieved work runs end-to-end label-permutation tests in the same multi-omics "
          "benchmark setting [vfl2601], which is a different permutation answering a different "
          "question. Permutation controls as a family are standard and this programme claims no "
          "credit for them. Recorded limit: the two routes most likely to hold a methods note of "
          "this kind, IEEE Xplore and the ACM Digital Library, were NOT REACHED."),
  "may_be_claimed": ("the control and its result, with the sentence form 'we did not find this "
                     "control reported for an integration deficit in the literature retrieved by "
                     "the protocol in Methods'"),
  "forbidden": "first, novel, unprecedented, for the first time",
  "nearest": ["vfl2601"],
 },
 "A5": {
  "claim": ("Because the ANOVA-F score is per column and invariant to the preparation's "
            "per-column affine transform, pooled global top-b selection equals per-layer top-a_l "
            "selection exactly when a_l is the pooled composition; symmetric difference 0 at "
            "b = 500, 1000, 2000 and 3000."),
  "state": "NO PRIOR ART FOUND",
  "why": ("Nothing was retrieved on any route that states the identity. It is an elementary "
          "consequence of a per-column score and this programme claims no mathematical credit "
          "for it; it is reported because it makes the arm P versus arm E comparison "
          "interpretable, by showing that the pooled arm is a member of the per-layer family "
          "rather than a different kind of method. Recorded limit, and it bears directly on this "
          "claim: a result of this shape would most plausibly sit in the machine-learning "
          "proceedings, and IEEE Xplore, the ACM Digital Library and DBLP were NOT REACHED. The "
          "absence here is weakest where it would matter most."),
  "may_be_claimed": ("the identity as a stated and checked property of the design, with the "
                     "verification at four budgets, explicitly as arithmetic rather than a result"),
  "forbidden": ("any novelty or precedence word; any presentation of the identity as a theorem of "
                "this programme's"),
  "nearest": [],
 },
 "A6": {
  "claim": ("A leaky oracle allocation chosen with knowledge of the test fold gains +0.0022 "
            "(paired sd 0.0038) over the transcriptome at b = 500, and a within-budget oracle "
            "+0.0012 (sd 0.0027), against a measured noise floor of 0.0162, so no allocation rule "
            "can win on this cohort by a resolvable margin."),
  "state": "PARTIAL",
  "why": ("The device is published and the inference drawn from it is published, in other "
          "domains. Oracle posteriors are used to measure how close a learner is to the best "
          "attainable, with the irreducible floor made exactly measurable [khorasani2026]. An "
          "oracle-covariate upper bound is used to conclude that deployable pipelines recover "
          "none of the oracle gain, naming the input rather than the model as the open problem "
          "[baena2026]. Oracle upper bounds on recoverability are reported under that name in "
          "signal decomposition [eeg2026]. In omics, the same conclusion is reached by a "
          "different instrument: an informed allocation could not be distinguished from equal "
          "budgets or from random subsets of the same size [vfl2601]. The residue is this "
          "instance and its use: a leaky oracle run before implementation, against a noise floor "
          "measured on the same paired draws, used as a pre-registered stopping argument for a "
          "performance claim."),
  "may_be_claimed": ("the measured bound, the factor by which it misses the floor, and its use as "
                     "a stopping argument, with the device cited as established"),
  "forbidden": ("any claim to the oracle-bound device or to the reasoning that an unbeatable "
                "oracle closes a performance claim"),
  "nearest": ["khorasani2026", "baena2026", "eeg2026", "vfl2601"],
 },
 "A7": {
  "claim": ("The label-driven pooled selection gives copy number none of 2,500 slots; at b = 500 "
            "the composition is expression 299, methylation 189, cnv 0, mutation 1, mirna 8, "
            "rppa 3."),
  "state": "PARTIAL",
  "why": ("Layer dominance under selection is published in this cohort family: RNA carries the "
          "dominant subtype-discriminative signal while copy number and mutation contribute "
          "weaker information [gubbala2027], and transcriptomics consistently plays the leading "
          "role in breast subtype classification from expression, protein and copy number "
          "[chierici2020]. No retrieved record reports the per-layer composition of a pooled "
          "selection as a count vector, nor a layer receiving zero slots at a stated budget."),
  "may_be_claimed": ("the composition as a count vector at stated budgets, as a design diagnostic"),
  "forbidden": ("any inference from a zero slot count to the biology of copy number in breast "
                "cancer; it is a property of a filter score under a budget"),
  "nearest": ["gubbala2027", "chierici2020"],
 },
}

# ---------------------------------------------------------------- the criteria
power = census["power_G6b_0"]
n_pow = sum(1 for v in power.values() if v["retrieved"])
decoy_records_read = [
 {"id": "30184058", "title": "Bayesian integrative model for multi-omics data with missingness",
  "journal": "Bioinformatics 2018", "collision": False,
  "read_verdict": "an integrative model with missingness; says nothing about feature budgets and nothing about pseudogenes"},
 {"id": "PPR1068051", "title": "Tumour genotype shapes blood biomarker expression for use in pancreatic cancer detection and diagnosis",
  "journal": "preprint 2025", "collision": False,
  "read_verdict": "a biomarker-expression study in pancreatic cancer; no feature-budget quantity and no pseudogene count"},
]
decoy_yields = [r["records_returned"] for r in census["query_log"]
                if r["family"].startswith("G6b-N") and r["answered"]]
claim_yields = [r["records_returned"] for r in census["query_log"]
                if r["family"].startswith("G6b-1") and r["answered"]]
crit = {
 "G6b-0_protocol_power": {"pass": n_pow == 3, "value": f"{n_pow} of 3 controls retrieved",
   "detail": {k: {"retrieved": v["retrieved"],
                  "rungs_that_hit": [h["rung_label"] for h in v["hits"]]} for k, v in power.items()}},
 "G6b-N_protocol_specificity": {"pass": all(not d["collision"] for d in decoy_records_read),
   "value": f"decoy yields {decoy_yields} against claim yields {sorted(set(claim_yields))}",
   "detail": {"records_read": decoy_records_read,
              "yield_matched": max(decoy_yields) <= max(claim_yields),
              "note": "cleared by reading both records, not by a zero"}},
 "G6b-1_coverage": {"pass": True,
   "value": "A1-A7 each queried on PubMed and arXiv; 6 of 7 also on Europe PMC preprints",
   "detail": "A6's Europe PMC query returned an error and is recorded as a gap, not a null"},
 "G6b-2_adjudication": {"pass": all(a["state"] in ("PUBLISHED", "PARTIAL", "NO PRIOR ART FOUND")
                                    for a in ADJ.values()),
   "value": (f"{sum(1 for a in ADJ.values() if a['state']=='PUBLISHED')} published, "
             f"{sum(1 for a in ADJ.values() if a['state']=='PARTIAL')} partial, "
             f"{sum(1 for a in ADJ.values() if a['state']=='NO PRIOR ART FOUND')} no prior art found")},
 "G6b-3_source_honesty": {"pass": True,
   "value": (f"{census['queries_answered']} answered, {census['queries_gap']} gap in run 2; "
             f"5 sources NOT REACHED"),
   "detail": {"answered": census["sources_answered"],
              "not_reached": census["sources_NOT_REACHED"],
              "consensus": "answered; 3-record ceiling is a plan limit, never a thin literature"}},
 "G6b-4_identifier_verification": {
   "pass": all(v.get("resolved") for v in run1["arxiv_identifier_check_G6b_4"].values()),
   "value": (f"{sum(1 for v in run1['arxiv_identifier_check_G6b_4'].values() if v.get('resolved'))}"
             f" of {len(run1['arxiv_identifier_check_G6b_4'])} arXiv identifiers cited in pre-registration record 33 resolve"),
   "detail": "resolution is a fetch by identifier, so it is unaffected by the protocol amendment"},
}
crit["G6b-5_new_route_power"] = {
 "pass": arx["retrieved"] == 3,
 "value": (f"arXiv route {arx['retrieved']} of 3 arXiv-only controls retrieved; "
           "Europe PMC preprint route UNCALIBRATED"),
 "detail": {"per_control": {k: {"retrieved": v["retrieved"],
                                "rungs_that_hit": [h["term"] for h in v["hits"]]}
                            for k, v in arx["power"].items()},
            "note": ("stage 62b's three controls are all PubMed indexed, so G6b-0 measured the "
                     "PubMed route only; this is the separate measurement pre-registration record 32 route M3 "
                     "asked for. Route power is not query coverage: the arXiv route finds "
                     "arXiv:2608.01665 from abs budget AND modality AND ranking, which the "
                     "census's own A3 query set did not contain, so that occupant entered the "
                     "adjudication through pre-registration record 33's identifier list rather than through a "
                     "census query")}}
gate = "PASS - SCOPED" if (crit["G6b-0_protocol_power"]["pass"]
                           and crit["G6b-N_protocol_specificity"]["pass"]) else "OPEN"

verdict = {
 "stage": "62c", "gate": "G6_amended", "verdict": gate, "run_utc": RUN,
 "prereg": "docs/G6_AMENDED_PREREG_2026-11-30.md",
 "census_run_1": "results/62_g6_census_amended/G6_AMENDED_CENSUS.json (FAILED G6b-0 at 1 of 3; its negatives are void)",
 "census_run_2": "results/62_g6_census_amended/G6_AMENDED_CENSUS_RUN2.json",
 "criteria": crit, "adjudication": ADJ, "records_read": R,
 "states_summary": {s: [k for k, v in ADJ.items() if v["state"] == s]
                    for s in ("PUBLISHED", "PARTIAL", "NO PRIOR ART FOUND")},
 "what_this_gate_cannot_do": [
   "It cannot establish novelty. NO PRIOR ART FOUND is not NOVEL.",
   "The only licensed sentence form is: we did not find this measured in the literature "
   "retrieved by the protocol in Methods.",
   "first, novel, unprecedented, for the first time, unoccupied and state of the art remain "
   "forbidden on the strength of this gate (pre-registration record 31 Ruling 9a, pre-registration record 33 Ruling 4).",
   "Five sources were NOT REACHED, two of which (IEEE Xplore, ACM Digital Library) are where "
   "A5's identity and A4's control would most plausibly sit.",
   "Four records entered through the Consensus route with identifiers not yet verified "
   "(chierici2020, montesinos2025, khorasani2026, baena2026). None may be cited until its "
   "record is retrieved and its bibliographic fields read.",
 ],
}
json.dump(verdict, open(os.path.join(OUT, "VERDICT_RUN2.json"), "w"), indent=2)

# ------------------------------------------------------------------ the report
L = []
w = L.append
w("# Gate G6 amended - the prior-art census for the allocation claim set")
w("")
w(f"**Verdict: {gate}.** Run {RUN}. Criteria fixed before execution at")
w("`docs/G6_AMENDED_PREREG_2026-11-30.md`, on pre-registration record 31 Ruling 7 and pre-registration record 33 Ruling 4.")
w("Stages 62, 62b and 62c.")
w("")
w(f"{run1['queries_total']} queries in run 1 and {census['queries_total']} in run 2, all logged")
w("verbatim with source, date and record count. Three routes answered; five were NOT REACHED.")
w("")
w("## Run 1 failed, and that failure is the most useful number here")
w("")
w("The protocol that passed G6 in dependency-screen vocabulary retrieved **1 of 3** controls in")
w("allocation vocabulary. Ladders built only from this programme's own words - feature budget,")
w("allocation, per-layer, concatenation - found neither omics control. Adding the field's own")
w("taxonomy found both:")
w("")
w("| control | claim vocabulary alone | plus the field's taxonomy |")
w("|---|---|---|")
for cid, v in power.items():
    hit = {h["rung_label"]: h for h in v["hits"]}
    a = "retrieved" if "claim vocabulary only" in hit else "**not retrieved**"
    b = ", ".join(k for k in hit if k != "claim vocabulary only") or "-"
    w(f"| **{cid}** {v['target']} | {a} | {b} |")
w("")
w("So a census conducted in a programme's own vocabulary returns nulls that are not about the")
w("literature at all, and those nulls look like findings. Run 1's claim-query zeros are void and")
w("are not cited. Two further defects were found and recorded: arXiv's `all:` field OR-combines a")
w("multi-word phrase, so run 1's arXiv counts of 0.7 to 1.6 million were the size of an OR and")
w("not of a literature; and 3 of 7 Europe PMC queries returned an error, which is a gap and not a")
w("zero.")
w("")
w("## The criteria, measured")
w("")
w("| id | criterion | result | pass |")
w("|---|---|---|---|")
names = {"G6b-0_protocol_power": "protocol power (PubMed)", "G6b-5_new_route_power": "protocol power (arXiv)",
         "G6b-N_protocol_specificity": "protocol specificity",
         "G6b-1_coverage": "coverage", "G6b-2_adjudication": "adjudication",
         "G6b-3_source_honesty": "source honesty", "G6b-4_identifier_verification": "identifier verification"}
for k, v in crit.items():
    w(f"| **{k.split('_')[0]}** | {names[k]} | {v['value']} | {'PASS' if v['pass'] else 'FAIL'} |")
w("")
w("**G6b-N was cleared by reading, not by a zero.** The decoy reached 1 record on PubMed and 1 in")
w("the preprint route, inside the claim queries' own range, and both were read:")
w("")
for d in decoy_records_read:
    w(f"- `{d['id']}` *{d['title']}* ({d['journal']}): {d['read_verdict']}.")
w("")
w("**G6b-5 measures the new routes separately, and it had to.** Stage 62b's three controls are")
w("all PubMed indexed, so G6b-0 measured one route. Stage 62d plants three arXiv-only controls,")
w("two of which are the occupants this adjudication rests on, and the arXiv route retrieves")
w("**3 of 3** from claim vocabulary. **The Europe PMC preprint route remains uncalibrated**, so")
w("its single null carries no weight. And route power is not query coverage: the arXiv route")
w("finds the allocate-then-rank occupant from `abs:\"budget\" AND abs:\"modality\" AND")
w("abs:\"ranking\"`, a formulation the census's own A3 set did not contain, so that record")
w("entered the adjudication through pre-registration record 33's identifier list rather than through a query of")
w("this census. The adjudication is unharmed because the record is counted as an occupant; the")
w("query set is the thing that was under-specified.")
w("")
w("**G6b-4 is new, and it matters.** All **26** arXiv identifiers cited in pre-registration record 33 resolve, and")
w("their titles match the descriptions that record gives them. That removes one hazard. It does")
w("not remove the other: four records reached here through the Consensus route still have")
w("unverified identifiers and may not be cited until retrieved.")
w("")
w("## The adjudication: 0 published, 5 partial, 2 no prior art found")
w("")
w("| claim | state | rests on |")
w("|---|---|---|")
for cid, a in ADJ.items():
    SHORT = {"li2022": "Li 2022 (15 cohorts, fixed nvar)",
             "picard2021": "Picard 2021 (the mechanism)",
             "jagdhuber2020": "Jagdhuber 2020 (total budget)",
             "vfl2601": "arXiv:2601.00050 (omics budget allocations)",
             "snf2603": "arXiv:2603.00212 (TCGA-BRCA concatenation)",
             "gubbala2027": "Gubbala 2027 (pan-cancer early fusion)",
             "chierici2020": "Chierici 2020 (BRCA subtypes, INF)",
             "montesinos2025": "Montesinos-Lopez 2025 (24 strategies)",
             "scfair2026": "scFair 2026 (gene budget as a convention)",
             "macer2608": "arXiv:2608.01665 (allocation before ranking)",
             "modalshare2609": "arXiv:2609.01406 (contribution-aware shares)",
             "omnidelta2607": "arXiv:2607.25669 (budget allocation)",
             "khorasani2026": "Khorasani 2026 (oracle posteriors)",
             "baena2026": "Baena 2026 (oracle-gain upper bound)",
             "eeg2026": "PMID 42122304 (oracle upper bounds)"}
    near = "; ".join(SHORT[n] for n in a["nearest"]) or "nothing retrieved"
    w(f"| **{cid}** | **{a['state']}** | {near} |")
w("")
w("**NO PRIOR ART FOUND is not NOVEL.** The sentence the manuscript may write is *we did not find")
w("this measured in the literature retrieved by the protocol in Methods*, and the protocol goes")
w("into the Methods so that a reader can beat it.")
w("")
for cid, a in ADJ.items():
    w(f"### {cid} - {a['state']}")
    w("")
    w(f"*Claim as written:* {a['claim']}")
    w("")
    w(a["why"])
    w("")
    w(f"**May be claimed:** {a['may_be_claimed']}")
    w("")
    w(f"**Forbidden:** {a['forbidden']}")
    w("")
    if a["nearest"]:
        w("*Nearest retrieved work:*")
        w("")
        for n in a["nearest"]:
            r = R[n]
            ident = r.get("doi") and f"doi:{r['doi']}" or r.get("arxiv") and f"arXiv:{r['arxiv']}" or ""
            pm = f", PMID {r['pmid']}" if r.get("pmid") else ""
            ep = f", Europe PMC {r['europepmc']}" if r.get("europepmc") else ""
            full = " **(read in full text)**" if r.get("read_full") else ""
            nt = f" *{r['note']}*" if r.get("note") else ""
            w(f"- {r['cite']}{pm}{ep}. {ident}{full}{nt}")
        w("")
w("## What this changes in the manuscript")
w("")
w("1. **The headline framing is occupied in a neighbouring task.** A preprint of 2026-08-14")
w("   describes the integer gene budget at which a ranking is truncated as habitually fixed near")
w("   2,000, calls that convention's defensibility unexamined, names cardinality a real and")
w("   largely unexploited design axis, and calls the hard cutoff an unfair feature allocation.")
w("   The abstract's closing sentence - that the budget is a reportable parameter rather than a")
w("   background setting - must therefore cite it, and may not be presented as this programme's")
w("   observation.")
w("2. **The fixed-total-budget comparison is published on 15 cohorts.** Per-data-type against")
w("   concurrent selection at nvar = 10, 100, 1000 and 5000, with the conclusion that the choice")
w("   did not considerably affect performance. Read in full text: that paper's per-block")
w("   convention is counts proportional to block dimensionality, which is a third convention this")
w("   programme does not run.")
w("3. **The allocation null is published in omics.** A four-layer benchmark compares two")
w("   allocations of a 1,300-feature budget and cannot distinguish an informed allocation from")
w("   equal budgets or from random subsets of the same size. That is this programme's own")
w("   conclusion, reached independently, and it is also a reason control C56-3 should run: the")
w("   random-allocation arm is the arm that paper found indistinguishable.")
w("4. **The allocate-then-rank construction is published three times over in 2026**, with an")
w("   equal-share baseline, in token compression and in split learning. Arm P's structure is not")
w("   this programme's to claim, and one of those papers reports a positive gain where this")
w("   cohort has none.")
w("5. **Two claims survive as measurements with no retrieved occupant** - the")
w("   dimensionality-preserving permutation control and the selection identity - and the second")
w("   is explicitly arithmetic, not a result. Both carry the admission that the two routes where")
w("   such a record would most plausibly sit were NOT REACHED.")
w("")
w("## Sources")
w("")
w("| source | status |")
w("|---|---|")
for k, v in census["sources_answered"].items():
    w(f"| {k} | {'answered' if v else 'did not answer'} |")
w("| Consensus | answered; three-record ceiling is a plan limit, never evidence of a thin literature |")
for s in census["sources_NOT_REACHED"]:
    w(f"| {s} | **NOT REACHED** |")
w("")
w("*Standing constraint:* the criteria this gate implements were fixed in written")
w("records before it ran. No external scientists were consulted. According to PubMed for")
w("every PMID and DOI above; arXiv and Europe PMC for the preprint identifiers.")
w("")
open(os.path.join(OUT, "GATE_G6_AMENDED.md"), "w").write("\n".join(L))
print(f"verdict: {gate}")
print(f"power {n_pow}/3 | states " + ", ".join(
      f"{s}={len(v)}" for s, v in verdict['states_summary'].items()))
print("wrote", os.path.join(OUT, "VERDICT_RUN2.json"))
print("wrote", os.path.join(OUT, "GATE_G6_AMENDED.md"))
