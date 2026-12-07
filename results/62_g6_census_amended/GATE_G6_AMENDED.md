# Gate G6 amended - the prior-art census for the allocation claim set

**Verdict: PASS - SCOPED.** Run 2026-11-30T11:21:51Z. Criteria fixed before execution at
`docs/G6_AMENDED_PREREG_2026-11-30.md`, on pre-registration record 31 Ruling 7 and pre-registration record 33 Ruling 4.
Stages 62, 62b and 62c.

57 queries in run 1 and 51 in run 2, all logged
verbatim with source, date and record count. Three routes answered; five were NOT REACHED.

## Run 1 failed, and that failure is the most useful number here

The protocol that passed G6 in dependency-screen vocabulary retrieved **1 of 3** controls in
allocation vocabulary. Ladders built only from this programme's own words - feature budget,
allocation, per-layer, concatenation - found neither omics control. Adding the field's own
taxonomy found both:

| control | claim vocabulary alone | plus the field's taxonomy |
|---|---|---|
| **Q1** Picard 2021 Comput Struct Biotechnol J 19:3735 | **not retrieved** | plus fusion-stage taxonomy, plus article form |
| **Q2** Li 2022 BMC Bioinformatics 23:412 | **not retrieved** | plus selection-method taxonomy, plus named estimators |
| **Q3** Jagdhuber 2020 BMC Bioinformatics 21:26 | retrieved | plus cost vocabulary, plus feature-cost phrase |

So a census conducted in a programme's own vocabulary returns nulls that are not about the
literature at all, and those nulls look like findings. Run 1's claim-query zeros are void and
are not cited. Two further defects were found and recorded: arXiv's `all:` field OR-combines a
multi-word phrase, so run 1's arXiv counts of 0.7 to 1.6 million were the size of an OR and
not of a literature; and 3 of 7 Europe PMC queries returned an error, which is a gap and not a
zero.

## The criteria, measured

| id | criterion | result | pass |
|---|---|---|---|
| **G6b-0** | protocol power (PubMed) | 3 of 3 controls retrieved | PASS |
| **G6b-N** | protocol specificity | decoy yields [1, 0, 0, 0, 0, 0, 1] against claim yields [0, 1, 2, 3, 4, 5, 9, 10, 11] | PASS |
| **G6b-1** | coverage | A1-A7 each queried on PubMed and arXiv; 6 of 7 also on Europe PMC preprints | PASS |
| **G6b-2** | adjudication | 0 published, 5 partial, 2 no prior art found | PASS |
| **G6b-3** | source honesty | 50 answered, 1 gap in run 2; 5 sources NOT REACHED | PASS |
| **G6b-4** | identifier verification | 26 of 26 arXiv identifiers cited in pre-registration record 33 resolve | PASS |
| **G6b-5** | protocol power (arXiv) | arXiv route 3 of 3 arXiv-only controls retrieved; Europe PMC preprint route UNCALIBRATED | PASS |

**G6b-N was cleared by reading, not by a zero.** The decoy reached 1 record on PubMed and 1 in
the preprint route, inside the claim queries' own range, and both were read:

- `30184058` *Bayesian integrative model for multi-omics data with missingness* (Bioinformatics 2018): an integrative model with missingness; says nothing about feature budgets and nothing about pseudogenes.
- `PPR1068051` *Tumour genotype shapes blood biomarker expression for use in pancreatic cancer detection and diagnosis* (preprint 2025): a biomarker-expression study in pancreatic cancer; no feature-budget quantity and no pseudogene count.

**G6b-5 measures the new routes separately, and it had to.** Stage 62b's three controls are
all PubMed indexed, so G6b-0 measured one route. Stage 62d plants three arXiv-only controls,
two of which are the occupants this adjudication rests on, and the arXiv route retrieves
**3 of 3** from claim vocabulary. **The Europe PMC preprint route remains uncalibrated**, so
its single null carries no weight. And route power is not query coverage: the arXiv route
finds the allocate-then-rank occupant from `abs:"budget" AND abs:"modality" AND
abs:"ranking"`, a formulation the census's own A3 set did not contain, so that record
entered the adjudication through pre-registration record 33's identifier list rather than through a query of
this census. The adjudication is unharmed because the record is counted as an occupant; the
query set is the thing that was under-specified.

**G6b-4 is new, and it matters.** All **26** arXiv identifiers cited in pre-registration record 33 resolve, and
their titles match the descriptions that record gives them. That removes one hazard. It does
not remove the other: four records reached here through the Consensus route still have
unverified identifiers and may not be cited until retrieved.

## The adjudication: 0 published, 5 partial, 2 no prior art found

| claim | state | rests on |
|---|---|---|
| **A1** | **PARTIAL** | arXiv:2603.00212 (TCGA-BRCA concatenation); Gubbala 2027 (pan-cancer early fusion); Chierici 2020 (BRCA subtypes, INF); Montesinos-Lopez 2025 (24 strategies) |
| **A2** | **PARTIAL** | Li 2022 (15 cohorts, fixed nvar); arXiv:2601.00050 (omics budget allocations); Picard 2021 (the mechanism) |
| **A3** | **PARTIAL** | arXiv:2608.01665 (allocation before ranking); arXiv:2609.01406 (contribution-aware shares); arXiv:2607.25669 (budget allocation); Li 2022 (15 cohorts, fixed nvar); scFair 2026 (gene budget as a convention) |
| **A4** | **NO PRIOR ART FOUND** | arXiv:2601.00050 (omics budget allocations) |
| **A5** | **NO PRIOR ART FOUND** | nothing retrieved |
| **A6** | **PARTIAL** | Khorasani 2026 (oracle posteriors); Baena 2026 (oracle-gain upper bound); PMID 42122304 (oracle upper bounds); arXiv:2601.00050 (omics budget allocations) |
| **A7** | **PARTIAL** | Gubbala 2027 (pan-cancer early fusion); Chierici 2020 (BRCA subtypes, INF) |

**NO PRIOR ART FOUND is not NOVEL.** The sentence the manuscript may write is *we did not find
this measured in the literature retrieved by the protocol in Methods*, and the protocol goes
into the Methods so that a reader can beat it.

### A1 - PARTIAL

*Claim as written:* Concatenating six molecular layers at 500 features per layer reaches a five-class subtype accuracy of 0.8428 against 0.8958 for the transcriptome alone under site-grouped resampling, a deficit of 0.0530 exceeding twice its draw-to-draw spread in six of six cells.

The phenomenon is published repeatedly and in this cohort. On TCGA-BRCA with n = 644, early concatenation reaches PAM50 NMI 0.175 against 0.428 for RNA alone, so a single layer beats the concatenation by a wide margin [snf2603]. On TCGA pan-cancer with 8,204 tumours, early feature fusion reaches about 0.89 accuracy and 0.84 macro-F1 against about 0.92 and 0.89 for graph-level fusion, with the paper's own ablation reporting that RNA carries the dominant subtype-discriminative signal while copy number and mutation contribute weaker information [gubbala2027]. In breast subtype classification with expression, protein and copy number, transcriptomics consistently plays the leading role [chierici2020]. Outside human oncology, several commonly used concatenation approaches did not yield consistent benefits and in some cases underperformed across 24 integration strategies [montesinos2025]. None of these reports the deficit's size with its resampling spread on a frozen six-layer cohort, and none attributes it to the per-layer budget.

**May be claimed:** the measured size of the deficit on this cohort, with its draw-to-draw spread and the six-of-six cell count, stated as a measurement in a design whose convention is declared

**Forbidden:** any wording implying that a single layer matching or beating a concatenation is itself a new observation; it is published in this cohort and pan-cancer

*Nearest retrieved work:*

- Graph-Based Multi-Omics Integration Improves Subtype Recovery and Survival Prediction Over Classical Integration Strategies in TCGA-BRCA. arXiv:2603.00212v1
- Gubbala S, Amilpur S, Dasari CM. Comput Biol Chem 2027;126:109341, PMID 42691621. doi:10.1016/j.compbiolchem.2026.109341
- Chierici M, Bussola N, Marcolini A, Francescatto M, Zandona A, Trastulla L, Agostinelli C, Jurman G, Furlanello C. Integrative Network Fusion: A Multi-Omics Approach in Molecular Profiling. Front Oncol 2020.  *retrieved through the Consensus route, which returned no volume, page or DOI; VOLUME, PAGES AND DOI ARE DELIBERATELY ABSENT and must be read off the record before this paper is cited*
- Montesinos-Lopez OA, Montesinos-Lopez A, Mosqueda-Gonzalez BA, et al. Genomic prediction powered by multi-omics data. Front Genet 2025.  *Consensus route; no volume, page or DOI was returned and none is written here; must be read off the record before citation*

### A2 - PARTIAL

*Claim as written:* At a matched total budget of 500 features the six-layer model reaches 0.9053 and the transcriptome alone 0.8958, a difference inside twice that arm's spread, so the deficit is not resolvable once the total column count is held fixed.

This is the claim the census narrows most. Holding the total feature count fixed and comparing selection pooled across blocks against selection per block is published on 15 cancer multi-omics datasets, at nvar = 10, 100, 1000 and 5000, with the conclusion that the number of selected features affects performance for many methods while whether features were selected by data type or from all data types concurrently did not considerably affect it [li2022, read in full text]. A controlled multi-omics benchmark across four layers compares two allocations of a 1,300-feature budget and reports that saliency selection with hand-set omics priors could not be distinguished from equal budgets or from random subsets of the same size at corrected p >= 0.56 [vfl2601]. The mechanism this claim explains is in the paper's own reference 47, which states that an early-fusion model spends more time learning on the omics with the biggest number of variables, that the extent is unknown, and that feature selection evens out the number of features per block [picard2021, read in full text]. The residue is the instance: the deficit measured at the conventional 500-per-layer setting on one frozen breast cohort with a five-class endpoint, and its disappearance under budget matching.

**May be claimed:** the measured instance on this cohort, and that the extent Picard et al. called unknown is measured here for one cohort and one estimator

**Forbidden:** any claim that holding the total feature count fixed is a new comparison, and any claim that the budget's effect on performance is unexamined; both are in li2022, and the allocation null is in vfl2601

*Nearest retrieved work:*

- Li Y, Mansmann U, Du S, Hornung R. BMC Bioinformatics 2022;23:412, PMID 36199022. doi:10.1186/s12859-022-04962-x **(read in full text)**
- What makes vertical federated learning work with thirteen samples? A controlled benchmark on coral thermal-stress multi-omics. arXiv:2601.00050v4
- Picard M, Scott-Boyer MP, Bodein A, Perin O, Droit A. Comput Struct Biotechnol J 2021;19:3735-46, PMID 34285775. doi:10.1016/j.csbj.2021.06.030 **(read in full text)**

### A3 - PARTIAL

*Claim as written:* The allocation rule alone spans 0.0606 at a fixed column count: the equal per-layer split of the same 500 features reaches 0.8447 against 0.9053 pooled.

The two-step structure -- assign each modality an explicit share of a fixed budget, then rank within each modality -- is published under that description, with an equal-share arm as the baseline it is measured against: allocation before ranking in token compression [macer2608], keep-ratios set from a Shapley contribution score against equal keep-ratios in split learning [modalshare2609], and skill-driven budget allocation for token compression [omnidelta2607]. In omics, the per-block convention of counts proportional to block dimensionality is in li2022's Methods, verified by reading: for separate selection the numbers of selected features per data type were set proportional to the total of the numbers of features in all data types. So this programme's arm E (equal) and arm P (pooled) are two of at least four conventions in print, and the comparison between per-block and pooled selection at a fixed budget is published. Separately, the framing itself is occupied in a neighbouring task: the integer gene budget at which a ranking is truncated is described as habitually fixed near 2,000, as a convention whose defensibility has not been examined systematically, with cardinality called a real and largely unexploited design axis and the hard cutoff called an unfair feature allocation [scfair2026].

**May be claimed:** the measured span between two named conventions at a fixed column count on this cohort, reported together with A6, which says the span is not exploitable by any allocation rule here

**Forbidden:** any claim to the allocate-then-rank construction, to the equal-share baseline, or to the observation that the budget is an unexamined convention; all three are published. Any superiority wording for arm P: stage 56's test is one-sided non-inferiority and cannot return it

*Nearest retrieved work:*

- Allocation Before Ranking: Decoupled Token Compression for OmniLLMs (Macer). arXiv:2608.01665
- Contribution-Aware Bandwidth Allocation for Multimodal Split Learning (ModalShare). arXiv:2609.01406
- OmniDelta: Skill-Driven Budget Allocation for Token Compression in OmniLLMs. arXiv:2607.25669
- Li Y, Mansmann U, Du S, Hornung R. BMC Bioinformatics 2022;23:412, PMID 36199022. doi:10.1186/s12859-022-04962-x **(read in full text)**
- scFair: Geometry-Aware Gene Budgets and Same-Rank Extension for Highly Variable Gene Selection, Europe PMC PPR1298812. doi:10.64898/2026.08.08.743679

### A4 - NO PRIOR ART FOUND

*Claim as written:* Replacing the 2,500 added columns with permuted copies that preserve dimensionality and every marginal distribution reproduces the deficit at 0.8295, while reducing the added columns' mean label association from 10.3210 to 0.9682, inside a label-permuted null of 0.8379 to 1.1314.

No retrieved record applies a dimensionality-preserving, marginal-preserving column permutation of the ADDED layers as a control for an integration deficit. The nearest retrieved work runs end-to-end label-permutation tests in the same multi-omics benchmark setting [vfl2601], which is a different permutation answering a different question. Permutation controls as a family are standard and this programme claims no credit for them. Recorded limit: the two routes most likely to hold a methods note of this kind, IEEE Xplore and the ACM Digital Library, were NOT REACHED.

**May be claimed:** the control and its result, with the sentence form 'we did not find this control reported for an integration deficit in the literature retrieved by the protocol in Methods'

**Forbidden:** first, novel, unprecedented, for the first time

*Nearest retrieved work:*

- What makes vertical federated learning work with thirteen samples? A controlled benchmark on coral thermal-stress multi-omics. arXiv:2601.00050v4

### A5 - NO PRIOR ART FOUND

*Claim as written:* Because the ANOVA-F score is per column and invariant to the preparation's per-column affine transform, pooled global top-b selection equals per-layer top-a_l selection exactly when a_l is the pooled composition; symmetric difference 0 at b = 500, 1000, 2000 and 3000.

Nothing was retrieved on any route that states the identity. It is an elementary consequence of a per-column score and this programme claims no mathematical credit for it; it is reported because it makes the arm P versus arm E comparison interpretable, by showing that the pooled arm is a member of the per-layer family rather than a different kind of method. Recorded limit, and it bears directly on this claim: a result of this shape would most plausibly sit in the machine-learning proceedings, and IEEE Xplore, the ACM Digital Library and DBLP were NOT REACHED. The absence here is weakest where it would matter most.

**May be claimed:** the identity as a stated and checked property of the design, with the verification at four budgets, explicitly as arithmetic rather than a result

**Forbidden:** any novelty or precedence word; any presentation of the identity as a theorem of this programme's

### A6 - PARTIAL

*Claim as written:* A leaky oracle allocation chosen with knowledge of the test fold gains +0.0022 (paired sd 0.0038) over the transcriptome at b = 500, and a within-budget oracle +0.0012 (sd 0.0027), against a measured noise floor of 0.0162, so no allocation rule can win on this cohort by a resolvable margin.

The device is published and the inference drawn from it is published, in other domains. Oracle posteriors are used to measure how close a learner is to the best attainable, with the irreducible floor made exactly measurable [khorasani2026]. An oracle-covariate upper bound is used to conclude that deployable pipelines recover none of the oracle gain, naming the input rather than the model as the open problem [baena2026]. Oracle upper bounds on recoverability are reported under that name in signal decomposition [eeg2026]. In omics, the same conclusion is reached by a different instrument: an informed allocation could not be distinguished from equal budgets or from random subsets of the same size [vfl2601]. The residue is this instance and its use: a leaky oracle run before implementation, against a noise floor measured on the same paired draws, used as a pre-registered stopping argument for a performance claim.

**May be claimed:** the measured bound, the factor by which it misses the floor, and its use as a stopping argument, with the device cited as established

**Forbidden:** any claim to the oracle-bound device or to the reasoning that an unbeatable oracle closes a performance claim

*Nearest retrieved work:*

- Beyond the Loss Curve: Scaling Laws, Active Learning, and the Limits of Learning from Exact Posteriors.  *Consensus route; arXiv identifier not yet verified*
- Measuring the Predictability of Beam-Level 5G Traffic: How Far Can Zero-Shot Foundation Models Go? MobiHoc 2026.  *Consensus route; identifiers not yet verified*
- Oracle Upper Bounds on Clean-EEG Recoverability from Single-Channel Decompositions Under EOG/EMG Contamination. Sensors 2026, PMID 42122304. 
- What makes vertical federated learning work with thirteen samples? A controlled benchmark on coral thermal-stress multi-omics. arXiv:2601.00050v4

### A7 - PARTIAL

*Claim as written:* The label-driven pooled selection gives copy number none of 2,500 slots; at b = 500 the composition is expression 299, methylation 189, cnv 0, mutation 1, mirna 8, rppa 3.

Layer dominance under selection is published in this cohort family: RNA carries the dominant subtype-discriminative signal while copy number and mutation contribute weaker information [gubbala2027], and transcriptomics consistently plays the leading role in breast subtype classification from expression, protein and copy number [chierici2020]. No retrieved record reports the per-layer composition of a pooled selection as a count vector, nor a layer receiving zero slots at a stated budget.

**May be claimed:** the composition as a count vector at stated budgets, as a design diagnostic

**Forbidden:** any inference from a zero slot count to the biology of copy number in breast cancer; it is a property of a filter score under a budget

*Nearest retrieved work:*

- Gubbala S, Amilpur S, Dasari CM. Comput Biol Chem 2027;126:109341, PMID 42691621. doi:10.1016/j.compbiolchem.2026.109341
- Chierici M, Bussola N, Marcolini A, Francescatto M, Zandona A, Trastulla L, Agostinelli C, Jurman G, Furlanello C. Integrative Network Fusion: A Multi-Omics Approach in Molecular Profiling. Front Oncol 2020.  *retrieved through the Consensus route, which returned no volume, page or DOI; VOLUME, PAGES AND DOI ARE DELIBERATELY ABSENT and must be read off the record before this paper is cited*

## What this changes in the manuscript

1. **The headline framing is occupied in a neighbouring task.** A preprint of 2026-08-14
   describes the integer gene budget at which a ranking is truncated as habitually fixed near
   2,000, calls that convention's defensibility unexamined, names cardinality a real and
   largely unexploited design axis, and calls the hard cutoff an unfair feature allocation.
   The abstract's closing sentence - that the budget is a reportable parameter rather than a
   background setting - must therefore cite it, and may not be presented as this programme's
   observation.
2. **The fixed-total-budget comparison is published on 15 cohorts.** Per-data-type against
   concurrent selection at nvar = 10, 100, 1000 and 5000, with the conclusion that the choice
   did not considerably affect performance. Read in full text: that paper's per-block
   convention is counts proportional to block dimensionality, which is a third convention this
   programme does not run.
3. **The allocation null is published in omics.** A four-layer benchmark compares two
   allocations of a 1,300-feature budget and cannot distinguish an informed allocation from
   equal budgets or from random subsets of the same size. That is this programme's own
   conclusion, reached independently, and it is also a reason control C56-3 should run: the
   random-allocation arm is the arm that paper found indistinguishable.
4. **The allocate-then-rank construction is published three times over in 2026**, with an
   equal-share baseline, in token compression and in split learning. Arm P's structure is not
   this programme's to claim, and one of those papers reports a positive gain where this
   cohort has none.
5. **Two claims survive as measurements with no retrieved occupant** - the
   dimensionality-preserving permutation control and the selection identity - and the second
   is explicitly arithmetic, not a result. Both carry the admission that the two routes where
   such a record would most plausibly sit were NOT REACHED.

## Sources

| source | status |
|---|---|
| pubmed | answered |
| arxiv | answered |
| epmc | answered |
| Consensus | answered; three-record ceiling is a plan limit, never evidence of a thin literature |
| Scopus | **NOT REACHED** |
| Web of Science | **NOT REACHED** |
| IEEE Xplore | **NOT REACHED** |
| ACM Digital Library | **NOT REACHED** |
| DBLP | **NOT REACHED** |

*Standing constraint:* the criteria this gate implements were fixed in written
records before it ran. No external scientists were consulted. According to PubMed for
every PMID and DOI above; arXiv and Europe PMC for the preprint identifiers.
