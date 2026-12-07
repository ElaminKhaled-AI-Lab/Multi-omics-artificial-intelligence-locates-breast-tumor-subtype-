# Data sources

Every input to this pipeline is public human data obtained from an existing repository. No new
data were generated. None of the raw matrices are redistributed here. What this repository carries
is the analysis code, the configuration that resolves each path, the per-stage JSON artifacts, and
the derived source data in comma-separated form.

Paths are resolved in one place. `config/paths.json` names the local directory for each source and
the file name the pipeline expects inside it. Point those keys at your own copies of the files
below and the stages read them without further edits.

## External datasets the pipeline reads

| Dataset | What it provides | Route obtained through | Redistributed here |
|---|---|---|---|
| TCGA-BRCA molecular matrices and clinical supplement | Gene expression, DNA methylation, copy number, somatic mutation, microRNA expression, reverse-phase protein array, clinical fields, survival follow-up | UCSC Xena GDC hub, which redistributes Genomic Data Commons data | No |
| GENCODE v36 gene probemap | Gene identifier to symbol mapping for the expression matrix | UCSC Xena, resolved through the preceding project's reference directory | No |
| PanCanAtlas molecular subtype table | The five-class PAM50 call used as the primary endpoint | Supplied as `TCGASubtype.20170308.tsv.gz`, pinned by checksum before any model is fitted | No |
| METABRIC breast cohort | Independent three-layer cohort: microarray expression, discrete gene-level copy number, 173-gene targeted mutation panel, clinical patient file | cBioPortal study export | No |
| DepMap 24Q4 | Cell line model annotation, CRISPR gene effect, protein-coding expression | DepMap release files, md5-verified against the figshare manifest | No |
| DEMETER2 2020 | RNA interference gene dependency scores, their posterior standard deviations, short-hairpin mapping, sample information | figshare 6025238 v6 | No |
| gnomAD v2.1.1 loss-of-function metrics | LOEUF, read from the `oe_lof_upper` column | gnomAD release file `gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz` | No |
| Collins et al. 2022 rare copy-number resource | pHaplo and pTriplo dosage sensitivity scores, and the gene features matrix | `Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz` and `Collins_rCNV_2022.gene_features_matrix.tar.gz` | No |
| Hart reference gene sets | Core-essential (`CEGv2.txt`) and non-essential (`NEGv1.txt`) anchors for per-line cross-screen calibration | Published supplementary gene lists | No |
| Confounder block | Absolute copy number per gene, guide map, damaging somatic mutation matrix, protein-coding paralogue table, HGNC complete set | DepMap release files, Ensembl BioMart, HGNC | No |
| GSE132080 | Graded-knockdown CRISPR interference series: single-guide barcodes with growth phenotypes, and the single-cell matrix | Gene Expression Omnibus | No |
| GENCODE human transcript FASTA and UniProt human proteome | Reference transcriptome and reviewed protein sequences for the sequence screen | Held in the preceding project's read-only reference directory | No |
| Preceding project's harmonized matrices | Four of the six TCGA layers, read by index map rather than rebuilt | Local results tree of the preceding project | No |

Two further cBioPortal archives are named in `config/paths.json` under `external`, a CPTAC breast
export and `breast_msk_2018`. No stage in this release reads either one.

## Where each source is expected

### TCGA-BRCA from the UCSC Xena GDC hub

Download the GDC TCGA Breast Cancer (BRCA) cohort files from the Xena GDC hub and place them in
one directory, then set `tcga_source_dir` in `config/paths.json` to it. The `layers` block in that
file gives the expected file name for each layer:

| Layer | Expected file name |
|---|---|
| Gene expression, TPM | `TCGA-BRCA.star_tpm.tsv.gz` |
| Gene expression, counts | `TCGA-BRCA.star_counts.tsv.gz` |
| DNA methylation, 450k | `brca_TCGA-BRCA.methylation450.tsv` |
| DNA methylation, 27k | `TCGA-BRCA.methylation27.tsv.gz` |
| Copy number, gene-level ASCAT3 | `TCGA-BRCA.gene-level_ascat3.tsv.gz` |
| Copy number, gene-level ABSOLUTE | `TCGA-BRCA.gene-level_absolute.tsv.gz` |
| Copy number, allele-level ASCAT3 | `TCGA-BRCA.allele_cnv_ascat3.tsv.gz` |
| Somatic mutation | `TCGA-BRCA.somaticmutation_wxs.tsv.gz` |
| MicroRNA expression | `TCGA-BRCA.mirna.tsv.gz` |
| Reverse-phase protein array | `TCGA-BRCA.protein.tsv.gz` |
| Clinical supplement | `TCGA-BRCA.clinical.tsv.gz` |
| Survival follow-up | `TCGA-BRCA.survival.tsv.gz` |
| Gene probemap | `gencode.v36.annotation.gtf.gene.probemap` |

The underlying data are GDC TCGA-BRCA. The route was Xena rather than a direct download from the
Genomic Data Commons. No Xena dataset accession and no retrieval date are recorded for that
transfer, so neither is stated here.

The same cohort directory also holds a chromatin accessibility peak matrix,
`brca_brca_peak_Log2Counts_dedup`, which the inventory stage records. It is not one of the six
layers the analyses use.

Receptor status by immunohistochemistry is absent from the GDC-hub clinical file. The
configuration records that absence rather than substituting a proxy.

### PanCanAtlas subtype table

Place `TCGASubtype.20170308.tsv.gz` at `results/02_acquire/pancan_subtype/`. The pipeline asserts
its md5, `b1d07433e6009878ef2d3a14526535cb`, in code before any model is fitted; its sha256 is
`fa8f77e8b1075805befb6b39c0196b66c588c97fcb057d8ab1a2e321c6041975`. The label rule is to take
`Subtype_Selected` rows beginning `BRCA.` with sample-type code 01, mapping `BRCA.X` to `BRCA_X`.
On the harmonized 528-patient cohort this labels all 528 with no label conflicts.

An earlier file, `brca_pam50_full.tsv`, is deprecated as a label source. Its 981 label values are
identical to the PanCanAtlas table, with 0 mismatches of 981. It silently drops 116 of the 1,097
BRCA primary tumors in that source, by a rule no file on disk reproduces. The drop is not
subtype-selective, with chi-square 4.2325 and p = 0.3755.

### METABRIC through cBioPortal

Download the METABRIC breast study from cBioPortal and keep the export directory read-only to this
pipeline. Stage 80 reads four files from it and writes nothing there:
`data_mrna_illumina_microarray.txt`, `data_cna.txt`, `data_mutations.txt` and
`data_clinical_patient.txt`.

After the join this cohort supplies 1,756 patients carrying all three layers, a sequenced mutation
panel and an intrinsic-subtype call inside the five classes the primary endpoint uses. Expression
is an Illumina HT-12 microarray over 20,384 gene symbols, after 219 duplicated symbols were
dropped. Copy number is a discrete Affymetrix SNP 6.0 gene-level call from minus two to plus two
over 22,542 symbols, with 2 duplicates dropped. Mutation is the 173-gene panel reduced to a binary
coding-event indicator, after 4,089 non-coding rows were dropped. No patient identifier is shared
with the primary cohort.

Both pre-registered bars fail on this cohort. The allocation span exceeded the noise floor at one
of four budgets where the bar required three. The concatenation deficit reversed sign, sitting
0.0051 and 0.0052 below the two comparison arms at 3,000 features. On the secondary partition
grouped by the cohort's own batch field, no budget's span exceeded the floor. This cohort is not a
validation of the six-layer result and is not written as one anywhere. Three layers are not six,
and the assay platform, the gene space, the subtype call's derivation and the patient population
all differ.

### DepMap 24Q4

Place the release files at `results/02_acquire/depmap_24Q4/`. Three are verified by md5 against
the figshare manifest:

| File | md5 |
|---|---|
| `Model.csv` | `675210d17675f3517b0ce39a3c274f16` |
| `CRISPRGeneEffect.csv` | `6edf7ade09b9b34199210b559d4745d3` |
| `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | `71794802b750ce77c422dad0720a40af` |

`CRISPRInferredGuideEfficacy.csv`, `README.txt` and `RELEASE.json` are also present. That
directory carries its own `PROVENANCE.json`. DepMap mutation and fusion tables are not acquired,
which the configuration records as a partially open gap rather than a closed one.

### DEMETER2 RNA interference scores

Place the DEMETER2 2020 release, figshare 6025238 v6, at `results/02_acquire/demeter2_rnai/`. It
supplies gene dependency scores, their posterior standard deviations, short-hairpin mapping and
sample information. It is a different screening era from CRISPR 24Q4, and every stage that uses
both declares that in its output.

### Dosage sensitivity baselines

Place both files at `results/02_acquire/baselines_dosage/`:

| File | Provides | Citation |
|---|---|---|
| `gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz` | LOEUF, from column `oe_lof_upper` | Karczewski et al. 2020, DOI 10.1038/s41586-020-2308-7 |
| `Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz` | pHaplo and pTriplo | Collins et al. 2022, DOI 10.1016/j.cell.2022.06.036 |

The Collins scores are autosomal only. A gene without a score is uncovered, not unconstrained, and
the stages that read it hold that distinction.

### Reference gene sets

Place `CEGv2.txt` and `NEGv1.txt` at `results/02_acquire/reference_genesets/`. They are the
external anchors for per-line cross-screen calibration, from Hart et al. 2017 G3,
DOI 10.1534/g3.117.041277, and Hart et al. 2014 Molecular Systems Biology,
DOI 10.15252/msb.20145216.

### Confounder block

Place these at `results/02_acquire/confounders/`: `OmicsAbsoluteCNGene.csv`, `AvanaGuideMap.csv`,
`OmicsSomaticMutationsMatrixDamaging.csv`, `Collins_rCNV_2022.gene_features_matrix.tar.gz`,
`ensembl_paralogs_pc.tsv` and `hgnc_complete_set.txt`.

Use the protein-coding paralogue table, `ensembl_paralogs_pc.tsv`. A first BioMart query returned
only non-coding RNA families and zero paralogues for TP53, CDK4, MTOR and ALDOA. That failed file
is retained with its note rather than deleted, so the failure stays visible.

### GSE132080

Place the Gene Expression Omnibus series at `results/02_acquire/jost2020_GSE132080/`. The stages
read `GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz`, `GSE132080_10X_genes.tsv.gz`,
`GSE132080_10X_barcodes.tsv.gz`, `GSE132080_cell_identities.csv.gz` and
`GSE132080_10X_matrix.mtx.gz`. The source is Jost et al. 2020, DOI 10.1038/s41587-019-0387-5. The
single-cell matrix is 336 MB.

### Sequence reference files

The sequence screen reads three files from the preceding project's reference directory, which it
opens for reading only. They are `reference/transcriptome.fa.gz`, the GENCODE human transcript
FASTA; `reference/tx2gene.tsv`, the transcript to gene to symbol map; and
`reference/human_proteome.fasta.gz`, the UniProt human proteome.

### Matrices reused from the preceding project

Four of the six TCGA layers were built by a preceding project and are read here by index map
rather than rebuilt, which avoids copying 1.9 GB of data. Only the microRNA and protein matrices
are built by the analyses reported here. The `project1_reuse` block in `config/paths.json` names
what is read: `results/01_cohort/availability_matrix.tsv`,
`results/01_cohort/cohort_definition.json`, the matrices directory `results/03_matrices`, and the
reference directory holding the gene probemap.

## What is not here

No raw matrix is redistributed in this repository. Fetch each from its own source under that
source's own terms. The sizes below are the byte counts the inventory and preparation stages
recorded for the files they read, in `results/00_inventory/inventory.json` and
`results/80_metabric_external/METABRIC_PREPARE.json`.

| File | Bytes | Source |
|---|---:|---|
| `brca_TCGA-BRCA.methylation450.tsv` | 5,433,038,070 | UCSC Xena GDC hub |
| `data_mrna_illumina_microarray.txt` | 689,254,846 | cBioPortal, METABRIC |
| `TCGA-BRCA.star_tpm.tsv.gz` | 342,300,776 | UCSC Xena GDC hub |
| `brca_brca_peak_Log2Counts_dedup` | 296,884,515 | UCSC Xena GDC hub |
| `data_cna.txt` | 106,059,806 | cBioPortal, METABRIC |
| `TCGA-BRCA.gene-level_ascat3.tsv.gz` | 7,195,578 | UCSC Xena GDC hub |
| `TCGA-BRCA.mirna.tsv.gz` | 6,223,763 | UCSC Xena GDC hub |
| `data_mutations.txt` | 4,023,586 | cBioPortal, METABRIC |
| `TCGA-BRCA.somaticmutation_wxs.tsv.gz` | 2,454,755 | UCSC Xena GDC hub |
| `TCGA-BRCA.protein.tsv.gz` | 1,826,852 | UCSC Xena GDC hub |
| `data_clinical_patient.txt` | 408,387 | cBioPortal, METABRIC |
| `TCGA-BRCA.survival.tsv.gz` | 9,958 | UCSC Xena GDC hub |

Also absent: the DepMap 24Q4 and DEMETER2 releases, the gnomAD and Collins baseline files, the
Hart gene sets, and the confounder block. Absent too are the GSE132080 series, the GENCODE
transcript FASTA, the UniProt proteome, the PanCanAtlas subtype table, and the preceding project's
1.9 GB of harmonized matrices. Each is listed above with the directory the pipeline expects it in.
