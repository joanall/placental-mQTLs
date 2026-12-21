# Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)

Code for the identification and characterisation of **trans fetal** and **maternal** placental DNA methylation quantitative trait loci (mQTLs), meta-analysed across two Spanish birth cohorts, **BiSC** and **INMA**.

- **Fetal mQTLs**: the child's genotype is associated with methylation at a CpG in the child's own placenta (same genome).
- **Maternal mQTLs**: the mother's genotype is associated with methylation in her child's placenta. These can only act across the maternal–fetal interface, so they are tested against the fetal genotype in mutually adjusted models (Step 8).

![What is an mQTL](images/00_what_is_an_mqtl.png)

## Workflow

![Pipeline overview](images/00_overview.png)

The pipeline follows the GoDMC2 protocol, adapted to placenta and to mother–child pairs. Cohort-level analyses (Steps 1–4) are run in each cohort; Steps 5 onwards use the meta-analysed results.

| Step | Folder | What it does |
| :--- | :--- | :--- |
| 0 | [`0_Get_Data_BiSC`](script/0_Get_Data_BiSC) | BiSC only: links genotype and placental DNAm IDs and builds the 4 analysis subsets |
| 1 | [`1_Get_Input_Data`](script/1_Get_Input_Data) | Genetic PCs, DNAm rank-normal transformation, DNAm PCs, covariate files, Table 1 |
| 2 | [`2_Get_cohort_mQTLs`](script/2_Get_cohort_mQTLs) | Cohort-level trans mQTLs with TensorQTL |
| 3 | [`3_Analyse_cohort_mQTLs`](script/3_Analyse_cohort_mQTLs) | Exploratory summaries of the BiSC results (not used downstream) |
| 4 | [`4_EasyQC2_cohort_mQTLs`](script/4_EasyQC2_cohort_mQTLs) | Quality control and harmonisation to HRC r1.1 with EasyQC2 |
| 5 | [`5_Get_meta_mQTLs`](script/5_Get_meta_mQTLs) | Fixed-effects meta-analysis BiSC + INMA with GWAMA |
| 6 | [`6_Characterization_meta_mQTLs`](script/6_Characterization_meta_mQTLs) | Genomic features, mQTL types, summary tables and plots |
| 7a | [`7_Maternal_Annotation`](script/7_Maternal_Annotation) | SNP (FUMA) and CpG annotation of the suggestive maternal mQTLs |
| 7b | [`7_Fetal_Annotation`](script/7_Fetal_Annotation) | SNP (FUMA) and CpG annotation of the suggestive fetal mQTLs |
| 8 | [`8_Maternal_Effects_Analysis`](script/8_Maternal_Effects_Analysis) | Candidate maternal mQTLs, mutually adjusted models, meta-analysis and definition of true maternal mQTLs |
| 9 | [`9_Downstream_Maternal_mQTLs`](script/9_Downstream_Maternal_mQTLs) | Loci, genes, TF enrichment, eFORGE and EWAS Catalog for the true maternal mQTLs |
| 10 | [`10_Downstream_Trans_Fetal_mQTLs`](script/10_Downstream_Trans_Fetal_mQTLs) | Trans fetal hotspots: candidate regions, genes (HPA), eFORGE / eFORGE-TF, Enrichr |

Each folder has its own README with the scripts in run order, their inputs and outputs, and the workflow figure of that step.

## Study design

| | BiSC | INMA |
| :--- | :--- | :--- |
| Mother–child pairs | 427 | 337 |
| Maternal genotypes | Blood (12 / 32 weeks or delivery) | Blood (pregnancy) |
| Child genotypes | Cord blood, placenta, blood or saliva | Cord blood or placenta |
| Placental DNAm | Chorionic villi | Chorionic plate |

Genotypes: Illumina GSA array, HRC imputation (GRCh37). DNAm: Illumina EPIC v1 array (hg19).

**Analysis subsets**

| Subset | Genotypes | Placental DNAm | BiSC N |
| :--- | :--- | :--- | :--- |
| `mp` | paired mothers | their child's placenta | 427 |
| `cp` | paired children | own placenta | 427 |
| `m` | all mothers | their child's placenta | 527 |
| `c` | all children | own placenta | 463 |

**Meta-analyses** (Step 5): `mp` (paired mothers), `cp` (paired children) and `m` (BiSC all mothers + INMA paired mothers).

## Models and thresholds

Cohort-level model (TensorQTL, Step 2), for every SNP–CpG pair:

```
DNAm (RNT) ~ SNP + sex + 6 placental cell types + gPC1-5 + mPC1-5
```

Associations with P ≤ 1e-5 are kept, and cis pairs (SNP within 0.5 Mb of the CpG) are removed.

Mutually adjusted model for candidate maternal mQTLs (Step 8), in mother–child pairs:

```
DNAm (RNT) ~ SNP_mother + SNP_child + sex + 6 placental cell types + gPC1-5 + mPC1-5
```

| Term | Definition |
| :--- | :--- |
| Suggestive | P ≤ 5e-8 |
| Bonferroni | P ≤ 1.2e-14 = 0.05 / (5,075,839 SNPs × 790,664 CpGs) |
| `cis_long` | same chromosome, 0.5–2 Mb |
| `trans_s` | same chromosome, > 2 Mb |
| `trans_d` | different chromosomes |

The thresholds are defined once in `script/00_functions.R` (`p_sugg`, `p_bonf`).

## Repository structure

```
placental-mQTLs/
├── README.md
├── images/                      # workflow figures used in the READMEs
└── script/
    ├── 00_functions.R           # shared thresholds and helper functions
    ├── 00_template_plot.R       # colour palettes and plot helpers
    ├── 00_template_format.R     # script template
    ├── 0_Get_Data_BiSC/
    ├── 1_Get_Input_Data/
    ├── ...
    └── 10_Downstream_Trans_Fetal_mQTLs/
```

Scripts are run from the project root (they `source("script/00_functions.R")`), and read from `db/` and write to `results/`. **Data and results are not included in this repository.**

Colours used across all figures: maternal `#CC4C02` (orange), fetal `#2166AC` (blue), defined in `00_template_plot.R`.

## Software

- **R** with, among others: `data.table`, `ggplot2`, `minfi`, `IlluminaHumanMethylationEPICanno.ilm10b4.hg19`, `GenomicRanges`, `rtracklayer`, `missMethyl`, `msigdbr`, `enrichR`, `circlize`, `tableone`, `writexl`, `readxl`, `pgenlibr`
- **PLINK 2**: genotype filtering, LD pruning, PCA, GWAS of the DNAm PCs
- **TensorQTL** (Python, `torch`, `pandas`): cohort-level mQTLs (Step 2)
- **EasyQC2** 1.1.2: cohort-level QC (Step 4)
- **GWAMA**: meta-analysis (Steps 5 and 8)
- **Web tools**: FUMA SNP2GENE (Step 7), eFORGE v2.0 and eFORGE-TF (Steps 9–10), UniProt and Human Protein Atlas APIs (Steps 9–10), EWAS Catalog (Step 9)

Installation notes for TensorQTL, EasyQC2 and GWAMA are in the READMEs of Steps 2, 4 and 5.

## Contributors

Maintainer: Joana Llauradó (joana.llaurado@isglobal.org), ISGlobal.

BiSC (ISGlobal): Mariona Bustamante, Joana Llauradó, Abril Garrido.
INMA: Itziar González Moro, Nora Fernández, José Ramón Bilbao.

Parts of the code are adapted from scripts by Itziar González and Nora Fernández.
