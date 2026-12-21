# Step 5 · Meta-analysis BiSC + INMA (GWAMA)

Fixed-effects inverse-variance meta-analysis of the EasyQC2-cleaned cohort results with GWAMA (`-qt`). Both cohorts were harmonised against HRC in Step 4, so each mQTL has the same ID (`QTL = CpG_CPAID`) and the same effect allele (HRC ALT) in both.

| Meta-analysis | BiSC | INMA |
| :--- | :--- | :--- |
| `mp` | paired mothers | paired mothers |
| `cp` | paired children | paired children |
| `m` | all mothers | paired mothers (all INMA mothers are paired) |

![Step 5](../../images/step5_meta_analysis_gwama.png)

## Scripts

| Script | What it does | Main output (in `results/5_Meta_mQTLs/{mp,cp,m}/`) |
| :--- | :--- | :--- |
| `1_EasyQC_to_GWAMA_Format.R` | Formats the cleaned BiSC and INMA results as GWAMA study files (`MARKERNAME`, `EA`, `NEA`, `EAF`, `BETA`, `SE`, `P`, `N`) | `bisc_mQTLs_gwamaf_*.txt`, `inma_mQTLs_gwamaf_*.txt` |
| `2_Run_GWAMA.R` | Writes the file list and runs GWAMA; keeps the mQTLs present in both cohorts | `mqtl_meta_*.out`, `mqtl_meta_*.rds`, logs |
| `3_QC_Meta.R` | Distributions of beta, SE, −log10(P), Q-test P and I², for all and Bonferroni mQTLs; direction agreement between cohorts | `qc/qc_*.png / .pdf` |
| `4_QC_Shadow_Meta.R` | Shadow analysis: compares the meta-analyses run independently at BiSC and INMA (betas and −log10(P)) | `corrplot_*_metas_*.png` |
| `x_Get_VennPlot.R`, `xx_Get_SumTab_N_mQTLs.R` | Exploratory | – |

## Notes

- Bonferroni threshold: 0.05 / (5,075,839 SNPs × 790,664 CpGs) = **1.2e-14**.
- Each cohort only reported associations with P ≤ 1e-5, so meta-analysis P-values are not expected to be uniform; QQ plots and genomic inflation (λ) are not meaningful here.

## Installing GWAMA

```bash
conda activate mqtl_env
conda install -c bioconda -c conda-forge gwama
which GWAMA
```

Citation: Mägi R, Morris AP. GWAMA: software for genome-wide association meta-analysis. *BMC Bioinformatics* 2010, 11:288.

![How GWAMA pools one mQTL](../../images/step5_gwama_pooling.png)
