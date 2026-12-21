# Step 6 · Characterisation of the meta-analysed mQTLs

Adds genomic features to each meta-analysed mQTL (present in both cohorts) and summarises them with tables and plots, for each meta-analysis (`mp`, `cp`, `m`) and for all, suggestive (P ≤ 5e-8) and Bonferroni (P ≤ 1.2e-14) mQTLs.

![Step 6](../../images/step6_characterisation.png)

## Scripts

| Script | What it does | mQTLs |
| :--- | :--- | :--- |
| `1_Get_Genomic_Features.R` | Renames GWAMA columns, splits SNP and CpG, removes chr X SNPs, annotates CpGs (EPIC hg19), classifies by distance, flags suggestive and Bonferroni → `mqtl_meta_charact_{mp,cp,m}.rds` | all |
| `2_Get_Summary_Tables.R` | N mQTLs, unique CpGs and unique SNPs, overall and per mQTL type | all |
| `3_Chromosome_Distribution.R` | Unique CpGs and SNPs per chromosome | all |
| `4_Effect_by_mQTLs_type.R` | Box plots of \|effect\| per mQTL type | all |
| `5_Manhattan_by_mQTL_type.R` | Manhattan plots coloured by mQTL type (by position and stacked) | all |
| `6_Distance_Histogram.R` | Histograms of the signed SNP–CpG distance (±2.5, 5, 10 Mb) | `cis_long`, `trans_s` |
| `7_Effect_vs_Distance.R` | Effect size against SNP–CpG distance | `cis_long`, `trans_s` |
| `8_logPval_vs_Distance.R` | −log10(P) against SNP–CpG distance | `cis_long`, `trans_s` |
| `9_Log_Pval_vs_Distance_by_chr.R` | As script 8, per chromosome | `cis_long`, `trans_s` |

Scripts 2–9 all read the output of script 1 and can run in any order. Outputs are written to subfolders of `results/6_Charact_Meta_mQTLs/`.

## mQTL types

| Type | Definition |
| :--- | :--- |
| `cis_long` | same chromosome, 0.5–2 Mb (pairs < 0.5 Mb were removed in Step 2) |
| `trans_s` | same chromosome, > 2 Mb |
| `trans_d` | different chromosomes (no distance) |

Main columns added: `snp`, `snp_chr`, `snp_pos`, `cpg`, `cpg_chr`, `cpg_pos`, `cpg_gene`, `same_chr`, `mqtl_dist`, `mqtl_type`, `pval_sug`, `pval_bn`.

![mQTL types by SNP–CpG distance](../../images/step6_mqtl_types.png)
