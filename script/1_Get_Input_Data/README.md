# Step 1 · Input data

Prepares the three inputs TensorQTL needs, for each subset (`mp`, `cp`, `m`, `c`), with participants identified by `FID_IID` in the same order in all three:

- Placental DNAm in BED format (CpGs × samples), rank-normal transformed (RNT1)
- Genotypes in PLINK 2 format (`.pgen/.pvar/.psam`, from Step 0)
- Covariates (samples × covariates): sex, 6 placental cell types, gPC1–5 and mPC1–5

![Step 1a](../../images/step1a_input_data.png)

## Scripts

| Script | What it does | Main output |
| :--- | :--- | :--- |
| `1_Get_gPCs.R` | Genetic PCs per subset with PLINK 2: LD pruning (`--indep-pairwise 50 5 0.2`) and PCA (`--pca 20`) on autosomes | `*_pca.eigenvec`, `*_pca.eigenval` |
| `2_Add_gPCs_to_Pheno.R` | Adds gPC1–5 to the covariate data, matched by `FID_IID` (mother's gPCs in `mp`/`m`, child's in `cp`/`c`) | `db/{s}/pheno_{s}.rds` |
| `3_Get_RNT.R` | Rank-normal transformation per CpG (RNT1), EPIC hg19 positions, sex chromosomes removed, BED format | `db/{s}/rnt_pladnam_{s}.bed` |
| `4_Get_mPCs.R` | DNAm PCs (GoDMC2): residualise RNT1 on sex, cell types and gPCs → top 20,000 variable CpGs → RNT2 → PCA; keeps mPCs explaining ≥ 1% of variance | `db/{s}/mpcs_{s}.txt` |
| `5_Get_Final_mPCs.R` | GWAS of each mPC (PLINK 2 `--glm`, no covariates); drops mPCs with a SNP at P < 1e-7 and keeps the first 5 | `db/{s}/final_mpcs_{s}.rds` |
| `6_Add_mPCs_to_Pheno.R` | Adds the retained mPCs (renamed mPC1, mPC2, … in order) to the covariate data; writes the TensorQTL covariate file | `db/{s}/pheno_{s}.rds / .txt` |
| `7_Get_Assoc_gPCs_covars.R` | Association of gPC1–5 with biological and technical variables (linear regression / ANOVA, FDR); variance explained | `results/1_Descr_Input_Data/{s}/gPCs_*` |
| `7_Get_Assoc_mPCs_covars.R` | Same for mPC1–5 | `results/1_Descr_Input_Data/{s}/mPCs_*` |
| `7_Get_TableOne.R` | Table 1 for all mothers (N = 527) and mother–child pairs (N = 427) | `results/1_Descr_Input_Data/table1_*.xlsx` |

`{s}` = `mp`, `cp`, `m`, `c`. The three `7_` scripts are descriptive and can run in any order.

## Notes

- gPCs are computed within each subset, not in the whole BiSC sample, because removing individuals changes the genetic covariance structure.
- mPCs with a genetic association are removed because adjusting for them would remove true mQTL effects.

![Step 1b](../../images/step1b_input_data_description.png)
