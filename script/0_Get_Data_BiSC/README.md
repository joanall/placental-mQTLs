# Step 0 · BiSC data preparation

BiSC only (supplementary). BiSC uses different identifiers for genotypes, placental DNAm and questionnaire data. These scripts link them and build the four analysis subsets used in the rest of the pipeline: paired mothers (`mp`, N = 427), paired children (`cp`, N = 427), all mothers (`m`, N = 527) and all children (`c`, N = 463).

![BiSC data preparation](../../images/step0_bisc_data_preparation.png)

## Scripts

| Script | What it does | Main output |
| :--- | :--- | :--- |
| `1_Get_IDs_dict.R` | Builds a dictionary linking maternal genotypes (blood), child genotypes (cord blood) and child placental DNAm, matched on children with placental DNAm | `db/ids_dict_meth_short_version.rds` |
| `2_Get_IDs_to_filter.R` | For each subset, writes the PLINK sample list (`FID_IID`) and a filtered dictionary linking each genotyped sample to its placental DNAm sample (`Basename`) | `db/{mp,cp,m,c}/id_list_pladnam_gwas_*.txt`, `id_dict_pladnam_gwas_*.rds` |
| `3_Get_Filtered_PLINK.R` | Filters the PLINK 2 genotypes into the 4 subsets; variant IDs renamed to `chr:pos:REF_ALT` | `db/{mp,cp,m,c}/*.pgen/.pvar/.psam` |
| `3_Get_Filtered_plaDNAm.R` | Filters the placental DNAm betas into the 4 subsets; columns renamed from `Basename` to `FID_IID` | `db/{mp,cp,m,c}/betas_pladnam_*.rds` |
| `4_Get_Pheno_Data.R` | Covariates and descriptive variables (cell types, technical, questionnaire, genetic ancestry) for all placentas, filtered into the 4 subsets | `db/{mp,cp,m,c}/pheno_*.rds` |

The two `3_` scripts can run in parallel: both depend only on the output of script 2.

## Notes

- In the maternal subsets (`mp`, `m`), each placenta is labelled with its **mother's** `FID_IID`: maternal mQTL models use the child's placental DNAm as outcome.
- BiSC IDs have 8 digits: hospital (2) + family (4) + member (2; 11–13 mother, 31 child). `FID2` is built from the first 6 digits, shared by mother and child.
- Keeping both alleles in the variant ID matches the TensorQTL output and the CPAID used by EasyQC2 (Step 4).

## Workflow figures

![0_1_Get_IDs](../../images/step0_1_get_ids.png)
![0_2_Get_IDs_to_filter](../../images/step0_2_get_ids_to_filter.png)
![0_2 worked example](../../images/step0_2_get_ids_example.png)
![0_3_Get_Filtered_PLINK](../../images/step0_3_filtered_plink.png)
![0_4_Get_Pheno_Data](../../images/step0_4_get_pheno_data.png)
