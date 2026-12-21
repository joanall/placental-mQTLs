# Step 7b · Annotation of the fetal mQTLs

SNP and CpG annotation of the **suggestive fetal mQTLs**: P ≤ 5e-8 in the paired children meta-analysis (`cp`), 482,895 mQTLs with 159,047 SNPs. Same approach and FUMA settings as the maternal annotation (Step 7a). Because of the number of SNPs, FUMA was run in **4 jobs** (SNPs split by chromosome); script 3 combines them and renumbers the loci as in a single job.

![Step 7b](../../images/step7b_fetal_annotation.png)

## Scripts

| Script | What it does | Main output (in `results/7_Fetal_Annotation/`) |
| :--- | :--- | :--- |
| `1_Prepare_FUMA_Input_Fetal.R` | One row per SNP (the mQTL with the smallest P), P-values capped at 1e-300 keeping their order; split into 4 FUMA inputs | `1_fuma_input_fetal/` |
| `2_Run_FUMA_manual.txt` | Settings used to run FUMA SNP2GENE on the web (manual step) | FUMA output (4 jobs) |
| `3_Get_SNP_Anno_Fetal.R` | Combines the 4 FUMA jobs (loci renumbered); FUMA annotation, lead SNPs and loci; manual loci for the rest | `3_snp_annot_fetal/snp_annot_fetal_sug.rds` |
| `4_Get_CpG_Anno_Fetal.R` | Each unique CpG: EPIC annotation, chromatin states (E091), placental PMDs | `4_cpg_annot_fetal/cpg_annot_fetal_sug.rds` |
| `5_Merge_SNP_CpG_Anno_Fetal.R` | One row per mQTL with `cp` statistics, SNP and CpG annotation, `locus_cpg` and the top SNP per locus–CpG | `5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds` |
| `6_Descr_Anno_Fetal.R` | Bar plots of CpG island relation, gene region and chromatin state, by set and mQTL type, against the EPIC background | `6_descr_anno_fetal/` |
| `Check_FUMA_MB_JLLP.R` | Check only: why one FUMA run timed out (chr6 / MHC) | – |
