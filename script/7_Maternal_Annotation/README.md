# Step 7a · Annotation of the maternal mQTLs

SNP and CpG annotation of the **suggestive maternal mQTLs**: P ≤ 5e-8 in all mothers (`m`) or paired mothers (`mp`), 66,735 mQTLs with 33,913 SNPs. SNPs are annotated with FUMA (SNP2GENE); CpGs with the EPIC annotation and placental genomic features. Run with the same settings as the fetal annotation (Step 7b).

![Step 7a](../../images/step7a_maternal_annotation.png)

## Scripts

| Script | What it does | Main output (in `results/7_Maternal_Annotation/`) |
| :--- | :--- | :--- |
| `1_Prepare_FUMA_Input_Maternal.R` | One row per SNP (the mQTL with the smallest `m` P, else `mp`), GRCh37 positions | `1_fuma_input_maternal/fuma_input_maternal_sug.txt.gz` |
| `2_Run_FUMA_manual.txt` | Settings used to run FUMA SNP2GENE on the web (manual step) | FUMA output → `2_fuma_ouput_maternal/` |
| `3_Get_SNP_Anno_Maternal.R` | FUMA annotation, independent and lead SNPs and genomic risk loci; manual loci for SNPs FUMA did not place in a locus | `3_snp_annot_maternal/snp_annot_maternal_sug.rds` |
| `4_Get_CpG_Anno_Maternal.R` | Each unique CpG: EPIC position, gene and gene region, CpG island relation; overlap with placental chromatin states (Roadmap E091) and placental PMDs | `4_cpg_annot_maternal/cpg_annot_maternal_sug.rds` |
| `5_Merge_SNP_CpG_Anno_Maternal.R` | One row per mQTL with `m`/`mp` statistics, SNP and CpG annotation, `locus_cpg` and the top SNP per locus–CpG | `5_mqtl_annot_maternal/mqtl_annot_maternal_sug.rds` |
| `Check_FUMA_MB_JLLP.R` | Check only: comparison of two FUMA runs | – |

## Workflow figures

![FUMA input](../../images/step7a_fuma_input.png)
![How FUMA groups SNPs](../../images/step7a_fuma_snp_grouping.png)
![SNP annotation: FUMA outputs](../../images/step7a_snp_annotation_fuma.png)
![SNP annotation: manual loci](../../images/step7a_manual_loci.png)
![CpG annotation](../../images/step7a_cpg_annotation.png)
![Merge SNP and CpG annotation](../../images/step7a_merge_annotation.png)
