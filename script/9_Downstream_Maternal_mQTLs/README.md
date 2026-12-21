# Step 9 · Downstream analysis of the true maternal mQTLs

Follow-up of the true maternal mQTLs (Step 8). These are trans mQTLs, so a maternal mechanism would act through genes at the **maternal variant** (SNP side, scripts 1–2), while the target CpGs (CpG side, scripts 3–5) show what is regulated in the placenta. All scripts keep one column per definition of true maternal, so results can be filtered by scenario; the main definition is S4.

![Step 9](../../images/step9_downstream_maternal.png)

## Scripts

| Script | What it does | Main output (in `results/9_Downstream_True_Maternal/`) |
| :--- | :--- | :--- |
| `1_Get_Loci_True_Maternal.R` | Maternal loci of all 1,575 candidates (FUMA genomic risk loci, or manual loci), with TRUE/FALSE per scenario; circos plot SNP → CpG for one scenario (default S4) | `1_loci/loci_all_candidates_scenarios.csv / .xlsx`, `loci_scenarios_summary.csv`, `circos_true_maternal_<scenario>.png` |
| `2_Get_Genes_Loci_True_Maternal.R` | Genes mapped by FUMA at each locus (positional, eQTL and chromatin interaction), one row per gene × locus, with scenario flags; UniProt function and Human Protein Atlas expression | `2_genes/genes_loci_true_maternal.csv / .xlsx` (Table S8), `uniprot_genes_true_maternal.csv`, `hpa_genes_true_maternal.csv` |
| `3_Get_TF_Enrichment_missMethyl.R` | TF target enrichment of the CpGs (`missMethyl::gsameth`, MSigDB C3 TFT:GTRD and TFT:TFT_LEGACY), corrected for CpGs per gene; background: all tested CpGs | `3_tf_enrichment/` |
| `4_Get_eFORGE.R` | Cell type-specific regulatory signal at the CpGs with eFORGE v2.0 (web); part 1 writes the probe lists, part 2 reads the downloaded results | `4_eforge/` |
| `5_Get_EWAS_Catalog.R` | Published EWAS associations of the CpGs (`ewascatalog`), with trait and tissue flags | `5_ewas_catalog/ewas_catalog_true_maternal.xlsx` |

**Input**: `results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds` (Step 8, script 9) and the maternal FUMA output (Step 7a).

## Notes

- Scripts 2 and 5 query web APIs (UniProt, Human Protein Atlas, EWAS Catalog) and need internet access.
- eFORGE has no R package: run part 1 of script 4, submit each probe list at https://eforge.altiusinstitute.org (EPIC array, Consolidated Roadmap Epigenomics), save the tables as indicated in the script header, then run part 2. eFORGE q-values are Benjamini–Yekutieli corrected.
