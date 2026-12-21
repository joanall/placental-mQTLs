# Step 10 · Downstream analysis of the trans fetal mQTLs (hotspots)

Candidate trans regulatory regions (**hotspots**) among the Bonferroni fetal mQTLs (paired children meta-analysis, `cp`, P ≤ 1.2e-14): fetal loci associated with many CpGs in trans, which could act through a shared trans regulator.

![Step 10](../../images/step10_trans_fetal_hotspots.png)

## Scripts

| Script | What it does | Main output (in `results/10_Trans_Fetal_mQTLs/`) |
| :--- | :--- | :--- |
| `1_Get_Candidate_Regions.R` | Ranks fetal loci (FUMA loci from the 4 jobs, renumbered as in Step 7b) by the number of trans CpGs, and CpGs by the number of loci; genes at the top loci; selects the hotspots for scripts 2–4 (`n_hotspots` or a manual list in `hotspot_manual`); circos plots | `1_candidate_regions/hotspots_snp_level.csv`, `hotspots_cpg_level.csv`, `genes_top_loci.csv`, `selected_hotspots.csv`, `selected_hotspots_targets.csv`, circos plots |
| `2_Get_HPA_Hotspot_Genes.R` | Human Protein Atlas information for the genes at each selected hotspot (SNP side): protein class, function, tissue specificity, placenta expression; flags TFs and placenta-expressed genes | `2_hpa/hpa_hotspot_genes.csv`, `hpa_hotspot_summary.csv` |
| `3_Get_eFORGE_Hotspots.R` | Regulatory context of the target CpGs of each hotspot with eFORGE (cell types) and eFORGE-TF (TF motifs) web tools; part 1 writes the probe lists, part 2 reads the downloaded results | `3_eforge/` |
| `4_Get_EnrichR_Hotspots.R` | TF enrichment of the genes of the target CpGs with Enrichr (`ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X`); flags enriched TFs that are genes at the same hotspot | `4_enrichr/` |

**Input**: annotated fetal mQTLs (`results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds`) and the 4 fetal FUMA jobs (Step 7b).

## Notes

- Look at the ranking table from script 1 before choosing the hotspots (`hotspot_manual`).
- The ranking counts CpGs, not mQTLs: SNPs in LD at one locus give many mQTLs for the same CpG.
- Enrichr does not correct for the number of CpGs per gene (unlike missMethyl), so its results are exploratory.
- Scripts 2–4 need internet access (HPA API, eFORGE web tools, Enrichr).
