# Step 3 · Exploratory analysis of the BiSC mQTLs

Exploratory, BiSC only. Quick summaries of the cohort-level results before QC and meta-analysis. **Not used downstream**: Step 4 starts again from the full TensorQTL output, and maternal vs fetal origin is tested properly in Step 8.

## Scripts

| Script | What it does | Main output (in `results/3_Analyse_cohort_mQTLs/`) |
| :--- | :--- | :--- |
| `1_Get_Bonferroni_Suggestive_mQTLs.R` | Keeps suggestive (P ≤ 5e-8) and Bonferroni (P ≤ 1.2e-14) mQTLs per subset; counts mQTLs, SNPs and CpGs | `{s}/trans_mqtls_nocis_{sugg,bn}_{s}.tsv.gz`, `summary_counts_bisc.csv` |
| `2_Get_Cohort_Specific_mQTLs_Summary.R` | Bonferroni mQTLs found only in mothers, only in children or in both (`mp` vs `cp`, `m` vs `c`); overlap of `m` suggestive mQTLs with `mp` and `cp` | `bn_only_*.csv`, `sugg_m_overlap_mp_cp.tsv.gz` |
| `3_Get_Shared_mQTLs_Mat_vs_Fet.R` | For mQTLs Bonferroni in both mothers and children, compares effect size and P-value (four definitions of "stronger maternal") | `bn_shared_mp_cp.csv`, `bn_shared_m_c.csv` |

**Input**: `results/2_BiSC_mQTLs/{s}/trans_mqtls_nocis_{s}.tsv.gz` (Step 2).

"Only maternal" here means Bonferroni in mothers and not Bonferroni in children; the mQTL can still be associated in children at a weaker P-value.
