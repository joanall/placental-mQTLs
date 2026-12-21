# Step 8 · Maternal effect analysis

Identifies **true maternal mQTLs**: associations driven by the mother's genotype and not by the fetal genotype it is correlated with (mother and child share half their alleles).

1. **Candidates** (scripts 1–3): trans mQTLs suggestive (P ≤ 5e-8) in all mothers (`m`) or paired mothers (`mp`), and either not suggestive in paired children (`cp`) or with a larger maternal than fetal effect (log2R < 0): **1,575 candidates**.
2. **Mutually adjusted models** (scripts 3–7, BiSC; INMA runs the same models): in mother–child pairs, both genotypes in one model

   ```
   DNAm (RNT1) ~ SNP_mother + SNP_child + sex + 6 cell types + gPC1-5 + mPC1-5
   ```

3. **Meta-analysis and definition** (scripts 8–11): GWAMA meta-analysis of the adjusted maternal and fetal effects (BiSC 427 + INMA 337 pairs), comparison of definitions of true maternal (S0–S8), and the final set (S4).

![Step 8](../../images/step8_maternal_effects.png)

## Scripts

| Script | What it does | Main output (in `results/8_Maternal_mQTLs/`) |
| :--- | :--- | :--- |
| `1_Get_Effect_Features_Maternal_mQTLs.R` | Adds maternal vs fetal comparison variables (cp statistics, log2R, Q test, `SEL_test`, `SEL_fin`) to the annotated maternal mQTLs (Step 7a) | `mqtl_meta_effect_features.rds` |
| `2_Summary_Tables_Maternal_mQTLs.R` | Number of candidate mQTLs, CpGs and SNPs by selection criterion | `summary_tables_maternal_mqtls.xlsx` |
| `3_Get_Data_Candidate_mat_mQTLs.R` | Data for the adjusted models: DNAm, maternal and child dosages and covariates, per pair and candidate | `df_cand_mat_mQTLs.rds` |
| `4_Run_Mutually_Adjusted_Models.R` | Mutually adjusted models in BiSC | `res_lm_cand_mat_mQTLs.rds` |
| `5_Get_True_Maternal_mQTLs.R` | BiSC-only classification: maternal, both, fetal, none | `res_lm_cand_mat_mQTLs_class.rds`, `true_mat_mqtls.rds` |
| `6_Plot_True_Maternal_mQTLs.R` | DNAm by child (blue) and mother (orange) genotype per maternal mQTL | `plots_true_maternal/` |
| `7_Summary_Tables_True_Maternal_mQTLs.R` | Classification tables and list of maternal mQTLs (BiSC) | `summary_tables_true_maternal_mqtls.xlsx` |
| `8_Meta_Analysis_True_Maternal_mQTLs.R` | GWAMA meta-analysis of the adjusted maternal and fetal effects (INMA effects flipped to the BiSC effect allele) | `meta_lm_cand_mat_mQTLs.rds`, `meta_true_maternal/` |
| `9_Compare_True_Maternal_Definitions.R` | Classifies the candidates under 9 definitions (S0–S8) and compares them | `meta_lm_cand_mat_mQTLs_scenarios.rds`, `true_maternal_scenarios_meta.xlsx`, `true_maternal_scenarios_mqtls_meta.xlsx` |
| `10_Get_Descriptives.R` | CpG features of each scenario: enrichment (gene region, CpG island) against three backgrounds and direction of effect | `descr_scenarios_meta/` |
| `11_Get_Final_True_Maternal_mQTLs.R` | Applies one definition (default S4) and saves the final set and plots | `final_<scenario>/` |
| `X_Check_INMA_BiSC_True_Maternal_mQTLs.R` | Check only: BiSC vs INMA results before the meta-analysis | – |
| `X_Check_proposed_Loci.R` | Check only: whether proposed loci pass S4 | – |

Script 11 takes the scenario as an argument, so every definition can be run:

```bash
Rscript script/8_Maternal_Effects_Analysis/11_Get_Final_True_Maternal_mQTLs.R S4_mat1e8_fet005_consist
```

The top-level `.rds` files used by Step 9 are written only for the main definition (S4).

## Definitions of true maternal (script 9)

Classes: `maternal`, `both`, `fetal`, `none` (plus `maternal_inconsistent` and `maternal_small_effect` for mQTLs maternal by P-value that fail the consistency or effect-size rule). P-values are from the meta-analysed mutually adjusted models.

| Scenario | Rule |
| :--- | :--- |
| `S0_mat1e5_fet1e5` | maternal P < 1e-5, fetal P ≥ 1e-5 |
| `S1_fet005` | maternal P < 1e-5, fetal P ≥ 0.05 |
| `S2_mat1e8_fet005` | maternal P < 1e-8, fetal P ≥ 0.05 |
| `S3_fet005_consist` | S1 + same direction in BiSC and INMA, Q P ≥ 0.05 |
| **`S4_mat1e8_fet005_consist`** | **S2 + same direction in BiSC and INMA, Q P ≥ 0.05 (main definition)** |
| `S5_S4_ratio2` | S4 + \|maternal effect\| ≥ 2 × \|fetal effect\| |
| `S6_S4_beta02` | S4 + \|maternal effect\| ≥ 0.2 |
| `S7_S3_ratio2` | S3 + \|maternal effect\| ≥ 2 × \|fetal effect\| |
| `S8_S3_beta02` | S3 + \|maternal effect\| ≥ 0.2 |

## Notes

- 94 candidates could not be tested in INMA (no alleles in their SNP key); they enter the meta-analysis with BiSC only (`n_cohorts = 1`).
- `coef_m` / `coef_c` in scripts 4–7 are the adjusted maternal / fetal effects, not the all-mothers meta-analysis (also suffixed `_m` in earlier steps).
