#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Runs mutually adjusted models for the candidate maternal mQTLs,
# in the 427 mother-child pairs. For each mQTL, placental DNAm (RNT1) of the CpG
# is regressed on the maternal and fetal genotype of the SNP together:
#   dnam ~ snp_m + snp_c + sex + 6 cell types + gPC1-5 + mPCs1-5
# coef_m is the maternal effect adjusted for the fetal genotype, and coef_c the
# fetal effect adjusted for the maternal genotype, both per copy of the effect
# allele (ea_key).
# # Note: here coef_m / coef_c are the maternal / fetal effects from the mutually
# adjusted model (not the all-mothers meta-analysis, also suffixed _m elsewhere) 

# [INPUT]:
# - One row per pair and candidate mQTL (from script 3):
#   results/8_Maternal_mQTLs/df_cand_mat_mQTLs.rds
#
# [OUTPUT]:
# - One row per candidate mQTL: maternal and fetal coefficients, SE, P-values, N:
#   results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds
#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
# Load data 
df_long <- readRDS("results/8_Maternal_mQTLs/df_cand_mat_mQTLs.rds")   # 672,525 rows

# Split into one block per mQTL (in my case 1575 bloc/mqtls with 427 rows each)
blocks <- split(df_long, df_long$mqtl)

res_list <- vector("list", length(blocks))   # one results row per mQTL

#==============================================================================#----
# Run LM                                                                       #----
#==============================================================================#----

for (k in seq_along(blocks)) {
  
  # Rows of this mQTL: one per pair
  model_df <- blocks[[k]]
  
  # Mutually adjusted model
  fit <- lm(dnam ~ snp_m + snp_c + sex_0y_c + Trophoblasts + Stromal + Hofbauer +
              Endothelial + nRBC + Syncytiotrophoblast +
              gPC1 + gPC2 + gPC3 + gPC4 + gPC5 + 
              mPC1 + mPC2 + mPC3 + mPC4 + mPC5 ,  
            data = model_df)
  
  # Coefficients of the maternal and fetal SNP (NA if dropped from the model)
  res <- coef(summary(fit))
  snp_m_res <- if ("snp_m" %in% rownames(res)) res["snp_m", c("Estimate", "Std. Error", "Pr(>|t|)")] else c(NA, NA, NA)
  snp_c_res <- if ("snp_c" %in% rownames(res)) res["snp_c", c("Estimate", "Std. Error", "Pr(>|t|)")] else c(NA, NA, NA)
  
  res_list[[k]] <- data.frame(
    mQTL    = names(blocks)[k],
    CpG     = model_df$cpg[1],
    snp_key = model_df$snp_key[1],
    ea_key  = model_df$ea_key[1],
    coef_m  = snp_m_res[1],
    se_m    = snp_m_res[2],
    pval_m  = snp_m_res[3],
    coef_c  = snp_c_res[1],
    se_c    = snp_c_res[2],
    pval_c  = snp_c_res[3],
    n       = nobs(fit)
  )
}

tidy_results <- do.call(rbind, res_list)
rownames(tidy_results) <- NULL

saveRDS(tidy_results, "results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----




