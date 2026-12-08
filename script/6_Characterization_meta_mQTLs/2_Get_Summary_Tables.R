#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Summary tables of the characterised mQTLs of each meta-analysis
# (mp, cp, m): number of mQTLs, unique CpGs and unique SNPs, for all mQTLs and
# per mQTL type (trans_d, trans_s, cis_long), each for all, suggestive
# (P <= 5e-8) and Bonferroni (P <= 1.2e-14) mQTLs.

# [INPUT]: meta mqtls for each subset 
# #   results/6_Charact_Meta_mQTLs/{mp,cp,m}/mqtl_meta_charact_{mp,cp,m}.rds

# [OUTPUT]: For each subset and for 3 different thresholds: all (output gwama "no filtering")
# suggestive threshold (5e-8) and bonferrroni threshold (1.2e-14). 
# results/6_Charact_Meta_mQTLs/{mp,cp,m}/summ_tab_mqtls_num_{mp,cp,m}.xlsx 

# Table 1 - All mQTLs - Count of num mQTLs, num unique CpGs and num unique SNPs 
# Table 2 - Trans_d mQTLs - Count of num mQTLs, num unique CpGs and num unique SNPs
# Table 3 - Trans_s mQTLs - Count of num mQTLs, num unique CpGs and num unique SNPs
# Table 4 - Cis_long - Count of num mQTLs, num unique CpGs and num unique SNPs

##### !!!!! AFEGIR     n_i2_gt_0.5  = sum(i2 > 0.5, na.rm = TRUE),

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#---

# get_summ(): number of mQTLs, unique CpGs and unique SNPs,
# for all, suggestive and Bonferroni mQTLs
get_summ <- function(df) {
  
  # Suggestive and Bonferroni mQTLs
  df_sug <- df[df$pval_sug, ]
  df_bn  <- df[df$pval_bn, ]
  
  # One row per set
  summ <- data.frame(
    set           = c("all", "suggestive", "bonferroni"),
    n_mqtls       = c(length(unique(df$mqtl)), length(unique(df_sug$mqtl)), length(unique(df_bn$mqtl))),
    n_unique_cpgs = c(length(unique(df$cpg)),  length(unique(df_sug$cpg)),  length(unique(df_bn$cpg))),
    n_unique_snp  = c(length(unique(df$snp)),  length(unique(df_sug$snp)),  length(unique(df_bn$snp)))
  )
  
  return(summ)
}


#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data 
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mp/mqtl_meta_charact_mp.rds")

# 2. Get summary for all mqtls - Table 1 
summ_mp_all <- get_summ(mqtl_mp)

# 3. Get summary for trans_d mqtls - Table 2
summ_mp_trans_d <- get_summ(mqtl_mp[mqtl_mp$mqtl_type == "trans_d", ])

# 4. Get summary for trans_s mqtls - Table 3 
summ_mp_trans_s <- get_summ(mqtl_mp[mqtl_mp$mqtl_type == "trans_s", ])

# 5. Get summary for cis_long mqtls - Table 4 
summ_mp_cis_long <- get_summ(mqtl_mp[mqtl_mp$mqtl_type == "cis_long", ])

# 6. Get all in one df and save 
summ_final_mp <- data.frame(
  "All mQTLs types mp" = summ_mp_all, 
  "Trans_d mQTLs mp" = summ_mp_trans_d, 
  "Trans_s mQTLs mp" = summ_mp_trans_s, 
  "Cis_long mQTLs mp" = summ_mp_cis_long)

write_xlsx(summ_final_mp, "results/6_Charact_Meta_mQTLs/mp/summ_tab_mqtls_num_mp.xlsx")

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data 
mqtl_cp <- readRDS("results/6_Charact_Meta_mQTLs/cp/mqtl_meta_charact_cp.rds")

# 2. Get summary for all mqtls - Table 1 
summ_cp_all <- get_summ(mqtl_cp)

# 3. Get summary for trans_d mqtls - Table 2
summ_cp_trans_d <- get_summ(mqtl_cp[ , mqtl_cp$mqtl_type == "trans_d"])

# 4. Get summary for trans_s mqtls - Table 3 
summ_cp_trans_s <- get_summ(mqtl_cp[ ,mqtl_cp$mqtl_type == "trans_s"])

# 5. Get summary for cis_long mqtls - Table 4 
summ_cp_cis_long <- get_summ(mqtl_cp[ ,mqtl_cp$mqtl_type == "trans_d"])

# 6. Get all in one df and save 
summ_final_cp <- data.frame(
  "All mQTLs types cp" = summ_cp_all, 
  "Trans_d mQTLs cp" = summ_cp_trans_d, 
  "Trans_s mQTLs cp" = summ_cp_trans_s, 
  "Cis_long mQTLs cp" = summ_cp_cis_long)

write_xlsx(summ_final_cp, "results/6_Charact_Meta_mQTLs/cp/summ_tab_mqtls_num_cp.xlsx")


#==============================================================================#----
# All mothers (m)                                                              #----
#==============================================================================#----
m <- "results/6_Charact_Meta_mQTLs/m/mqtl_meta_charact_m.rds"

# 1. Load data 
mqtl_m <- readRDS("results/6_Charact_Meta_mQTLs/m/mqtl_meta_charact_m.rds")

# 2. Get summary for all mqtls - Table 1 
summ_m_all <- get_summ(mqtl_m)

# 3. Get summary for trans_d mqtls - Table 2
summ_m_trans_d <- get_summ(mqtl_m[ , mqtl_m$mqtl_type == "trans_d"])

# 4. Get summary for trans_s mqtls - Table 3 
summ_m_trans_s <- get_summ(mqtl_m[ ,mqtl_m$mqtl_type == "trans_s"])

# 5. Get summary for cis_long mqtls - Table 4 
summ_m_cis_long <- get_summ(mqtl_m[ ,mqtl_m$mqtl_type == "trans_d"])

# 6. Get all in one df and save 
summ_final_m <- data.frame(
  "All mQTLs types m" = summ_m_all, 
  "Trans_d mQTLs m" = summ_m_trans_d, 
  "Trans_s mQTLs m" = summ_m_trans_s, 
  "Cis_long mQTLs m" = summ_m_cis_long)

write_xlsx(summ_final_m, "results/6_Charact_Meta_mQTLs/m/summ_tab_mqtls_num_m.xlsx")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
