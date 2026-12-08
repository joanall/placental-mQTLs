#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026.                            
#==============================================================================#

# [DESCRIPTION]: Classifies the candidate maternal mQTLs by the results of the
# mutually adjusted models (maternal and fetal SNP in the same model):
#   maternal: maternal effect significant, fetal effect not significant
#   both:     maternal and fetal effects significant
#   fetal:    only the fetal effect significant
#   none:     neither significant
# mQTLs classified as maternal are the confirmed maternal mQTLs, carried
# forward to annotation and follow-up.
# Each candidate also gets its full characterisation from script 1 (genomic
# features, significance categories, log2R, Q test, SEL_test, SEL_fin) and its
# maternal meta-analysis statistics (from mp when available, otherwise m).
# mQTLs classified as maternal are the confirmed maternal mQTLs, carried
# forward to annotation and follow-up.


# [INPUT]:
# - Mutually adjusted model results, one row per candidate mQTL (script 4):
#   results/7_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds
# - mQTL data with genomic and effect features (script 1):
#   results/7_Maternal_mQTLs/mqtl_meta_effect_features.rds

# [OUTPUT]:
# - All candidates with their classification:
#   results/7_Maternal_mQTLs/res_lm_cand_mat_mQTLs_class.rds
# - Confirmed maternal mQTLs:
#   results/7_Maternal_mQTLs/true_mat_mqtls.rds

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
res <- readRDS("results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds")
features <- readRDS("results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds")

# Significance threshold for the adjusted effects (open decision)
p_thr <- 1e-5

#==============================================================================#----
# Add characterisation                                                         #----
#==============================================================================#----
# 1. Meta-analysis statistics get the prefix "meta_", so they are not confused
#    with the mutually adjusted coef_m / se_m / pval_m
meta_stats <- paste0(rep(c("ea", "nea", "eaf", "coef", "se", "pval", "i2", "direction"), each = 3),
                     c("_m", "_mp", "_cp"))
colnames(features)[colnames(features) %in% meta_stats] <-
  paste0("meta_", colnames(features)[colnames(features) %in% meta_stats])

n_res <- nrow(res)
res   <- merge(res, features, by.x = "mQTL", by.y = "mqtl", all.x = TRUE)
stopifnot(nrow(res) == n_res, !anyNA(res$cpg))    # every candidate found in the features file

# 2. One effect allele and one other allele per mQTL (identical in m, mp, cp)
res$nea_key <- ifelse(!is.na(res$meta_nea_m),  res$meta_nea_m,
                      ifelse(!is.na(res$meta_nea_mp), res$meta_nea_mp, res$meta_nea_cp))

meta_ea <- ifelse(!is.na(res$meta_ea_m),  res$meta_ea_m,
                  ifelse(!is.na(res$meta_ea_mp), res$meta_ea_mp, res$meta_ea_cp))
stopifnot(all(meta_ea == res$ea_key))             # model allele = meta-analysis effect allele

# 3. Maternal meta-analysis statistics: from all mothers (m) when available,
# otherwise from paired mothers (mp), as in Mariona's FUMA preparation;
# meta_mat_source says which.
# TO ASK MARIONA: would mp first (same samples as the mutually adjusted
# models) be more appropriate? Changing it only needs "m" and "mp" swapped below.

mat_from_m <- !is.na(res$meta_coef_m)
res$meta_mat_source <- ifelse(mat_from_m, "m", "mp")

res$meta_coef_mat <- ifelse(mat_from_m, res$meta_coef_m,res$meta_coef_mp)
res$meta_se_mat <- ifelse(mat_from_m, res$meta_se_m, res$meta_se_mp)
res$meta_pval_mat <- ifelse(mat_from_m, res$meta_pval_m, res$meta_pval_mp)
res$meta_eaf_mat <- ifelse(mat_from_m, res$meta_eaf_m, res$meta_eaf_mp)
res$meta_i2_mat <- ifelse(mat_from_m, res$meta_i2_m, res$meta_i2_mp)
res$meta_direction_mat <- ifelse(mat_from_m, res$meta_direction_m, res$meta_direction_mp)
stopifnot(!anyNA(res$meta_coef_mat))      # every candidate has maternal results
table(res$meta_mat_source)

# 4. Remove the per-subset meta-analysis columns (alleles and statistics)
res <- res[, !(colnames(res) %in% paste0("meta_", meta_stats))]


#==============================================================================#----
# Classify candidates                                                          #----
#==============================================================================#----
res$sig_m <- !is.na(res$pval_m) & res$pval_m < p_thr
res$sig_c <- !is.na(res$pval_c) & res$pval_c < p_thr

res$origin_adj <- ifelse(res$sig_m & !res$sig_c, "maternal",
                         ifelse(res$sig_m &  res$sig_c, "both",
                                ifelse(!res$sig_m & res$sig_c, "fetal", "none")))

table(res$origin_adj, useNA = "ifany")
# both    fetal maternal     none 
# 95      149      264     1067 

saveRDS(res, "results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs_class.rds")

#==============================================================================#----
# True maternal                                                                #----
#==============================================================================#----
# Get true maternal mQTLs                                                     
true_mat <- res[res$origin_adj == "maternal", ]
saveRDS(true_mat, "results/8_Maternal_mQTLs/true_mat_mqtls.rds")

c(n_mqtl  = nrow(true_mat),
  n_cpg   = length(unique(true_mat$CpG)),
  n_snp   = length(unique(true_mat$snp_key)),
  n_locus = length(unique(true_mat$snp_locus_mat)),
  n_lead  = length(unique(na.omit(true_mat$snp_lead_mat))))

# n_mqtl   n_cpg   n_snp n_locus  n_lead 
# 264      20     233      16      17 


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

