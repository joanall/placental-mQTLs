#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Summary tables of candidate maternal mQTLs, from the combined
# mQTL table with effect features (script 1).
#
# Table 1 - trans mQTLs only (cis_long excluded). For suggestive and Bonferroni
# mQTLs in all mothers (m), paired mothers (mp) and both (m & mp): number of
# mQTLs, CpGs and SNPs in four groups:
#   - cp NA:     not suggestive in paired children
#   - log2r < 0: larger effect in mothers than in children
#   - adj P:     maternal effect adjusted for fetal effect, P < 1e-5
#   - log2r < 0 and adj P < 1e-5: mQTLs meeting both criteria; CpGs and SNPs
#     counted if present in both the log2r < 0 and the adj P lists (possibly
#     through different mQTLs)
#
# Table 2 - overview of maternal mQTL sets (all mQTLs and trans only; m or mp,
# m, mp; suggestive and Bonferroni; with and without log2r < 0 ("_coef");
# and trans mQTLs not suggestive in children ("fetal_na")): number of mQTLs,
# mQTLs without fetal comparison, unique SNPs and CpGs, and mQTLs with
# I2 > 0.5 in m and mp.

#
# [INPUT]: results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds
#
# [OUTPUT]: results/8_Maternal_mQTLs/summary_tables_maternal_mqtls.xlsx
#   sheet "table1_candidates", sheet "table2_overview"

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(writexl)

dir_out <- "results/8_Maternal_mQTLs"

# 1. Load data
df <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))

# 2. Logical vectors used to define every set
is_trans   <- df$mqtl_type != "cis_long"
sug_m      <- df$pval_sig_m  != "na"            # suggestive (includes Bonferroni)
bn_m       <- df$pval_sig_m  == "bn"
sug_mp     <- df$pval_sig_mp != "na"
bn_mp      <- df$pval_sig_mp == "bn"
cp_na      <- df$pval_sig_cp == "na"            # not suggestive in children
mat_larger <- !is.na(df$log2r_mp_cp) & df$log2r_mp_cp < 0
adj_sig    <- !is.na(df$pval_sig_mp_adj) & df$pval_sig_mp_adj

# 3. Counts for a set of mQTLs: mQTLs, unique CpGs and SNPs, and from the
# maternal SNP annotation (Step 7): loci, locus-CpG pairs, independent SNPs
# and lead SNPs (manual loci counted as loci; they have no independent or lead SNP)
count_set <- function(in_set) {
  c(n_mqtl      = sum(in_set),
    n_cpg       = length(unique(df$cpg[in_set])),
    n_snp       = length(unique(df$snp[in_set])),
    n_locus     = length(unique(na.omit(df$snp_locus_mat[in_set]))),
    n_locus_cpg = length(unique(paste(df$snp_locus_mat, df$cpg, sep = "_")[in_set])),
    n_ind       = length(unique(na.omit(df$snp_ind_mat[in_set]))),
    n_lead      = length(unique(na.omit(df$snp_lead_mat[in_set]))))
}

# Check: every maternal mQTL has maternal annotation (all sets below are maternal)
stopifnot(!anyNA(df$snp_locus_mat[sug_m | sug_mp]))

#==============================================================================#----
# TABLE 1: candidate maternal mQTLs, trans only                                #----
#==============================================================================#----
# One row per maternal set: counts in the four groups
table1_row <- function(mother_set) {
  in_mother <- is_trans & mother_set
  in_log2r  <- in_mother & mat_larger
  in_adj    <- in_mother & adj_sig
  c(cp_na     = count_set(in_mother & cp_na),
    log2r_neg = count_set(in_log2r),
    adj_p     = count_set(in_adj),
    # Intersection: mQTLs in both groups; CpGs and SNPs present in both
    # groups' lists (possibly through different mQTLs)
    log2r_adj = c(n_mqtl      = sum(in_log2r & in_adj),
                  n_cpg       = length(intersect(df$cpg[in_log2r], df$cpg[in_adj])),
                  n_snp       = length(intersect(df$snp[in_log2r], df$snp[in_adj])),
                  n_locus     = length(intersect(na.omit(df$snp_locus_mat[in_log2r]), na.omit(df$snp_locus_mat[in_adj]))),
                  n_locus_cpg = length(intersect(paste(df$snp_locus_mat, df$cpg, sep = "_")[in_log2r],
                                                 paste(df$snp_locus_mat, df$cpg, sep = "_")[in_adj])),
                  n_ind       = length(intersect(na.omit(df$snp_ind_mat[in_log2r]), na.omit(df$snp_ind_mat[in_adj]))),
                  n_lead      = length(intersect(na.omit(df$snp_lead_mat[in_log2r]), na.omit(df$snp_lead_mat[in_adj])))))
}

table1 <- rbind(
  sug_m        = table1_row(sug_m),
  sug_mp       = table1_row(sug_mp),
  sug_m_and_mp = table1_row(sug_m & sug_mp),
  bn_m         = table1_row(bn_m),
  bn_mp        = table1_row(bn_mp),
  bn_m_and_mp  = table1_row(bn_m & bn_mp)
)
table1 <- data.frame(set = rownames(table1), table1, row.names = NULL)
table1

# Check against Mariona's table (N mQTLs)
rbind(computed = c(table1$cp_na.n_mqtl[table1$set == "sug_m"],
                   table1$log2r_neg.n_mqtl[table1$set == "sug_m"],
                   table1$cp_na.n_mqtl[table1$set == "bn_mp"],
                   table1$log2r_neg.n_mqtl[table1$set == "bn_mp"]),
      expected = c(906, 575, 227, 548))

#==============================================================================#----
# TABLE 2: overview of maternal mQTL sets                                      #----
#==============================================================================#----
# Sets (columns of the table)
sets_table2 <- list(
  # all mQTLs
  m_or_mp_sug  = sug_m | sug_mp,
  m_sug        = sug_m,
  m_bn         = bn_m,
  mp_sug       = sug_mp,
  mp_bn        = bn_mp,
  # trans only
  tf_sug       = is_trans & (sug_m | sug_mp),
  tf_sug_coef  = is_trans & (sug_m | sug_mp) & mat_larger,
  tf_bn        = is_trans & (bn_m | bn_mp),
  tf_bn_coef   = is_trans & (bn_m | bn_mp) & mat_larger,
  t_m_sug      = is_trans & sug_m,
  t_m_sug_coef = is_trans & sug_m & mat_larger,
  t_m_bn       = is_trans & bn_m,
  t_m_bn_coef  = is_trans & bn_m & mat_larger,
  t_mp_sug     = is_trans & sug_mp,
  t_mp_sug_coef = is_trans & sug_mp & mat_larger,
  t_mp_bn      = is_trans & bn_mp,
  t_mp_bn_coef = is_trans & bn_mp & mat_larger,
  fetal_na     = is_trans & (sug_m | sug_mp) & cp_na
)

# Metrics (rows of the table) for one set
table2_metrics <- function(in_set) {
  c(n_mqtl           = sum(in_set),
    n_mqtl_no_comp   = sum(in_set & cp_na),
    n_snp            = length(unique(df$snp[in_set])),
    n_cpg            = length(unique(df$cpg[in_set])),
    n_locus          = length(unique(na.omit(df$snp_locus_mat[in_set]))),
    n_locus_cpg      = length(unique(paste(df$snp_locus_mat, df$cpg, sep = "_")[in_set])),
    n_ind            = length(unique(na.omit(df$snp_ind_mat[in_set]))),
    n_lead           = length(unique(na.omit(df$snp_lead_mat[in_set]))),
    n_i2_m_over_0.5  = sum(in_set & !is.na(df$i2_m)  & df$i2_m  > 0.5),
    n_i2_mp_over_0.5 = sum(in_set & !is.na(df$i2_mp) & df$i2_mp > 0.5))
}

table2 <- sapply(sets_table2, table2_metrics)
table2 <- data.frame(metric = rownames(table2), table2, row.names = NULL)
table2

# Check against Mariona's table (N mQTLs)
rbind(computed = c(table2$tf_sug[1], table2$tf_sug_coef[1], table2$t_mp_bn_coef[1], table2$fetal_na[1]),
      expected = c(44195, 589, 548, 986))

#==============================================================================#----
# SAVE                                                                         #----
#==============================================================================#----
write_xlsx(list(table1_candidates = table1, table2_overview = table2),
           file.path(dir_out, "summary_tables_maternal_mqtls.xlsx"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----