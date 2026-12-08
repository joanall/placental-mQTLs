#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Exploratory, BiSC only. For mQTLs passing Bonferroni in both
# the maternal and the fetal genotypes, compares the two associations, for the
# paired subsets (mp vs cp) and the all subsets (m vs c). Four definitions of
# a "stronger maternal" mQTL:
#   1. higher_beta_mat : |beta| larger in the mothers than in the children
#   2. lower_pval_mat  : P-value smaller in the mothers than in the children
#   3. both_conds      : 1 and 2 (intersection, stricter)
#   4. one_cond        : 1 or 2 (union, more inclusive)
# Maternal and fetal effects come from separate models, and mother and child
# genotypes are correlated (r ~ 0.5), so this is only descriptive; Step 8
# separates them with mutually adjusted models. Not used downstream.
# Adapted from "07_unique_shared_trans_transgenome" by Itziar & Nora.

# [INPUT]: from 1_Get_Bonferroni_Suggestive_mQTLs.R
# - results/3_Analyse_cohort_mQTLs/{mp,cp,m,c}/trans_mqtls_nocis_bn_{mp,cp,m,c}.tsv.gz

# [OUTPUT]: in results/3_Analyse_cohort_mQTLs/:
# - bn_shared_mp_cp.csv : Bonferroni in both mp and cp
# - bn_shared_m_c.csv   : Bonferroni in both m and c
# One row per mQTL, columns:
#   - mqtl (CpG_SNP, e.g. cg27333274_2:1049867:G_A)
#   - variant_id_mat, phenotype_id_mat, pval_mat, b_mat, b_se_mat, af_mat
#   - variant_id_fet, phenotype_id_fet, pval_fet, b_fet, b_se_fet, af_fet
#   - higher_beta_mat, lower_pval_mat, both_conds, one_cond (TRUE/FALSE)

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(data.table)
source("script/00_functions.R")   # count_mqtls()

dir_in <- "results/3_Analyse_cohort_mQTLs"

#==============================================================================#----
# PAIRED SUBSETS: mp vs cp                                                     #----
#==============================================================================#----

#------------------------------------------------------------------------------#
#                     LOAD DATA & BUILD mQTL ID                                #----
#------------------------------------------------------------------------------#
mp_bn <- fread(file.path(dir_in, "mp", "trans_mqtls_nocis_bn_mp.tsv.gz"))
cp_bn <- fread(file.path(dir_in, "cp", "trans_mqtls_nocis_bn_cp.tsv.gz"))

mp_bn$mqtl <- paste0(mp_bn$phenotype_id, "_", mp_bn$variant_id)
cp_bn$mqtl <- paste0(cp_bn$phenotype_id, "_", cp_bn$variant_id)

#------------------------------------------------------------------------------#
#                     MERGE MATERNAL AND FETAL                                 #----
#------------------------------------------------------------------------------#
# mQTLs present in both: one row per mQTL, maternal (_mat) and fetal (_fet) columns
mp_cp_shared <- merge(x = mp_bn, y = cp_bn, by = "mqtl",
                      suffixes = c("_mat", "_fet"), sort = FALSE)

# Check: same N as the overlap in 2_Get_Cohort_Specific_mQTLs_Summary.R
stopifnot(nrow(mp_cp_shared) == sum(mp_bn$mqtl %in% cp_bn$mqtl))
count_mqtls(mp_cp_shared, "Paired - Bonferroni in mp and cp",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")

#------------------------------------------------------------------------------#
#                     COMPARE MATERNAL AND FETAL                               #----
#------------------------------------------------------------------------------#
mp_cp_shared$higher_beta_mat <- abs(mp_cp_shared$b_mat) > abs(mp_cp_shared$b_fet)
mp_cp_shared$lower_pval_mat  <- mp_cp_shared$pval_mat < mp_cp_shared$pval_fet
mp_cp_shared$both_conds      <- mp_cp_shared$higher_beta_mat & mp_cp_shared$lower_pval_mat
mp_cp_shared$one_cond        <- mp_cp_shared$higher_beta_mat | mp_cp_shared$lower_pval_mat

count_mqtls(mp_cp_shared[mp_cp_shared$higher_beta_mat, ], "  1. |beta| mp > cp",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")
count_mqtls(mp_cp_shared[mp_cp_shared$lower_pval_mat, ],  "  2. P mp < cp",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")
count_mqtls(mp_cp_shared[mp_cp_shared$both_conds, ],      "  3. both",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")
count_mqtls(mp_cp_shared[mp_cp_shared$one_cond, ],        "  4. at least one",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")

fwrite(mp_cp_shared, file.path(dir_in, "bn_shared_mp_cp.csv"))

#==============================================================================#----
# ALL SUBSETS: m vs c                                                          #----
#==============================================================================#----

#------------------------------------------------------------------------------#
#                     LOAD DATA & BUILD mQTL ID                                #----
#------------------------------------------------------------------------------#
m_bn <- fread(file.path(dir_in, "m", "trans_mqtls_nocis_bn_m.tsv.gz"))
c_bn <- fread(file.path(dir_in, "c", "trans_mqtls_nocis_bn_c.tsv.gz"))

m_bn$mqtl <- paste0(m_bn$phenotype_id, "_", m_bn$variant_id)
c_bn$mqtl <- paste0(c_bn$phenotype_id, "_", c_bn$variant_id)

#------------------------------------------------------------------------------#
#                     MERGE MATERNAL AND FETAL                                 #----
#------------------------------------------------------------------------------#
m_c_shared <- merge(x = m_bn, y = c_bn, by = "mqtl",
                    suffixes = c("_mat", "_fet"), sort = FALSE)

stopifnot(nrow(m_c_shared) == sum(m_bn$mqtl %in% c_bn$mqtl))
count_mqtls(m_c_shared, "All - Bonferroni in m and c",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")

#------------------------------------------------------------------------------#
#                     COMPARE MATERNAL AND FETAL                               #----
#------------------------------------------------------------------------------#
m_c_shared$higher_beta_mat <- abs(m_c_shared$b_mat) > abs(m_c_shared$b_fet)
m_c_shared$lower_pval_mat  <- m_c_shared$pval_mat < m_c_shared$pval_fet
m_c_shared$both_conds      <- m_c_shared$higher_beta_mat & m_c_shared$lower_pval_mat
m_c_shared$one_cond        <- m_c_shared$higher_beta_mat | m_c_shared$lower_pval_mat

count_mqtls(m_c_shared[m_c_shared$higher_beta_mat, ], "  1. |beta| m > c",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")
count_mqtls(m_c_shared[m_c_shared$lower_pval_mat, ],  "  2. P m < c",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")
count_mqtls(m_c_shared[m_c_shared$both_conds, ],      "  3. both",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")
count_mqtls(m_c_shared[m_c_shared$one_cond, ],        "  4. at least one",
            snp_col = "variant_id_mat", cpg_col = "phenotype_id_mat")

fwrite(m_c_shared, file.path(dir_in, "bn_shared_m_c.csv"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
