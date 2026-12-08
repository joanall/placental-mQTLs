#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Exploratory, BiSC only. Quick overview of possible maternal
# and fetal mQTLs, before the meta-analysis:
#   1. Bonferroni mQTLs found only in the maternal genotypes, only in the fetal
#      genotypes, or in both: paired subsets (mp vs cp) and all subsets (m vs c)
#   2. Suggestive mQTLs in all mothers (m): how many are also suggestive in
#      paired mothers (mp) and in paired children (cp)
# "Only maternal" means Bonferroni in the mothers and NOT Bonferroni in the
# children: the mQTL can still be significant in the children at a weaker
# P-value. Maternal vs fetal origin is tested properly in Step 8 (mutually
# adjusted models). Not used downstream.
# mQTL ID: CpG_SNP (e.g. cg07461501_1:26555779:C_G), same order as from Step 5.

# [INPUT]: from 1_Get_Bonferroni_Suggestive_mQTLs.R
# - results/3_Analyse_cohort_mQTLs/{mp,cp,m,c}/trans_mqtls_nocis_bn_{mp,cp,m,c}.tsv.gz
# - results/3_Analyse_cohort_mQTLs/{m,mp,cp}/trans_mqtls_nocis_sugg_{m,mp,cp}.tsv.gz

# [OUTPUT]: in results/3_Analyse_cohort_mQTLs/:
# - bn_only_cp_vs_mp.csv : Bonferroni in paired children, not in paired mothers
# - bn_only_mp_vs_cp.csv : Bonferroni in paired mothers, not in paired children
# - bn_only_c_vs_m.csv   : Bonferroni in all children, not in all mothers
# - bn_only_m_vs_c.csv   : Bonferroni in all mothers, not in all children
# - sugg_m_overlap_mp_cp.tsv.gz : suggestive mQTLs in all mothers, with
#   in_mp_sugg / in_cp_sugg (TRUE if also suggestive in paired mothers /
#   paired children)

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(data.table)
source("script/00_functions.R")   # count_mqtls()

dir_in <- "results/3_Analyse_cohort_mQTLs"

#==============================================================================#----
# LOAD BONFERRONI mQTLs & BUILD mQTL ID                                        #----
#==============================================================================#----
mp_bn <- fread(file.path(dir_in, "mp", "trans_mqtls_nocis_bn_mp.tsv.gz"))
cp_bn <- fread(file.path(dir_in, "cp", "trans_mqtls_nocis_bn_cp.tsv.gz"))
m_bn  <- fread(file.path(dir_in, "m",  "trans_mqtls_nocis_bn_m.tsv.gz"))
c_bn  <- fread(file.path(dir_in, "c",  "trans_mqtls_nocis_bn_c.tsv.gz"))

mp_bn$mqtl <- paste0(mp_bn$phenotype_id, "_", mp_bn$variant_id)
cp_bn$mqtl <- paste0(cp_bn$phenotype_id, "_", cp_bn$variant_id)
m_bn$mqtl  <- paste0(m_bn$phenotype_id,  "_", m_bn$variant_id)
c_bn$mqtl  <- paste0(c_bn$phenotype_id,  "_", c_bn$variant_id)

# Check: one row per mQTL in each subset
stopifnot(!anyDuplicated(mp_bn$mqtl), !anyDuplicated(cp_bn$mqtl),
          !anyDuplicated(m_bn$mqtl),  !anyDuplicated(c_bn$mqtl))

count_mqtls(mp_bn, "Bonferroni - paired mothers (mp)")
count_mqtls(cp_bn, "Bonferroni - paired children (cp)")
count_mqtls(m_bn,  "Bonferroni - all mothers (m)")
count_mqtls(c_bn,  "Bonferroni - all children (c)")

#==============================================================================#----
# PAIRED SUBSETS: mp vs cp                                                     #----
#==============================================================================#----
cp_only_bn <- cp_bn[!(cp_bn$mqtl %in% mp_bn$mqtl), ]   # fetal only
mp_only_bn <- mp_bn[!(mp_bn$mqtl %in% cp_bn$mqtl), ]   # maternal only
mp_cp_bn   <- mp_bn[mp_bn$mqtl %in% cp_bn$mqtl, ]      # in both

count_mqtls(cp_only_bn, "Paired - Bonferroni only in cp")
count_mqtls(mp_only_bn, "Paired - Bonferroni only in mp")
count_mqtls(mp_cp_bn,   "Paired - Bonferroni in mp and cp")

# Check: the three groups add up to all mQTLs of each subset
stopifnot(nrow(cp_only_bn) + nrow(mp_cp_bn) == nrow(cp_bn),
          nrow(mp_only_bn) + nrow(mp_cp_bn) == nrow(mp_bn))

fwrite(cp_only_bn, file.path(dir_in, "bn_only_cp_vs_mp.csv"))
fwrite(mp_only_bn, file.path(dir_in, "bn_only_mp_vs_cp.csv"))

#==============================================================================#----
# ALL SUBSETS: m vs c                                                          #----
#==============================================================================#----
c_only_bn <- c_bn[!(c_bn$mqtl %in% m_bn$mqtl), ]       # fetal only
m_only_bn <- m_bn[!(m_bn$mqtl %in% c_bn$mqtl), ]       # maternal only
m_c_bn    <- m_bn[m_bn$mqtl %in% c_bn$mqtl, ]          # in both

count_mqtls(c_only_bn, "All - Bonferroni only in c")
count_mqtls(m_only_bn, "All - Bonferroni only in m")
count_mqtls(m_c_bn,    "All - Bonferroni in m and c")

stopifnot(nrow(c_only_bn) + nrow(m_c_bn) == nrow(c_bn),
          nrow(m_only_bn) + nrow(m_c_bn) == nrow(m_bn))

fwrite(c_only_bn, file.path(dir_in, "bn_only_c_vs_m.csv"))
fwrite(m_only_bn, file.path(dir_in, "bn_only_m_vs_c.csv"))

#==============================================================================#----
# SUGGESTIVE mQTLs IN ALL MOTHERS: OVERLAP WITH mp AND cp                      #----
#==============================================================================#----
# How many suggestive mQTLs of all mothers (m) are also suggestive in paired
# mothers (mp; a subset of the same mothers) and in paired children (cp)
m_sugg  <- fread(file.path(dir_in, "m",  "trans_mqtls_nocis_sugg_m.tsv.gz"))
mp_sugg <- fread(file.path(dir_in, "mp", "trans_mqtls_nocis_sugg_mp.tsv.gz"))
cp_sugg <- fread(file.path(dir_in, "cp", "trans_mqtls_nocis_sugg_cp.tsv.gz"))

m_sugg$mqtl  <- paste0(m_sugg$phenotype_id,  "_", m_sugg$variant_id)
mp_sugg$mqtl <- paste0(mp_sugg$phenotype_id, "_", mp_sugg$variant_id)
cp_sugg$mqtl <- paste0(cp_sugg$phenotype_id, "_", cp_sugg$variant_id)

m_sugg$in_mp_sugg <- m_sugg$mqtl %in% mp_sugg$mqtl
m_sugg$in_cp_sugg <- m_sugg$mqtl %in% cp_sugg$mqtl

count_mqtls(m_sugg, "Suggestive - all mothers (m)")
count_mqtls(m_sugg[m_sugg$in_mp_sugg, ], "  also suggestive in mp")
count_mqtls(m_sugg[m_sugg$in_cp_sugg, ], "  also suggestive in cp")
count_mqtls(m_sugg[m_sugg$in_mp_sugg & !m_sugg$in_cp_sugg, ], "  in mp, not in cp")
count_mqtls(m_sugg[!m_sugg$in_mp_sugg & !m_sugg$in_cp_sugg, ], "  in neither mp nor cp")
print(table(in_mp_sugg = m_sugg$in_mp_sugg, in_cp_sugg = m_sugg$in_cp_sugg))

fwrite(m_sugg, file.path(dir_in, "sugg_m_overlap_mp_cp.tsv.gz"), sep = "\t")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
