#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]:check that your two proposed loci pass the final definition (S4).If HECTD1 or GBX2 i

true_mat_meta <- readRDS("results/8_Maternal_mQTLs/true_mat_mqtls_meta.rds")   # 84 (S4)
tapply(true_mat_meta$pval_lm_mat, true_mat_meta$cpg_gene, min)                  # 15 CpGs and their best P
true_mat_meta[grepl("HECTD1|GBX2", true_mat_meta$cpg_gene),
              c("CpG", "cpg_gene", "snp_rs_mat", "snp_locus_mat", "snp_gene_mat", "pval_lm_mat", "pval_lm_fet")]

# ANKRD11;ANKRD11;ANKRD11;ANKRD11 
# 3.08e-10                                                       3.32e-10 
# CAMK2B;CAMK2B;CAMK2B;CAMK2B;CAMK2B;CAMK2B;CAMK2B;CAMK2B;CAMK2B                   CYB561D1;CYB561D1;CYB561D1;CYB561D1;CYB561D1 
# 9.54e-10                                                       2.63e-10 
# FAM169A;FAM169A                                                         HOXC13 
# 5.61e-09                                                       1.39e-09 
# LOC284395                                                           TBCD 
# 4.27e-09                                                       2.57e-10 
# ZNF714 


res <- readRDS("results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds")
cand <- res[grepl("HECTD1|GBX2", res$cpg_gene), ]
cand <- cand[order(cand$CpG, cand$pval_lm_mat), ]
cand[!duplicated(cand$CpG),                                   # strongest SNP per CpG
     c("CpG", "cpg_gene", "snp_rs_mat", "snp_gene_mat", "pval_lm_mat", "pval_lm_fet",
       "direction_lm_mat", "q_pval_lm_mat",
       "origin_S0_mat1e5_fet1e5", "origin_S1_fet005", "origin_S2_mat1e8_fet005",
       "origin_S3_fet005_consist", "origin_S4_mat1e8_fet005_consist")]
# CpG  cpg_gene snp_rs_mat   snp_gene_mat pval_lm_mat pval_lm_fet direction_lm_mat q_pval_lm_mat origin_S0_current origin_S1_fet005 origin_S2_mat1e8_fet005
# 113  cg00551389 GBX2;GBX2 rs61361683  DOCK1:FAM196A    1.11e-15    4.21e-08               --      0.000813              both             both                    both
# 1338 cg20036982    HECTD1 rs12926059 ZFP90:RNU4-36P    3.84e-11    2.47e-04               ++      0.416125          maternal             both                    both
# origin_S3_fet005_consist origin_S4_mat1e8_fet005_consist
# 113                      both                            both
# 1338                     both                            both

# GBX2 (cg00551389) has a maternal and a fetal effect. Maternal P = 1.1e-15, fetal P = 4.2e-8, 
# so it's "both" in every scenario, S0 included. It was maternal only in BiSC alone, which 
# is why it appeared as the forest plot example. The meta-analysis also shows clear 
# heterogeneity between the cohorts (Q P = 0.0008)
# 
# HECTD1 (cg20036982) passes everything except the fetal threshold. Its maternal P is 3.8e-11,
# so it passes even the 1e-8 threshold. The direction is the same in both cohorts and the heterogeneity 
# is low (Q P = 0.42). It drops from S1 onwards only because the fetal P is 2.5e-4, below the 0.05 cut-off. 
# So it's a strong, replicated maternal effect plus a weaker fetal one. Whether it counts as "maternal" 
# depends on whether you require the fetal effect to be absent, or just much smaller.


cand[!duplicated(cand$CpG), c("CpG", "cpg_gene", "coef_lm_mat", "se_lm_mat", "coef_lm_fet", "se_lm_fet")]
#             CpG  cpg_gene coef_lm_mat se_lm_mat coef_lm_fet se_lm_fet
# 113  cg00551389 GBX2;GBX2   -0.524512  0.065402   -0.340665  0.062098
# 1338 cg20036982    HECTD1    0.378091  0.057156    0.204588  0.055787

# The maternal mQTLs are the 15 S4 CpGs. Each has a strong, replicated maternal 
# effect and no detectable fetal effect (fetal P ≥ 0.05). The candidate loci for 
# the downstream work (genes, eFORGE, EWAS Catalog) should come from these. 
# Script 13 on the 13 loci will show which genes are there.
# 
# HECTD1/AGRP and GBX2 are loci where the maternal and fetal genotypes both act, 
# in the same direction, with the maternal effect somewhat larger. That's still interesting,
# and for AGRP it's biologically plausible (the mother's and the child's appetite / growth pathways). 
# But they belong in the "both" group, not among the maternal mQTLs.
# 
# The BMI colocalisation for the AGRP locus still makes sense, as long as you frame 
# it as a shared maternal–fetal locus rather than a maternal one.

