#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Shadow analysis: checks that the meta-analyses run
# independently by Joana (J) and Itziar (I) give the same results. For each
# meta-analysis, mQTLs present in both cohorts are matched by mQTL ID, and
# betas and -log10(P) are compared (correlation, maximum difference, and
# scatter plots with the identity line). Identical analyses give r = 1 and all
# points on the line.

# [INPUT]:
# - Joana: results/5_Meta_mQTLs/{m,mp,cp}/mqtl_meta_{m,mp,cp}.rds (GWAMA output)
# - Itziar: results/INMA_results/mqtl_meta_qc_{m,mp,cp}.rds
#
# [OUTPUT]: per meta-analysis, in results/5_Meta_mQTLs/{m,mp,cp}/:
# - corrplot_coefs_metas_*.png : betas, J vs I
# - corrplot_log10p_metas_*.png : -log10(P), J vs I

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
meta_j_mp <- readRDS("results/5_Meta_mQTLs/mp/mqtl_meta_mp.rds") 
meta_i_mp <- readRDS("results/INMA_results/mqtl_meta_qc_mp.rds") # 60,077

# Match by mQTL ID
cmp_mp <- merge(
  data.frame(mqtl = meta_j_mp$rs_number, beta_j = meta_j_mp$beta, pval_j = meta_j_mp$`p-value`),
  data.frame(mqtl = meta_i_mp$rs_number, beta_i = meta_i_mp$coef, pval_i = meta_i_mp$pval),
  by = "mqtl")

p_beta_mp <- plot_concordance(cmp_mp$beta_j, cmp_mp$beta_i,
                              "Betas, meta-analysis mp: Joana vs Itziar", "Beta (J)", "Beta (I)")
p_pval_mp <- plot_concordance(-log10(cmp_mp$pval_j), -log10(cmp_mp$pval_i),
                              "-log10(P), meta-analysis mp: Joana vs Itziar", "-log10(P) (J)", "-log10(P) (I)")
save_plot(p_beta_mp, "results/5_Meta_mQTLs/mp/qc/corrplot_coefs_metas_mp.png",  width = 7, height = 6)
save_plot(p_pval_mp, "results/5_Meta_mQTLs/mp/qc/corrplot_log10p_metas_mp.png", width = 7, height = 6)

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
meta_j_cp <- readRDS("results/5_Meta_mQTLs/cp/mqtl_meta_cp.rds")
meta_i_cp <- readRDS("results/INMA_results/mqtl_meta_qc_cp.rds") # 483495

cmp_cp <- merge(
  data.frame(mqtl = meta_j_cp$rs_number, beta_j = meta_j_cp$beta, pval_j = meta_j_cp$`p-value`),
  data.frame(mqtl = meta_i_cp$rs_number, beta_i = meta_i_cp$coef, pval_i = meta_i_cp$pval),
  by = "mqtl")

p_beta_cp <- plot_concordance(cmp_cp$beta_j, cmp_cp$beta_i,
                              "Betas, meta-analysis cp: Joana vs Itziar", "Beta (J)", "Beta (I)")
p_pval_cp <- plot_concordance(-log10(cmp_cp$pval_j), -log10(cmp_cp$pval_i),
                              "-log10(P), meta-analysis cp: Joana vs Itziar", "-log10(P) (J)", "-log10(P) (I)")
save_plot(p_beta_cp, "results/5_Meta_mQTLs/cp/qc/corrplot_coefs_metas_cp.png",  width = 7, height = 6)
save_plot(p_pval_cp, "results/5_Meta_mQTLs/cp/qc/corrplot_log10p_metas_cp.png", width = 7, height = 6)

#==============================================================================#----
# All mothers (m)                                                              #----
#==============================================================================#----

meta_j_m <- readRDS("results/5_Meta_mQTLs/m/mqtl_meta_m.rds") #
meta_i_m <- readRDS("results/INMA_results/mqtl_meta_qc_m.rds") # 64,916
names(meta_j_m)

# Match by mQTL ID
cmp_m <- merge(
  data.frame(mqtl = meta_j_m$rs_number, beta_j = meta_j_m$beta, pval_j = meta_j_m$`p-value`),
  data.frame(mqtl = meta_i_m$rs_number, beta_i = meta_i_m$coef, pval_i = meta_i_m$pval),
  by = "mqtl")

# Plots
p_beta_m <- plot_concordance(cmp_m$beta_j, cmp_m$beta_i,
                             "Betas, meta-analysis m: Joana vs Itziar", "Beta (J)", "Beta (I)")
p_pval_m <- plot_concordance(-log10(cmp_m$pval_j), -log10(cmp_m$pval_i),
                             "-log10(P), meta-analysis m: Joana vs Itziar", "-log10(P) (J)", "-log10(P) (I)")
save_plot(p_beta_m, "results/5_Meta_mQTLs/m/qc/corrplot_coefs_metas_m.png",  width = 7, height = 6)
save_plot(p_pval_m, "results/5_Meta_mQTLs/m/qc/corrplot_log10p_metas_m.png", width = 7, height = 6)


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----


