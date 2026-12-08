#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Quick QC of the GWAMA meta-analysis results. For each
# meta-analysis (mp, cp, m),  plots the distribution of beta, SE, -log10(P), 
# Q-test P-value and I2, for all these
# mQTLs and for those passing the Bonferroni threshold. Also checks how often
# BiSC and INMA effects go in the same direction.
#
# Bonferroni threshold: 0.05 / (number of SNPs x number of CpGs tested)
#   = 0.05 / (5,075,839 x 790,664) = 1.2e-14

# Note: each cohort only reported associations with P <= 1e-5, so the
# meta-analysis P-values are not expected to be uniform; QQ plots and
# genomic inflation (lambda) are not meaningful here.

# [INPUT]:  GWAMA results per meta-analysis:
#   results/5_Meta_mQTLs/{mp,cp,m}/mqtl_meta_{mp,cp,m}.rds
#   Main columns: rs_number (QTL), reference_allele (effect allele),
#   other_allele, eaf, beta, se, z, p-value, _-log10_p-value, q_statistic,
#   q_p-value, i2, n_studies, n_samples, effects (direction per cohort)

# [OUTPUT]: 
# [OUTPUT]: per meta-analysis, in results/5_Meta_mQTLs/{mp,cp,m}/qc/:
# - qc_{mp,cp,m}_*.png / _all.pdf : distributions, mQTLs in both cohorts
# - qc_{mp,cp,m}_bf_*.png / _all.pdf : distributions, Bonferroni mQTLs


#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_functions.R")
source("script/00_template_plot.R")

# Bonferroni threshols (SNPs X CpGs tested in BiSC)
bf_cutoff <- 1.2e-14

#==============================================================================#----
# Paired mothers (mp): BiSC mp + INMA paired mothers                           #----
#==============================================================================#----

meta_mp <- readRDS("results/5_Meta_mQTLs/mp/mqtl_meta_mp.rds")

# Bonferroni mQTLs
meta_mp_bonf <- meta_mp[meta_mp[["p-value"]] < bf_cutoff, ]
nrow(meta_mp_bonf)

# 4. Distribution plots
save_qc_plots(meta_mp, "mp, all", "results/5_Meta_mQTLs/mp/qc/qc_mp")
save_qc_plots(meta_mp_bonf, "mp, Bonferroni",   "results/5_Meta_mQTLs/mp/qc/qc_mp_bf")

#==============================================================================#----
# Paired children (cp): BiSC cp + INMA paired children                         #----
#==============================================================================#----

meta_cp <- readRDS("results/5_Meta_mQTLs/cp/mqtl_meta_cp.rds")

# Bonferroni mQTLs
meta_cp_bonf <- meta_cp[meta_cp[["p-value"]] < bf_cutoff, ]
nrow(meta_cp_bonf)

# 4. Distribution plots
save_qc_plots(meta_cp, "cp, all", "results/5_Meta_mQTLs/cp/qc/qc_cp")
save_qc_plots(meta_cp_bonf, "cp, Bonferroni",   "results/5_Meta_mQTLs/cp/qc/qc_cp_bf")

#==============================================================================#----
# All mothers (m): BiSC m + INMA paired mothers (all INMA mothers are paired)  #----
#==============================================================================#----

meta_m <- readRDS("results/5_Meta_mQTLs/m/mqtl_meta_m.rds")

# Bonferroni mQTLs
meta_m_bonf <- meta_m[meta_m[["p-value"]] < bf_cutoff, ]

# 4. Distribution plots
save_qc_plots(meta_m, "m, all", "results/5_Meta_mQTLs/m/qc/qc_m")
save_qc_plots(meta_m_bonf, "m, Bonferroni",   "results/5_Meta_mQTLs/m/qc/qc_m_bf")

#==============================================================================#----
# Extra: interactive plots                                                     #----
#==============================================================================#----
# To look at any distribution interactively, without saving it, call
# plot_distribution() on one column. It returns a ggplot object, so it shows
# in the Plots pane when run. Arguments:
#   x     : numeric column to plot
#   title : plot title
#   xlab  : x-axis label
#   bins  : number of histogram bars (optional, default 100)
#
# Examples:
# plot_distribution(meta_mp_both$beta, "Beta: mp, both cohorts", "Meta-analysis beta")
# plot_distribution(meta_cp_bonf$se, "SE: cp, Bonferroni", "Meta-analysis SE")
# plot_distribution(meta_m_both[["q_p-value"]], "Q-test P-value: m, both cohorts", "Q-test P-value")
# plot_distribution(meta_mp_both$i2, "I2: mp, both cohorts", "I2", bins = 50)
#
# Column names with "-" (e.g. "p-value", "q_p-value", "_-log10_p-value") need
# double brackets: df[["p-value"]], since df$p-value would be read as a subtraction.

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----