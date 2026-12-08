#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted from: Abril Garrido
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: For each meta-analysis (mp, cp, m), scatter plots of the
# -log10(P) against the signed SNP-CpG distance (SNP position minus CpG
# position, in Mb, window +/- 10 Mb), for mQTLs with SNP and CpG on the same
# chromosome (cis_long and trans_s; trans_d have no distance). One plot per
# P-value set (all, suggestive P <= 5e-8, Bonferroni P <= 1.2e-14) and one with
# the three sets overlaid. Vertical dashed lines at +/- 2 Mb mark the cis_long /
# trans_s boundary; horizontal dashed lines mark the suggestive and Bonferroni
# thresholds.
# Colours: mothers (mp, m) col_pval_mp, children (cp) col_pval_cp.
#
# [INPUT]: characterised mQTLs per meta-analysis:
#   results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{mp,cp,m}.rds
#
# [OUTPUT]: in results/6_Charact_Meta_mQTLs/8_logp_vs_distance/:
# - logp_vs_dist_{all,sugg,bn}_{mp,cp,m}.png : one plot per P-value set
# - logp_vs_dist_sets_{mp,cp,m}.png          : three sets overlaid
# - logp_vs_dist_{mp,cp,m}.pdf               : all plots of the subset
#
# [TEXT FOR MANUSCRIPT]
# Figure. Significance of same-chromosome mQTLs by SNP-CpG distance.
# -log10(P) of each mQTL against the distance between its SNP and CpG (SNP
# position minus CpG position, in Mb), for mQTLs with both on the same
# chromosome, coloured by significance. Vertical dashed lines at +/- 2 Mb
# separate cis_long from trans_s mQTLs; horizontal dashed lines indicate the
# suggestive (P = 5e-8) and Bonferroni (P = 1.2e-14) thresholds.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

dir_out <- "results/6_Charact_Meta_mQTLs/8_logp_vs_distance"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")

# 2. One plot per P-value set
logp_dist_all_mp  <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance, mp, all",        col_pval_mp, sets = "all")
logp_dist_sugg_mp <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance, mp, suggestive", col_pval_mp, sets = "sugg")
logp_dist_bn_mp   <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance, mp, Bonferroni", col_pval_mp, sets = "bn")

# 3. Three sets overlaid
logp_dist_sets_mp <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance, mp", col_pval_mp)

# 4. Save
save_plot(logp_dist_all_mp,  file.path(dir_out, "logp_vs_dist_all_mp.png"),  width = 8, height = 4.5)
save_plot(logp_dist_sugg_mp, file.path(dir_out, "logp_vs_dist_sugg_mp.png"), width = 8, height = 4.5)
save_plot(logp_dist_bn_mp,   file.path(dir_out, "logp_vs_dist_bn_mp.png"),   width = 8, height = 4.5)
save_plot(logp_dist_sets_mp, file.path(dir_out, "logp_vs_dist_sets_mp.png"), width = 8, height = 4.5)

pdf(file.path(dir_out, "logp_vs_dist_mp.pdf"), width = 8, height = 4.5)
print(logp_dist_all_mp); print(logp_dist_sugg_mp); print(logp_dist_bn_mp); print(logp_dist_sets_mp)
dev.off()

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data
mqtl_cp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")

# 2. One plot per P-value set
logp_dist_all_cp  <- plot_logp_vs_distance(mqtl_cp, "-log10(P) vs distance, cp, all",        col_pval_cp, sets = "all")
logp_dist_sugg_cp <- plot_logp_vs_distance(mqtl_cp, "-log10(P) vs distance, cp, suggestive", col_pval_cp, sets = "sugg")
logp_dist_bn_cp   <- plot_logp_vs_distance(mqtl_cp, "-log10(P) vs distance, cp, Bonferroni", col_pval_cp, sets = "bn")

# 3. Three sets overlaid
logp_dist_sets_cp <- plot_logp_vs_distance(mqtl_cp, "-log10(P) vs distance, cp", col_pval_cp)

# 4. Save
save_plot(logp_dist_all_cp,  file.path(dir_out, "logp_vs_dist_all_cp.png"),  width = 8, height = 4.5)
save_plot(logp_dist_sugg_cp, file.path(dir_out, "logp_vs_dist_sugg_cp.png"), width = 8, height = 4.5)
save_plot(logp_dist_bn_cp,   file.path(dir_out, "logp_vs_dist_bn_cp.png"),   width = 8, height = 4.5)
save_plot(logp_dist_sets_cp, file.path(dir_out, "logp_vs_dist_sets_cp.png"), width = 8, height = 4.5)

pdf(file.path(dir_out, "logp_vs_dist_cp.pdf"), width = 8, height = 4.5)
print(logp_dist_all_cp); print(logp_dist_sugg_cp); print(logp_dist_bn_cp); print(logp_dist_sets_cp)
dev.off()


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----