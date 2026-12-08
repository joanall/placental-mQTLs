#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted from: Abril Garrido
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: For each meta-analysis (mp, cp, m), histograms of the signed
# SNP-CpG distance (SNP position minus CpG position, in Mb) for mQTLs with SNP
# and CpG on the same chromosome (cis_long and trans_s; trans_d have no
# distance). Negative values: SNP before the CpG; positive: SNP after.
# Three windows (+/- 2.5, 5 and 10 Mb), each for all, suggestive (P <= 5e-8)
# and Bonferroni (P <= 1.2e-14) mQTLs. Dashed lines at +/- 2 Mb mark the
# cis_long / trans_s boundary; the empty range around 0 (+/- 0.5 Mb) are the
# cis pairs removed in TensorQTL.
# Colours: mothers (mp, m) col_pval_mp, children (cp) col_pval_cp.
#
# [INPUT]: characterised mQTLs per meta-analysis:
#   results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{mp,cp,m}.rds
#
# [OUTPUT]: in results/6_Charact_Meta_mQTLs/6_distance_histogram/:
# - dist_hist_{2.5,5,10}Mb_{all,sugg,bn}_{mp,cp,m}.png : one histogram per window and set
# - dist_hist_{mp,cp,m}.pdf                            : all plots of the subset
# - dist_hist_sets_{2.5,5,10}Mb_{mp,cp,m}.png : all, suggestive and Bonferroni overlaid
# [TEXT FOR MANUSCRIPT]
# Figure. Distribution of SNP-CpG distances for same-chromosome mQTLs.
# Histograms of the distance between the SNP and the CpG (SNP position minus
# CpG position, in Mb) for mQTLs with both on the same chromosome. Dashed lines
# at +/- 2 Mb separate cis_long from trans_s mQTLs.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

dir_out <- "results/6_Charact_Meta_mQTLs/6_distance_histogram"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data; suggestive and Bonferroni subsets
mqtl_mp      <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")
mqtl_mp_sugg <- mqtl_mp[mqtl_mp$pval_sug, ]
mqtl_mp_bn   <- mqtl_mp[mqtl_mp$pval_bn, ]

# 2. Window +/- 2.5 Mb
dist_2.5_all_mp  <- plot_distance_hist(mqtl_mp,      2.5, "SNP-CpG distance, mp, all",        col_pval_mp["all"])
dist_2.5_sugg_mp <- plot_distance_hist(mqtl_mp_sugg, 2.5, "SNP-CpG distance, mp, suggestive", col_pval_mp["sugg"])
dist_2.5_bn_mp   <- plot_distance_hist(mqtl_mp_bn,   2.5, "SNP-CpG distance, mp, Bonferroni", col_pval_mp["bn"])

# 3. Window +/- 5 Mb
dist_5_all_mp  <- plot_distance_hist(mqtl_mp,      5, "SNP-CpG distance, mp, all",        col_pval_mp["all"])
dist_5_sugg_mp <- plot_distance_hist(mqtl_mp_sugg, 5, "SNP-CpG distance, mp, suggestive", col_pval_mp["sugg"])
dist_5_bn_mp   <- plot_distance_hist(mqtl_mp_bn,   5, "SNP-CpG distance, mp, Bonferroni", col_pval_mp["bn"])

# 4. Window +/- 10 Mb
dist_10_all_mp  <- plot_distance_hist(mqtl_mp,      10, "SNP-CpG distance, mp, all",        col_pval_mp["all"])
dist_10_sugg_mp <- plot_distance_hist(mqtl_mp_sugg, 10, "SNP-CpG distance, mp, suggestive", col_pval_mp["sugg"])
dist_10_bn_mp   <- plot_distance_hist(mqtl_mp_bn,   10, "SNP-CpG distance, mp, Bonferroni", col_pval_mp["bn"])

# 5. All, suggestive and Bonferroni in one histogram, per window
dist_sets_2.5_mp <- plot_distance_hist_sets(mqtl_mp, 2.5, "SNP-CpG distance, mp", col_pval_mp)
dist_sets_5_mp   <- plot_distance_hist_sets(mqtl_mp, 5,   "SNP-CpG distance, mp", col_pval_mp)
dist_sets_10_mp  <- plot_distance_hist_sets(mqtl_mp, 10,  "SNP-CpG distance, mp", col_pval_mp)

# 5. Save
save_plot(dist_2.5_all_mp,  file.path(dir_out, "dist_hist_2.5Mb_all_mp.png"),  width = 8, height = 4.5)
save_plot(dist_2.5_sugg_mp, file.path(dir_out, "dist_hist_2.5Mb_sugg_mp.png"), width = 8, height = 4.5)
save_plot(dist_2.5_bn_mp,   file.path(dir_out, "dist_hist_2.5Mb_bn_mp.png"),   width = 8, height = 4.5)
save_plot(dist_5_all_mp,    file.path(dir_out, "dist_hist_5Mb_all_mp.png"),    width = 8, height = 4.5)
save_plot(dist_5_sugg_mp,   file.path(dir_out, "dist_hist_5Mb_sugg_mp.png"),   width = 8, height = 4.5)
save_plot(dist_5_bn_mp,     file.path(dir_out, "dist_hist_5Mb_bn_mp.png"),     width = 8, height = 4.5)
save_plot(dist_10_all_mp,   file.path(dir_out, "dist_hist_10Mb_all_mp.png"),   width = 8, height = 4.5)
save_plot(dist_10_sugg_mp,  file.path(dir_out, "dist_hist_10Mb_sugg_mp.png"),  width = 8, height = 4.5)
save_plot(dist_10_bn_mp,    file.path(dir_out, "dist_hist_10Mb_bn_mp.png"),    width = 8, height = 4.5)
save_plot(dist_sets_2.5_mp, file.path(dir_out, "dist_hist_sets_2.5Mb_mp.png"), width = 8, height = 4.5)
save_plot(dist_sets_5_mp,   file.path(dir_out, "dist_hist_sets_5Mb_mp.png"),   width = 8, height = 4.5)
save_plot(dist_sets_10_mp,  file.path(dir_out, "dist_hist_sets_10Mb_mp.png"),  width = 8, height = 4.5)

pdf(file.path(dir_out, "dist_hist_mp.pdf"), width = 8, height = 4.5)
print(dist_2.5_all_mp); print(dist_2.5_sugg_mp); print(dist_2.5_bn_mp); print(dist_sets_2.5_mp)
print(dist_5_all_mp);   print(dist_5_sugg_mp);   print(dist_5_bn_mp); print(dist_sets_5_mp)
print(dist_10_all_mp);  print(dist_10_sugg_mp);  print(dist_10_bn_mp); print(dist_sets_10_mp)
dev.off()

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data; suggestive and Bonferroni subsets
mqtl_cp      <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")
mqtl_cp_sugg <- mqtl_cp[mqtl_cp$pval_sug, ]
mqtl_cp_bn   <- mqtl_cp[mqtl_cp$pval_bn, ]

# 2. Window +/- 2.5 Mb
dist_2.5_all_cp  <- plot_distance_hist(mqtl_cp,      2.5, "SNP-CpG distance, cp, all",        col_pval_cp["all"])
dist_2.5_sugg_cp <- plot_distance_hist(mqtl_cp_sugg, 2.5, "SNP-CpG distance, cp, suggestive", col_pval_cp["sugg"])
dist_2.5_bn_cp   <- plot_distance_hist(mqtl_cp_bn,   2.5, "SNP-CpG distance, cp, Bonferroni", col_pval_cp["bn"])

# 3. Window +/- 5 Mb
dist_5_all_cp  <- plot_distance_hist(mqtl_cp,      5, "SNP-CpG distance, cp, all",        col_pval_cp["all"])
dist_5_sugg_cp <- plot_distance_hist(mqtl_cp_sugg, 5, "SNP-CpG distance, cp, suggestive", col_pval_cp["sugg"])
dist_5_bn_cp   <- plot_distance_hist(mqtl_cp_bn,   5, "SNP-CpG distance, cp, Bonferroni", col_pval_cp["bn"])

# 4. Window +/- 10 Mb
dist_10_all_cp  <- plot_distance_hist(mqtl_cp,      10, "SNP-CpG distance, cp, all",        col_pval_cp["all"])
dist_10_sugg_cp <- plot_distance_hist(mqtl_cp_sugg, 10, "SNP-CpG distance, cp, suggestive", col_pval_cp["sugg"])
dist_10_bn_cp   <- plot_distance_hist(mqtl_cp_bn,   10, "SNP-CpG distance, cp, Bonferroni", col_pval_cp["bn"])

# 5. All, suggestive and Bonferroni in one histogram, per window
dist_sets_2.5_cp <- plot_distance_hist_sets(mqtl_cp, 2.5, "SNP-CpG distance, cp", col_pval_cp)
dist_sets_5_cp   <- plot_distance_hist_sets(mqtl_cp, 5,   "SNP-CpG distance, cp", col_pval_cp)
dist_sets_10_cp  <- plot_distance_hist_sets(mqtl_cp, 10,  "SNP-CpG distance, cp", col_pval_cp)


# 5. Save
save_plot(dist_2.5_all_cp,  file.path(dir_out, "dist_hist_2.5Mb_all_cp.png"),  width = 8, height = 4.5)
save_plot(dist_2.5_sugg_cp, file.path(dir_out, "dist_hist_2.5Mb_sugg_cp.png"), width = 8, height = 4.5)
save_plot(dist_2.5_bn_cp,   file.path(dir_out, "dist_hist_2.5Mb_bn_cp.png"),   width = 8, height = 4.5)
save_plot(dist_5_all_cp,    file.path(dir_out, "dist_hist_5Mb_all_cp.png"),    width = 8, height = 4.5)
save_plot(dist_5_sugg_cp,   file.path(dir_out, "dist_hist_5Mb_sugg_cp.png"),   width = 8, height = 4.5)
save_plot(dist_5_bn_cp,     file.path(dir_out, "dist_hist_5Mb_bn_cp.png"),     width = 8, height = 4.5)
save_plot(dist_10_all_cp,   file.path(dir_out, "dist_hist_10Mb_all_cp.png"),   width = 8, height = 4.5)
save_plot(dist_10_sugg_cp,  file.path(dir_out, "dist_hist_10Mb_sugg_cp.png"),  width = 8, height = 4.5)
save_plot(dist_10_bn_cp,    file.path(dir_out, "dist_hist_10Mb_bn_cp.png"),    width = 8, height = 4.5)
save_plot(dist_sets_2.5_cp, file.path(dir_out, "dist_hist_sets_2.5Mb_cp.png"), width = 8, height = 4.5)
save_plot(dist_sets_5_cp,   file.path(dir_out, "dist_hist_sets_5Mb_cp.png"),   width = 8, height = 4.5)
save_plot(dist_sets_10_cp,  file.path(dir_out, "dist_hist_sets_10Mb_cp.png"),  width = 8, height = 4.5)


pdf(file.path(dir_out, "dist_hist_cp.pdf"), width = 8, height = 4.5)
print(dist_2.5_all_cp); print(dist_2.5_sugg_cp); print(dist_2.5_bn_cp); print(dist_sets_2.5_mp)
print(dist_5_all_cp);   print(dist_5_sugg_cp);   print(dist_5_bn_cp); print(dist_sets_5_mp)
print(dist_10_all_cp);  print(dist_10_sugg_cp);  print(dist_10_bn_cp); print(dist_sets_10_mp)
dev.off()


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----