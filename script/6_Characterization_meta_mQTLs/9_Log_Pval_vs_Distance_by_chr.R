#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted from: Abril Garrido
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: As script 8, per chromosome: for each meta-analysis (mp, cp,
# m), -log10(P) against the signed SNP-CpG distance (SNP position minus CpG
# position, in Mb, window +/- 10 Mb) for same-chromosome mQTLs (cis_long and
# trans_s), with all, suggestive and Bonferroni mQTLs overlaid.
#   - one plot per chromosome (1-22), to look at each in detail
#   - one figure with the 22 chromosomes as small panels, to compare them
#     (overlaid sets, plus one figure per P-value set)
# Colours: mothers (mp, m) col_pval_mp, children (cp) col_pval_cp.
#
# [INPUT]: characterised mQTLs per meta-analysis:
#   results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{mp,cp,m}.rds
#
# [OUTPUT]: in results/6_Charact_Meta_mQTLs/9_logp_vs_distance_by_chr/{mp,cp,m}/:
# - logp_vs_dist_chr{1-22}_{mp,cp,m}.png        : one plot per chromosome
# - logp_vs_dist_allchr_{sets,all,sugg,bn}_{mp,cp,m}.png : 22 chromosomes in one figure
# - logp_vs_dist_by_chr_{mp,cp,m}.pdf          : all plots of the subset

# [TEXT FOR MANUSCRIPT]
# Figure. Significance of same-chromosome mQTLs by SNP-CpG distance, per chromosome.
# Each panel shows one chromosome (1-22). Points are mQTLs whose SNP and CpG
# lie on the same chromosome (cis_long and trans_s mQTLs), plotted by the
# distance between SNP and CpG (x-axis; SNP position minus CpG position, in Mb,
# window of +/- 10 Mb; negative values indicate that the SNP lies upstream of
# the CpG) and by -log10(P) of the meta-analysis (y-axis). Colours indicate all,
# suggestive (P <= 5e-8) and Bonferroni (P <= 1.2e-14) mQTLs, drawn in that
# order so that the most significant mQTLs are shown in front. Vertical dashed
# lines at +/- 2 Mb separate cis_long (0.5-2 Mb) from trans_s (> 2 Mb) mQTLs;
# SNP-CpG pairs within 0.5 Mb were excluded as cis. Horizontal dashed lines
# indicate the suggestive and Bonferroni significance thresholds. All panels
# share the same axes. Chromosomes without same-chromosome mQTLs are not shown.
#
# Single-set version (e.g. Bonferroni):
# Figure. Significance of Bonferroni-significant same-chromosome mQTLs by
# SNP-CpG distance, per chromosome.
# As above, restricted to mQTLs with P <= 1.2e-14 (N = 17,642 in paired
# mothers).

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

dir_out <- "results/6_Charact_Meta_mQTLs/9_logp_vs_distance_by_chr"

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")
dir_out_mp <- file.path(dir_out, "mp")
dir.create(dir_out_mp, recursive = TRUE, showWarnings = FALSE)

# 2. One plot per chromosome (three sets overlaid), saved as PNG and in one PDF
pdf(file.path(dir_out_mp, "logp_vs_dist_by_chr_mp.pdf"), width = 8, height = 4.5)
for (i in 1:22) {
  mqtl_mp_chr <- mqtl_mp[mqtl_mp$snp_chr == i, ]
  if (sum(mqtl_mp_chr$same_chr) == 0) next              # no same-chromosome mQTLs on this chromosome
  
  logp_chr_mp <- plot_logp_vs_distance(mqtl_mp_chr, paste0("-log10(P) vs distance, mp, chr ", i), col_pval_mp)
  save_plot(logp_chr_mp, file.path(dir_out_mp, paste0("logp_vs_dist_chr", i, "_mp.png")), width = 8, height = 4.5)
  print(logp_chr_mp)
}
dev.off()

# 3. All chromosomes in one figure: three sets overlaid, then one figure per set
allchr_sets_mp <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp", col_pval_mp) +
  facet_wrap(~ chr, ncol = 6)
allchr_all_mp  <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp, all", col_pval_mp, sets = "all") +
  facet_wrap(~ chr, ncol = 6)
allchr_sugg_mp <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp, suggestive", col_pval_mp, sets = "sugg") +
  facet_wrap(~ chr, ncol = 6)
allchr_bn_mp   <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp, Bonferroni", col_pval_mp, sets = "bn") +
  facet_wrap(~ chr, ncol = 6)

save_plot(allchr_sets_mp, file.path(dir_out_mp, "logp_vs_dist_allchr_sets_mp.png"), width = 16, height = 11)
save_plot(allchr_all_mp,  file.path(dir_out_mp, "logp_vs_dist_allchr_all_mp.png"),  width = 16, height = 11)
save_plot(allchr_sugg_mp, file.path(dir_out_mp, "logp_vs_dist_allchr_sugg_mp.png"), width = 16, height = 11)
save_plot(allchr_bn_mp,   file.path(dir_out_mp, "logp_vs_dist_allchr_bn_mp.png"),   width = 16, height = 11)

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")
dir_out_mp <- file.path(dir_out, "mp")
dir.create(dir_out_mp, recursive = TRUE, showWarnings = FALSE)

# 2. One plot per chromosome (three sets overlaid), saved as PNG and in one PDF
pdf(file.path(dir_out_mp, "logp_vs_dist_by_chr_mp.pdf"), width = 8, height = 4.5)
for (i in 1:22) {
  mqtl_mp_chr <- mqtl_mp[mqtl_mp$snp_chr == i, ]
  if (sum(mqtl_mp_chr$same_chr) == 0) next              # no same-chromosome mQTLs on this chromosome
  
  logp_chr_mp <- plot_logp_vs_distance(mqtl_mp_chr, paste0("-log10(P) vs distance, mp, chr ", i), col_pval_mp)
  save_plot(logp_chr_mp, file.path(dir_out_mp, paste0("logp_vs_dist_chr", i, "_mp.png")), width = 8, height = 4.5)
  print(logp_chr_mp)
}
dev.off()

# 3. All chromosomes in one figure: three sets overlaid, then one figure per set
allchr_sets_mp <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp", col_pval_mp) +
  facet_wrap(~ chr, ncol = 6)
allchr_all_mp  <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp, all", col_pval_mp, sets = "all") +
  facet_wrap(~ chr, ncol = 6)
allchr_sugg_mp <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp, suggestive", col_pval_mp, sets = "sugg") +
  facet_wrap(~ chr, ncol = 6)
allchr_bn_mp   <- plot_logp_vs_distance(mqtl_mp, "-log10(P) vs distance by chromosome, mp, Bonferroni", col_pval_mp, sets = "bn") +
  facet_wrap(~ chr, ncol = 6)

save_plot(allchr_sets_mp, file.path(dir_out_mp, "logp_vs_dist_allchr_sets_mp.png"), width = 16, height = 11)
save_plot(allchr_all_mp,  file.path(dir_out_mp, "logp_vs_dist_allchr_all_mp.png"),  width = 16, height = 11)
save_plot(allchr_sugg_mp, file.path(dir_out_mp, "logp_vs_dist_allchr_sugg_mp.png"), width = 16, height = 11)
save_plot(allchr_bn_mp,   file.path(dir_out_mp, "logp_vs_dist_allchr_bn_mp.png"),   width = 16, height = 11)


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----