#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó
# Adapted Code From: Sofia Aguilar 
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#
# [DESCRIPTION]: For each confirmed maternal mQTL, box plots of placental DNAm
# (RNT) of the CpG by the child's genotype (left, blue) and by the mother's
# genotype (right, purple) at the SNP, in the 427 mother-child pairs.
# Genotypes are the imputed dosages rounded to 0, 1 or 2 copies of the effect
# allele; the number of placentas per genotype is shown under each box. The
# subtitle gives the maternal and fetal effects from the mutually adjusted model.
#
# [INPUT]:
# - One row per pair and candidate mQTL (script 3):
#   results/7_Maternal_mQTLs/df_cand_mat_mQTLs.rds
# - Confirmed maternal mQTLs (script 5):
#   results/7_Maternal_mQTLs/true_mat_mqtls.rds
#
# [OUTPUT]: in results/7_Maternal_mQTLs/plots_true_maternal/:
# - {mqtl}.png, {mqtl}_violin.png : box plots and violin plots per mQTL
# - boxplots_true_maternal.pdf, violins_true_maternal.pdf : all figures, one per page
# - {mqtl}_violin.tiff : publication figure for a selected mQTL

# [TEXT FOR MANUSCRIPT]
# Figure X. Placental DNA methylation by fetal and maternal genotype for a
# maternal mQTL ([CpG]-[SNP]).
# Box plots of placental DNA methylation at [CpG] (rank-normal transformed)
# by the number of copies of the effect allele ([allele]) of [SNP] carried by
# the child (A) and by the mother (B), in 427 mother-child pairs from BiSC.
# Genotypes are imputed dosages rounded to 0, 1 or 2 copies; the number of
# placentas in each genotype group is shown below each box. Boxes show the
# median and interquartile range (IQR); whiskers extend up to 1.5 times the
# IQR. In the mutually adjusted model (DNA methylation regressed on maternal
# and fetal genotype, adjusted for sex, cell type proportions, and genetic
# and methylation principal components), the maternal genotype was associated
# with methylation (coefficient = [coef_m], P = [pval_m]), while the fetal
# genotype was not (coefficient = [coef_c], P = [pval_c]).
#
# Figure X (violin version). As above, shown as violin plots: the shape of
# each violin shows the distribution of methylation within the genotype group,
# points are individual placentas, and black bars indicate the group mean.
# Both panels share the same y-axis.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
library(patchwork)

dir_plots <- "results/8_Maternal_mQTLs/plots_true_maternal"
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)

# Genotype colours: light (0 copies) to dark (2 copies)
pal_geno_m <- unname(col_mqtl_type_mp)   # mothers' purples
pal_geno_c <- unname(col_mqtl_type_cp)   # children's blues

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
# 1. Confirmed maternal mQTLs and the pair-level data of these mQTLs
true_mat <- readRDS("results/8_Maternal_mQTLs/true_mat_mqtls.rds")
df_long  <- readRDS("results/8_Maternal_mQTLs/df_cand_mat_mQTLs.rds")

df_true_mat <- df_long[df_long$mqtl %in% true_mat$mQTL, ]
stopifnot(length(unique(df_true_mat$mqtl)) == nrow(true_mat))   # every maternal mQTL has data

# One block of 427 rows per mQTL
blocks_true_mat <- split(df_true_mat, df_true_mat$mqtl)

#==============================================================================#----
# Box Plot                                                                     #----
#==============================================================================#----
# 2. One figure per maternal mQTL, saved as PNG and in one PDF
pdf(file.path(dir_plots, "boxplots_true_maternal.pdf"), width = 10, height = 5)
for (k in seq_len(nrow(true_mat))) {
  mqtl_id <- true_mat$mQTL[k]
  
  # Mutually adjusted results for the subtitle
  subtitle_k <- sprintf("Mutually adjusted model: mother coef = %.2f, P = %.1e · child coef = %.2f, P = %.1e",
                        true_mat$coef_m[k], true_mat$pval_m[k],
                        true_mat$coef_c[k], true_mat$pval_c[k])
  
  plot_k <- plot_genotype_boxplots(blocks_true_mat[[mqtl_id]], mqtl_id, subtitle_k,
                                   pal_geno_m, pal_geno_c)
  
  # File names without ":" (not allowed on some systems)
  save_plot(plot_k, file.path(dir_plots, paste0(gsub(":", "-", mqtl_id), ".png")),
            width = 10, height = 5)
  print(plot_k)
}
dev.off()

#==============================================================================#----
# Violin plots                                                                 #----
#==============================================================================#----
# 3. One violin figure per maternal mQTL, saved as PNG and in one PDF
pdf(file.path(dir_plots, "violins_true_maternal.pdf"), width = 10, height = 5)
for (k in seq_len(nrow(true_mat))) {
  mqtl_id <- true_mat$mQTL[k]
  
  subtitle_k <- sprintf("Mutually adjusted model: mother coef = %.2f, P = %.1e · child coef = %.2f, P = %.1e",
                        true_mat$coef_m[k], true_mat$pval_m[k],
                        true_mat$coef_c[k], true_mat$pval_c[k])
  
  violin_k <- plot_genotype_violins(blocks_true_mat[[mqtl_id]], mqtl_id, subtitle_k,
                                    pal_geno_m, pal_geno_c)
  
  save_plot(violin_k, file.path(dir_plots, paste0(gsub(":", "-", mqtl_id), "_violin.png")),
            width = 10, height = 5)
  print(violin_k)
}
dev.off()

# 4. Publication figure for one selected mQTL: TIFF, 90 x 90 mm, 600 dpi
mqtl_pub <- true_mat$mQTL[1]                  # replace with the mQTL to publish
violin_pub <- plot_genotype_violins(blocks_true_mat[[mqtl_pub]], mqtl_pub, NULL,
                                    pal_geno_m, pal_geno_c)
ggsave(file.path(dir_plots, paste0(gsub(":", "-", mqtl_pub), "_violin.tiff")),
       plot = violin_pub, width = 90, height = 90, units = "mm", dpi = 600, compression = "lzw")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----