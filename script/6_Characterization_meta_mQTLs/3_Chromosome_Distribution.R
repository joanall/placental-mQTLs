#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted from: Abril Garrido, Caht GPT 
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: For each meta-analysis (mp, cp, m), plots the distribution of
# the mQTLs across the genome: number of unique CpGs and unique SNPs per
# chromosome, for all, suggestive (P <= 5e-8) and Bonferroni (P <= 1.2e-14)
# mQTLs, shown as side-by-side bars. Sets are nested, so the same CpG/SNP is
# counted in each set it belongs to.

# The total height of each bar is the number of unique CpGs (or SNPs) on that
# chromosome.
# Colours: mothers (mp, m) col_pval_mp, children (cp) col_pval_cp.
#
# [INPUT]: characterised mQTLs per meta-analysis:
#   results/6_Charact_Meta_mQTLs/{mp,cp,m}/mqtl_meta_charact_{mp,cp,m}.rds
#
# [OUTPUT]: in results/6_Characterization_meta/3_chr_distribution/:
# - chr_distr_cpgs_{mp,cp,m}.png      : Plot 1, unique CpGs per chromosome
# - chr_distr_snps_{mp,cp,m}.png      : Plot 2, unique SNPs per chromosome
# - chr_distr_cpgs_snps_{mp,cp,m}.png : Plot 3, CpGs and SNPs in one figure
# - chr_distr_{mp,cp,m}.pdf           : all plots of the subset

# [TEXT FOR MANUSCRIPT]: 
# Figure. Distribution of unique CpGs 
# Bar plot of the number of unique CpGs (y-axis) on each chromosome (x-axis),
# with one bar per P-value set: all, suggestive (P <= 5e-8) and Bonferroni
# (P <= 1.2e-14). Sets are nested, so a CpG is counted in each set it belongs to.

# Figure. Distribution of unique SNPs 
# Bar plot of the number of unique SNPs (y-axis) on each chromosome (x-axis),
# with one bar per P-value set: all, suggestive (P <= 5e-8) and Bonferroni
# (P <= 1.2e-14). Sets are nested, so a SNP is counted in each set it belongs to.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

dir_out <- "results/6_Charact_Meta_mQTLs/3_chr_distribution"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")

# 2. Count CpGs & SNPs
counts_cpg_mp <- get_chr_counts(mqtl_mp, "cpg")
counts_snp_mp <- get_chr_counts(mqtl_mp, "snp")

# 2. CpG distribution 
plot_cpg_mp <- plot_chr_distribution(counts_cpg_mp, "Unique CpGs per chromosome, mp",
                                     "Number of unique CpGs", col_pval_mp)

save_plot(plot_cpg_mp, file.path(dir_out, "1a_chr_distr_cpgs_mp.png"), width = 10, height = 5)

# 3. SNPs  Distribution -
plot_snp_mp <- plot_chr_distribution(counts_snp_mp, "Unique SNPs per chromosome, mp",
                                     "Number of unique SNPs", col_pval_mp)
save_plot(plot_snp_mp, file.path(dir_out, "chr_distr_snps_mp.png"), width = 10, height = 5)

# 4. CpGs and SNPs in one figure - Plot 3
counts_cpg_mp$feature <- "CpGs"
counts_snp_mp$feature <- "SNPs"
counts_both_mp <- rbind(counts_cpg_mp, counts_snp_mp)
plot_both_mp <- plot_chr_distribution(counts_both_mp, "Unique CpGs and SNPs per chromosome, mp",
                                      "Number", col_pval_mp) +
  facet_wrap(~ feature, ncol = 1, scales = "free_y")
save_plot(plot_both_mp, file.path(dir_out, "chr_distr_cpgs_snps_mp.png"), width = 10, height = 8)

# 5. All plots in one PDF
pdf(file.path(dir_out, "chr_distr_mp.pdf"), width = 10, height = 6)
print(plot_cpg_mp); print(plot_snp_mp); print(plot_both_mp)
dev.off()

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data
mqtl_cp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")

# 2. Distribution of unique CpGs - Plot 1
counts_cpg_cp <- get_chr_counts(mqtl_cp, "cpg")
plot_cpg_cp <- plot_chr_distribution(counts_cpg_cp, "Unique CpGs per chromosome, cp",
                                     "Number of unique CpGs", col_pval_cp)

save_plot(plot_cpg_cp, file.path(dir_out, "chr_distr_cpgs_cp.png"), width = 10, height = 5)

# 3. Distribution of unique SNPs - Plot 2
counts_snp_cp <- get_chr_counts(mqtl_cp, "snp")
plot_snp_cp <- plot_chr_distribution(counts_snp_cp, "Unique SNPs per chromosome, cp",
                                     "Number of unique SNPs", col_pval_cp)
save_plot(plot_snp_cp, file.path(dir_out, "chr_distr_snps_cp.png"), width = 10, height = 5)

# 4. CpGs and SNPs in one figure - Plot 3
counts_cpg_cp$feature <- "CpGs"
counts_snp_cp$feature <- "SNPs"
counts_both_cp <- rbind(counts_cpg_cp, counts_snp_cp)
plot_both_cp <- plot_chr_distribution(counts_both_cp, "Unique CpGs and SNPs per chromosome, cp",
                                      "Number", col_pval_cp) +
  facet_wrap(~ feature, ncol = 1, scales = "free_y")
save_plot(plot_both_cp, file.path(dir_out, "chr_distr_cpgs_snps_cp.png"), width = 10, height = 8)

# 5. All plots in one PDF
pdf(file.path(dir_out, "chr_distr_cp.pdf"), width = 10, height = 6)
print(plot_cpg_cp); print(plot_snp_cp); print(plot_both_cp)
dev.off()

#==============================================================================#----
# All mothers (m)                                                              #----
#==============================================================================#----
# 1. Load data
mqtl_m <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_m.rds")

# 2. Distribution of unique CpGs - Plot 1 (mothers' palette)
counts_cpg_m <- get_chr_counts(mqtl_m, "cpg")
plot_cpg_m <- plot_chr_distribution(counts_cpg_m, "Unique CpGs per chromosome, m",
                                    "Number of unique CpGs", col_pval_mp)
save_plot(plot_cpg_m, file.path(dir_out, "chr_distr_cpgs_m.png"), width = 10, height = 5)

# 3. Distribution of unique SNPs - Plot 2
counts_snp_m <- get_chr_counts(mqtl_m, "snp")
plot_snp_m <- plot_chr_distribution(counts_snp_m, "Unique SNPs per chromosome, m",
                                    "Number of unique SNPs", col_pval_mp)
save_plot(plot_snp_m, file.path(dir_out, "chr_distr_snps_m.png"), width = 10, height = 5)

# 4. CpGs and SNPs in one figure - Plot 3
counts_cpg_m$feature <- "CpGs"
counts_snp_m$feature <- "SNPs"
counts_both_m <- rbind(counts_cpg_m, counts_snp_m)
plot_both_m <- plot_chr_distribution(counts_both_m, "Unique CpGs and SNPs per chromosome, m",
                                     "Number", col_pval_mp) +
  facet_wrap(~ feature, ncol = 1, scales = "free_y")
save_plot(plot_both_m, file.path(dir_out, "chr_distr_cpgs_snps_m.png"), width = 10, height = 8)

# 5. All plots in one PDF
pdf(file.path(dir_out, "chr_distr_m.pdf"), width = 10, height = 6)
print(plot_cpg_m); print(plot_snp_m); print(plot_both_m)
dev.off()

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----