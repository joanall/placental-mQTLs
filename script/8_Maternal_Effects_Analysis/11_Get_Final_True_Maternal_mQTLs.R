#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Final true maternal mQTLs. Applies the chosen definition
# (scenario_final, compared in script 9) to the 1,575 candidates:
#   S4_mat1e8_fet005_consist: maternal adjusted P < 1e-8, fetal adjusted
#   P >= 0.05, same direction of the maternal effect in BiSC and INMA, and
#   heterogeneity Q P >= 0.05 (meta-analysed mutually adjusted models)
#   1. Final classification (origin_meta) and checks: agreement between
#      cohorts, comparison with BiSC alone (script 5)
#   2. Saves all candidates with their classification, the final true
#      maternal mQTLs, and tables of mQTLs and CpGs
#   3. Plots of the final set: scatter of maternal vs fetal adjusted effects
#      (all candidates), forest plots (one representative per CpG: the SNP with
#      the lowest maternal meta P), fetal P-values of the true maternal mQTLs
#      Forest plots show the allele that increases DNAm in the maternal model.
#
# INMA effects are flipped to the BiSC effect allele in script 8.

# [INPUT]: characterised candidates with one classification per scenario (script 9):
#   results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds
#   Classification in BiSC alone, for comparison (script 5):
#   results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs_class.rds

# Any scenario of script 9 can be run, to compare the plots, by giving its
# name as argument (default: the main definition, S4):
#   Rscript script/8_Maternal_Effects_Analysis/11_Get_Final_True_Maternal_mQTLs.R S5_S4_ratio2
# or for all scenarios:
#   for s in S0_mat1e5_fet1e5 S1_fet005 S2_mat1e8_fet005 S3_fet005_consist \
#            S4_mat1e8_fet005_consist S5_S4_ratio2 S6_S4_beta02 S7_S3_ratio2 S8_S3_beta02; do
#     Rscript script/8_Maternal_Effects_Analysis/11_Get_Final_True_Maternal_mQTLs.R $s; done
# Each scenario writes to its own folder, final_<scenario>/. The main
# definition (scenario_main) is also saved in results/8_Maternal_mQTLs/,
# where step 9 reads it.

# [OUTPUT]: in results/8_Maternal_mQTLs/final_<scenario>/:
# - meta_lm_cand_mat_mQTLs_class.rds : all candidates, origin_meta
# - true_mat_mqtls_meta.rds          : true maternal mQTLs of the scenario
# - true_maternal_final_meta.xlsx    : sheets mqtls, cpgs
# - for the main definition only, copies of the two .rds files in results/8_Maternal_mQTLs/
# - in plots/:
#   scatter_mat_fet_meta.png, forest_summary_true_maternal_meta.png,
#   forest_true_maternal_meta.pdf, representatives_true_maternal_meta.csv,
#   scatter_labelled_true_maternal_meta.png, hist_pval_fet_true_maternal_meta.png

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
library(ggplot2)
library(ggrepel)

# Main definition of true maternal (scenarios compared in script 9), used
# downstream (step 9); another scenario can be given as argument
scenario_main  <- "S4_mat1e8_fet005_consist"
args           <- commandArgs(trailingOnly = TRUE)
scenario_final <- if (length(args) > 0) args[1] else scenario_main
cat("Scenario:", scenario_final, ifelse(scenario_final == scenario_main, "(main)", ""), "\n")

dir_out   <- "results/8_Maternal_mQTLs"
dir_final <- file.path(dir_out, paste0("final_", scenario_final))
dir_plots <- file.path(dir_final, "plots")
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)

# Colours (col_mat, col_fet, col_class) come from 00_template_plot.R
cls_levels <- names(col_class)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
res <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs_scenarios.rds"))   # 1,575
stopifnot(paste0("origin_", scenario_final) %in% colnames(res))

#==============================================================================#----
# 1. Final classification and checks                                           #----
#==============================================================================#----
res$origin_meta <- res[[paste0("origin_", scenario_final)]]
table(res$origin_meta, useNA = "ifany")
# S4: maternal 84, maternal_inconsistent 1, both 509 (fetal / none change with the
# fixed fetal threshold of script 9; previously fetal 57, none 924)
is_mat <- res$origin_meta == "maternal"
if (sum(is_mat) == 0) stop("No true maternal mQTLs in ", scenario_final, ": nothing to save or plot")

# 1.1 Direction of the maternal effect in BiSC and INMA (all "++" / "--" by definition)
table(res$direction_lm_mat[is_mat])
# -- ++ 
#   68 16 

# 1.2 Heterogeneity between cohorts
summary(res$i2_lm_mat[is_mat])

# 1.3 Compared with the classification in BiSC alone (script 5)
class_bisc <- readRDS(file.path(dir_out, "res_lm_cand_mat_mQTLs_class.rds"))
table(BiSC = class_bisc$origin_adj[match(res$mQTL, class_bisc$mQTL)],
      meta = res$origin_meta)

#            meta
# BiSC       both fetal maternal maternal_inconsistent none
# both       95     0        0                     0    0
# fetal      65    25        0                     0   59
# maternal  194     0       44                     0   26
# none      155    32       40                     1  839


#==============================================================================#----
# 2. Save                                                                      #----
#==============================================================================#----
true_mat_meta <- res[is_mat, ]
saveRDS(res,           file.path(dir_final, "meta_lm_cand_mat_mQTLs_class.rds"))
saveRDS(true_mat_meta, file.path(dir_final, "true_mat_mqtls_meta.rds"))
# Main definition: also in results/8_Maternal_mQTLs/, read by step 9
if (scenario_final == scenario_main) {
  saveRDS(res,           file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))
  saveRDS(true_mat_meta, file.path(dir_out, "true_mat_mqtls_meta.rds"))
}

c(n_mqtl  = nrow(true_mat_meta),
  n_cpg   = length(unique(true_mat_meta$CpG)),
  n_snp   = length(unique(true_mat_meta$snp_key)),
  n_locus = length(unique(true_mat_meta$snp_locus_mat)),
  n_lead  = length(unique(na.omit(true_mat_meta$snp_lead_mat))))
# S4: n_mqtl 84, n_cpg 15, n_snp 66, n_locus 13, n_lead 14 

# 2.1 Table of mQTLs (all SNPs), sorted by CpG and maternal P
final_cols <- c("mQTL", "CpG", "cpg_gene", "snp_key", "snp_rs_mat", "ea_key",
                "snp_locus_mat", "snp_lead_mat", "snp_gene_mat", "mqtl_type",
                "coef_lm_mat", "se_lm_mat", "pval_lm_mat",
                "coef_lm_fet", "se_lm_fet", "pval_lm_fet",
                "direction_lm_mat", "q_pval_lm_mat", "i2_lm_mat", "n_cohorts")
tab_mqtl <- true_mat_meta[, intersect(final_cols, colnames(true_mat_meta))]
tab_mqtl <- tab_mqtl[order(tab_mqtl$CpG, tab_mqtl$pval_lm_mat), ]

# 2.2 Table of CpGs: one row per CpG, with its strongest SNP
tab_cpg <- tab_mqtl[!duplicated(tab_mqtl$CpG), ]
tab_cpg$n_mqtl  <- as.vector(table(tab_mqtl$CpG)[tab_cpg$CpG])
tab_cpg$n_locus <- as.vector(tapply(tab_mqtl$snp_locus_mat, tab_mqtl$CpG,
                                    function(x) length(unique(x)))[tab_cpg$CpG])
tab_cpg <- tab_cpg[order(tab_cpg$pval_lm_mat), ]
colnames(tab_cpg)[colnames(tab_cpg) == "snp_key"] <- "snp_key_top"

writexl::write_xlsx(list(mqtls = tab_mqtl, cpgs = tab_cpg),
                    file.path(dir_final, "true_maternal_final_meta.xlsx"))

#==============================================================================#----
# 3. Plots of the final true maternal mQTLs                                    #----
#==============================================================================#----
# 3.1 Scatter plot: maternal vs fetal adjusted effect, all candidates
n_class    <- table(factor(res$origin_meta, levels = cls_levels))
res$class_label <- factor(res$origin_meta, levels = cls_levels)
levels_lab <- paste0(cls_levels, " (", n_class, ")")

p_scatter <- ggplot(res[order(res$class_label != "none"), ],   # "none" drawn first, behind
                    aes(x = coef_lm_mat, y = coef_lm_fet, colour = class_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(values = col_class, labels = levels_lab, drop = FALSE, name = NULL) +
  labs(x = "Maternal effect, adjusted for fetal genotype (meta)",
       y = "Fetal effect, adjusted for maternal genotype (meta)",
       title = "Candidate maternal mQTLs: mutually adjusted effects, BiSC + INMA",
       subtitle = paste("Classification:", scenario_final)) +
  theme_classic()
save_plot(p_scatter, file.path(dir_plots, "scatter_mat_fet_meta.png"), width = 7, height = 5)

# 3.2 Representative of each CpG: the true maternal mQTL with the lowest maternal meta P
rep_mat <- true_mat_meta[order(true_mat_meta$CpG, true_mat_meta$pval_lm_mat), ]
rep_mat <- rep_mat[!duplicated(rep_mat$CpG), ]
nrow(rep_mat)                                      # S4: 15 CpGs

gene_1  <- sub("[;:].*", "", rep_mat$cpg_gene)
snp_lab <- ifelse(is.na(rep_mat$snp_rs_mat), rep_mat$snp_key, rep_mat$snp_rs_mat)
rep_mat$label <- paste0(rep_mat$CpG, ifelse(is.na(gene_1) | gene_1 == "", "", paste0(" (", gene_1, ")")),
                        " - ", snp_lab)
rep_mat$sign_mat <- sign(rep_mat$coef_lm_mat)       # allele that increases DNAm in the maternal model

write.csv(rep_mat[, c("CpG", "label", "mQTL", "snp_key", "ea_key", "snp_locus_mat",
                      "coef_lm_mat", "pval_lm_mat", "coef_lm_fet", "pval_lm_fet",
                      "direction_lm_mat", "n_cohorts")],
          file.path(dir_plots, "representatives_true_maternal_meta.csv"), row.names = FALSE)

# 3.3 Labelled scatter: the representatives on the scatter of all candidates
lab <- rep_mat
lab$gene_lab <- ifelse(is.na(gene_1) | gene_1 == "", lab$CpG, gene_1)
p_scatter_lab <- p_scatter +
  geom_point(data = lab, aes(x = coef_lm_mat, y = coef_lm_fet), inherit.aes = FALSE,
             size = 2, shape = 21, fill = col_mat, colour = "black", stroke = 0.3) +
  geom_text_repel(data = lab, aes(x = coef_lm_mat, y = coef_lm_fet, label = gene_lab),
                  inherit.aes = FALSE, size = 2.8, max.overlaps = 30,
                  min.segment.length = 0, segment.size = 0.2)
save_plot(p_scatter_lab, file.path(dir_plots, "scatter_labelled_true_maternal_meta.png"), width = 8, height = 6)

# 3.4 Forest plots: long format, one row per representative x effect x source
forest_long <- do.call(rbind, lapply(c("mat", "fet"), function(eff) {
  do.call(rbind, lapply(c("bisc", "inma", "meta"), function(src) {
    sfx <- if (src == "meta") paste0("_lm_", eff) else paste0("_lm_", eff, "_", src)
    data.frame(CpG    = rep_mat$CpG,
               label  = rep_mat$label,
               effect = ifelse(eff == "mat", "Maternal", "Fetal"),
               source = c(bisc = "BiSC", inma = "INMA", meta = "Meta")[src],
               coef   = rep_mat[[paste0("coef", sfx)]] * rep_mat$sign_mat,
               se     = rep_mat[[paste0("se",   sfx)]])
  }))
}))
forest_long$lower  <- forest_long$coef - 1.96 * forest_long$se
forest_long$upper  <- forest_long$coef + 1.96 * forest_long$se
forest_long$effect <- factor(forest_long$effect, levels = c("Maternal", "Fetal"))
forest_long$source <- factor(forest_long$source, levels = c("BiSC", "INMA", "Meta"))
forest_long <- forest_long[!is.na(forest_long$coef), ]

# Summary forest plot: one row per CpG, meta-analysed effects
meta_long <- forest_long[forest_long$source == "Meta", ]
meta_long$label <- factor(meta_long$label,
                          levels = rep_mat$label[order(rep_mat$coef_lm_mat * rep_mat$sign_mat)])
p_forest_sum <- ggplot(meta_long, aes(x = coef, y = label, colour = effect)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c(Maternal = col_mat, Fetal = col_fet), name = NULL) +
  labs(x = "Mutually adjusted effect (meta, 95% CI)", y = NULL,
       title = "True maternal mQTLs (one SNP per CpG): maternal and fetal effects",
       subtitle = paste("Classification:", scenario_final)) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 8), legend.position = "top")
save_plot(p_forest_sum, file.path(dir_plots, "forest_summary_true_maternal_meta.png"),
          width = 8, height = max(4, 0.3 * nrow(rep_mat) + 2))

# One forest plot per CpG: BiSC, INMA and meta
plot_forest_cpg <- function(cpg_id) {
  d   <- forest_long[forest_long$CpG == cpg_id, ]
  r   <- rep_mat[rep_mat$CpG == cpg_id, ]
  sub <- sprintf("Meta: maternal P = %.1e, fetal P = %.1e; direction %s; Q P = %.2f",
                 r$pval_lm_mat, r$pval_lm_fet, r$direction_lm_mat, r$q_pval_lm_mat)
  ggplot(d, aes(x = coef, y = source, colour = effect, shape = source == "Meta")) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2) +
    geom_point(size = 2.5) +
    facet_wrap(~ effect, ncol = 2) +
    scale_y_discrete(limits = rev(levels(d$source))) +
    scale_colour_manual(values = c(Maternal = col_mat, Fetal = col_fet), guide = "none") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
    labs(x = "Mutually adjusted effect (95% CI)", y = NULL, title = r$label, subtitle = sub) +
    theme_classic()
}
pdf(file.path(dir_plots, "forest_true_maternal_meta.pdf"), width = 8, height = 3.5)
for (cpg_id in rep_mat$CpG[order(rep_mat$pval_lm_mat)]) print(plot_forest_cpg(cpg_id))
dev.off()

# 3.5 Fetal P-values of the true maternal mQTLs
summary(true_mat_meta$pval_lm_fet)
p_hist <- ggplot(true_mat_meta, aes(x = mlogp_fet)) +
  geom_histogram(bins = 30, fill = col_mat, colour = "white") +
  geom_vline(xintercept = -log10(0.05), linetype = "dotted", colour = "grey40") +
  labs(x = expression(-log[10]~P~"fetal (adjusted, meta)"), y = "Number of mQTLs",
       title = sprintf("Fetal adjusted P-values of the %d true maternal mQTLs", nrow(true_mat_meta)),
       subtitle = paste0("Classification: ", scenario_final, "; dotted: P = 0.05")) +
  theme_classic()
save_plot(p_hist, file.path(dir_plots, "hist_pval_fet_true_maternal_meta.png"), width = 6, height = 4)

#==============================================================================#----