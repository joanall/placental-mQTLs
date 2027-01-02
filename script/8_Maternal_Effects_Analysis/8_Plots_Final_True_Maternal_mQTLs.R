#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Plots of the true maternal categories built in script 6, at the
# mQTL level (1,575 candidates; one point per mQTL):
#   1. Distribution of log2_ratio = log2(|b_child| / |b_mother|) of the
#      same-sign mQTLs, coloured by category, with the cut-offs used (solid)
#      and the reference cut-offs between both_mat and both (dotted, -0.3 and
#      -0.5), to show where the cut-offs fall and how many mQTLs lie close to
#      them
#   2. |b_mother| vs |b_child|, coloured by category, with the ratio lines of
#      the cut-offs (b_child = 50%, 75.8% and 132% of b_mother)
#   3. Signed effects: b_mother vs b_child, coloured by category; discordant_sign
#      mQTLs fall in the quadrants of opposite sign. Labelled version: one label
#      per true maternal CpG (its SNP of lowest pval_lm_mat), gene of the CpG
#   4. -log10 P maternal vs fetal (adjusted, meta), coloured by category, with
#      the 5e-8 lines of the P-value flags (pval_sug_lm_mat / pval_sug_lm_fet)
#   5. Forest plots of the true maternal CpGs (one SNP per CpG): summary of the
#      meta-analysed maternal and fetal effects, and one page per CpG with
#      BiSC, INMA and meta
# b_child = coef_lm_fet, b_mother = coef_lm_mat. Categories and cut-offs are
# defined in script 6; the cut-offs in SET UP are only used to draw the lines
# and must be the same as in script 6.

# [INPUT]:
# - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_class.rds (script 6)

# [OUTPUT]: results/8_Maternal_mQTLs/plots_categories/
# - log2r_hist_categories.png        : 1. log2_ratio distribution with cut-offs
# - effects_abs_categories.png       : 2. |b_mother| vs |b_child| with ratio lines
# - effects_categories.png           : 3. b_mother vs b_child
# - effects_labelled_true_mat.png    : 3. same, true maternal CpGs labelled
# - pval_categories.png              : 4. -log10 P maternal vs fetal
# - forest_summary_true_mat.png      : 5. meta effects, one row per true maternal CpG
# - forest_true_mat.pdf              : 5. BiSC, INMA and meta, one page per CpG
# - representatives_true_mat.csv     : the SNP used for each true maternal CpG



#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
library(ggplot2)
library(ggrepel)

dir_out   <- "results/8_Maternal_mQTLs"
dir_plots <- file.path(dir_out, "plots_categories")
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)

# Cut-offs on log2_ratio, as in script 6 (only used to draw the lines)
cut_only_mat <- -1.0     # only_maternal / both_mat (child = 50% of mother)
cut_mainly   <- -0.4     # both_mat / both (child = 75.8%)
cut_fet      <-  0.4     # both / both_fet (child = 132%)
cut_ref      <- c(-0.3, -0.5)   # reference cut-offs for both_mat / both

pval_thr <- 5e-8         # P-value flags, as in script 6


#==============================================================================#----
# 1. Load data                                                                 #----
#==============================================================================#----
res <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))   # 1,575
stopifnot(nrow(res) == 1575, !anyDuplicated(res$mQTL),
          all(names(col_category) %in% levels(res$category_mat)))

# Draw "both" first, behind the other categories (before defining the
# logical vectors below, so that they follow the new row order)
res <- res[order(res$category_mat != "both"), ]

cat_levels <- levels(res$category_mat)
same       <- res$sign_lm_fet_mat == "same"
in_true    <- res$true_mat %in% TRUE                          # NA (discordant) excluded

# Category labels with N mQTLs, for the legends
n_cat   <- table(res$category_mat)
cat_lab <- setNames(paste0(cat_levels, " (", n_cat[cat_levels], ")"), cat_levels)

res$mlogp_mat <- -log10(res$pval_lm_mat)
res$mlogp_fet <- -log10(res$pval_lm_fet)


#==============================================================================#----
# 2. Distribution of log2_ratio with the cut-offs                              #----
#==============================================================================#----
# Same-sign mQTLs only (discordant_sign is defined by the sign, not the ratio)
cut_lines <- data.frame(x    = c(cut_only_mat, cut_mainly, cut_fet, cut_ref),
                        type = c(rep("used", 3), rep("reference", length(cut_ref))))
cut_lines$label <- paste0(cut_lines$x, "\n", round(100 * 2^cut_lines$x, 1), "%")
xlim_hist <- c(-3, 3)                              # zoom on the cut-offs
n_out     <- sum(same & (res$log2r_lm_fet_mat < xlim_hist[1] | res$log2r_lm_fet_mat > xlim_hist[2]))

# N same-sign mQTLs between each reference cut-off and the one used
n_near <- sapply(cut_ref, function(k) sum(same & res$log2r_lm_fet_mat >= min(k, cut_mainly) &
                                            res$log2r_lm_fet_mat <  max(k, cut_mainly)))
names(n_near) <- cut_ref
n_near                                             # mQTLs that would change category

p_hist <- ggplot(res[same, ], aes(x = log2r_lm_fet_mat, fill = category_mat)) +
  geom_histogram(binwidth = 0.1, boundary = 0, colour = NA) +
  geom_vline(data = cut_lines[cut_lines$type == "used", ], aes(xintercept = x),
             linetype = "solid", linewidth = 0.5) +
  geom_vline(data = cut_lines[cut_lines$type == "reference", ], aes(xintercept = x),
             linetype = "dotted", linewidth = 0.4, colour = "grey30") +
  geom_text(data = cut_lines[cut_lines$type == "used", ], aes(x = x, y = Inf, label = label),
            inherit.aes = FALSE, vjust = 1.2, hjust = -0.1, size = 2.8, colour = "grey20") +
  scale_fill_manual(values = col_category, labels = cat_lab, drop = FALSE, name = "Category") +
  coord_cartesian(xlim = xlim_hist) +
  labs(x = "log2(|b child| / |b mother|)", y = "Number of mQTLs",
       title = "Ratio of the fetal to the maternal adjusted effect",
       subtitle = sprintf(paste0("Same-sign mQTLs (n = %d; %d outside the x-axis range); ",
                                 "discordant sign not shown (n = %d)\n",
                                 "Solid: cut-offs used (log2 ratio and b child as %% of b mother)\n",
                                 "Dotted: reference cut-offs -0.3 and -0.5 ",
                                 "(%d and %d mQTLs between them and -0.4)"),
                          sum(same), n_out, sum(!same), n_near[["-0.3"]], n_near[["-0.5"]])) +
  theme_classic(base_size = 11) +
  theme(plot.subtitle = element_text(size = 8))
save_plot(p_hist, file.path(dir_plots, "log2r_hist_categories.png"), width = 8, height = 4.5)


#==============================================================================#----
# 3. |b_mother| vs |b_child| with the ratio lines                              #----
#==============================================================================#----
lim_abs <- max(abs(c(res$coef_lm_mat, res$coef_lm_fet)))
ratio_lines <- data.frame(slope = 2^c(cut_only_mat, cut_mainly, cut_fet),
                          label = paste0(round(100 * 2^c(cut_only_mat, cut_mainly, cut_fet), 1), "%"))

p_abs <- ggplot(res, aes(x = abs(coef_lm_mat), y = abs(coef_lm_fet), colour = category_mat)) +
  geom_abline(data = ratio_lines, aes(slope = slope, intercept = 0),
              linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_text(data = ratio_lines, aes(x = pmin(lim_abs, lim_abs / slope),
                                    y = pmin(lim_abs, lim_abs / slope) * slope, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = -0.4, size = 2.5, colour = "grey30") +
  geom_point(size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = col_category, labels = cat_lab, drop = FALSE, name = "Category") +
  coord_equal(xlim = c(0, lim_abs), ylim = c(0, lim_abs)) +
  labs(x = "|b mother| (maternal effect, adjusted; meta)",
       y = "|b child| (fetal effect, adjusted; meta)",
       subtitle = paste0("Dashed: b child = 50%, 75.8% and 132% of b mother; ",
                         "discordant_sign mQTLs are classified by sign, not by these lines")) +
  theme_classic(base_size = 11)
save_plot(p_abs, file.path(dir_plots, "effects_abs_categories.png"), width = 7, height = 5.5)


#==============================================================================#----
# 4. Signed effects: b_mother vs b_child                                       #----
#==============================================================================#----
p_eff <- ggplot(res, aes(x = coef_lm_mat, y = coef_lm_fet, colour = category_mat)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(values = col_category, labels = cat_lab, drop = FALSE, name = "Category") +
  labs(x = "b mother: maternal effect, adjusted for fetal genotype (meta)",
       y = "b child: fetal effect, adjusted for maternal genotype (meta)",
       title = "Candidate maternal mQTLs: mutually adjusted effects, BiSC + INMA") +
  theme_classic(base_size = 11)
save_plot(p_eff, file.path(dir_plots, "effects_categories.png"), width = 8, height = 5.5)

# Representative of each true maternal CpG: its mQTL with the lowest maternal P
rep_mat <- res[in_true, ]
rep_mat <- rep_mat[order(rep_mat$CpG, rep_mat$pval_lm_mat), ]
rep_mat <- rep_mat[!duplicated(rep_mat$CpG), ]
stopifnot(nrow(rep_mat) == length(unique(res$CpG[in_true])))
nrow(rep_mat)                                      # N true maternal CpGs

gene_1  <- sub("[;:].*", "", rep_mat$cpg_gene)
snp_lab <- ifelse(is.na(rep_mat$snp_rs_mat), rep_mat$snp_key, rep_mat$snp_rs_mat)
rep_mat$gene_lab <- ifelse(is.na(gene_1) | gene_1 == "", rep_mat$CpG, gene_1)
rep_mat$label    <- paste0(rep_mat$CpG, ifelse(is.na(gene_1) | gene_1 == "", "",
                                               paste0(" (", gene_1, ")")), " - ", snp_lab)
rep_mat$sign_mat <- sign(rep_mat$coef_lm_mat)       # to orient the forest plots

write.csv(rep_mat[, c("CpG", "label", "mQTL", "snp_key", "ea_key", "snp_locus_mat",
                      "category_mat", "coef_lm_mat", "pval_lm_mat", "pval_sug_lm_mat",
                      "coef_lm_fet", "pval_lm_fet", "pval_sug_lm_fet",
                      "direction_lm_mat", "n_cohorts")],
          file.path(dir_plots, "representatives_true_mat.csv"), row.names = FALSE)

p_eff_lab <- p_eff +
  geom_point(data = rep_mat, aes(x = coef_lm_mat, y = coef_lm_fet), inherit.aes = FALSE,
             size = 2, shape = 21, fill = col_mat, colour = "black", stroke = 0.3) +
  geom_text_repel(data = rep_mat, aes(x = coef_lm_mat, y = coef_lm_fet, label = gene_lab),
                  inherit.aes = FALSE, size = 2.3, max.overlaps = 30,
                  min.segment.length = 0, segment.size = 0.2) +
  labs(subtitle = sprintf("Labels: %d true maternal CpGs (their SNP of lowest maternal P), gene of the CpG",
                          nrow(rep_mat)))
save_plot(p_eff_lab, file.path(dir_plots, "effects_labelled_true_mat.png"), width = 10, height = 7)


#==============================================================================#----
# 5. -log10 P maternal vs fetal, with the P-value flag lines                   #----
#==============================================================================#----
p_pval <- ggplot(res, aes(x = mlogp_mat, y = mlogp_fet, colour = category_mat)) +
  geom_vline(xintercept = -log10(pval_thr), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(pval_thr), linetype = "dashed", colour = "grey40") +
  geom_point(size = 1, alpha = 0.7) +
  scale_colour_manual(values = col_category, labels = cat_lab, drop = FALSE, name = "Category") +
  labs(x = expression(-log[10]~P~"maternal (adjusted, meta)"),
       y = expression(-log[10]~P~"fetal (adjusted, meta)"),
       subtitle = sprintf("Dashed: P = %g (pval_sug_lm_mat, vertical; pval_sug_lm_fet, horizontal)",
                          pval_thr)) +
  theme_classic(base_size = 11)
save_plot(p_pval, file.path(dir_plots, "pval_categories.png"), width = 8, height = 5.5)


#==============================================================================#----
# 6. Forest plots of the true maternal CpGs (one SNP per CpG)                  #----
#==============================================================================#----
# Long format: one row per representative x effect x source; effects oriented
# so that the meta maternal effect is positive
forest_long <- do.call(rbind, lapply(c("mat", "fet"), function(eff) {
  do.call(rbind, lapply(c("bisc", "inma", "meta"), function(src) {
    sfx <- if (src == "meta") paste0("_lm_", eff) else paste0("_lm_", eff, "_", src)
    data.frame(CpG    = rep_mat$CpG,
               label  = rep_mat$label,
               effect = ifelse(eff == "mat", "Maternal", "Fetal"),
               source = unname(c(bisc = "BiSC", inma = "INMA", meta = "Meta")[src]),
               coef   = rep_mat[[paste0("coef", sfx)]] * rep_mat$sign_mat,
               se     = rep_mat[[paste0("se",   sfx)]])
  }))
}))
forest_long$lower  <- forest_long$coef - 1.96 * forest_long$se
forest_long$upper  <- forest_long$coef + 1.96 * forest_long$se
forest_long$effect <- factor(forest_long$effect, levels = c("Maternal", "Fetal"))
forest_long$source <- factor(forest_long$source, levels = c("BiSC", "INMA", "Meta"))
forest_long <- forest_long[!is.na(forest_long$coef), ]   # INMA NA for BiSC-only

# 6.1 Summary: meta effects, one row per CpG
meta_long <- forest_long[forest_long$source == "Meta", ]
meta_long$label <- factor(meta_long$label,
                          levels = rep_mat$label[order(abs(rep_mat$coef_lm_mat))])
p_forest_sum <- ggplot(meta_long, aes(x = coef, y = label, colour = effect)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c(Maternal = col_mat, Fetal = col_fet), name = NULL) +
  labs(x = "Mutually adjusted effect (meta, 95% CI), oriented to a positive maternal effect",
       y = NULL,
       title = sprintf("True maternal CpGs (n = %d, one SNP per CpG): maternal and fetal effects",
                       nrow(rep_mat))) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 6), legend.position = "top")
save_plot(p_forest_sum, file.path(dir_plots, "forest_summary_true_mat.png"),
          width = 9, height = max(4, 0.15 * nrow(rep_mat) + 2))

# 6.2 One page per CpG: BiSC, INMA and meta
plot_forest_cpg <- function(cpg_id) {
  d   <- forest_long[forest_long$CpG == cpg_id, ]
  r   <- rep_mat[rep_mat$CpG == cpg_id, ]
  sub <- sprintf("%s | meta: maternal P = %.1e, fetal P = %.1e; direction %s; Q P = %.2f",
                 r$category_mat, r$pval_lm_mat, r$pval_lm_fet, r$direction_lm_mat, r$q_pval_lm_mat)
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
pdf(file.path(dir_plots, "forest_true_mat.pdf"), width = 8, height = 3.5)
for (cpg_id in rep_mat$CpG[order(rep_mat$pval_lm_mat)]) print(plot_forest_cpg(cpg_id))
dev.off()


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----