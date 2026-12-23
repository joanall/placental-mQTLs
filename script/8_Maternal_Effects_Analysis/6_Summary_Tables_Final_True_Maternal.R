#==============================================================================#----
# 3. Summary per scenario                                                      #----
#==============================================================================#----
cpg_s0 <- unique(res$CpG[res$origin_S0_mat1e5_fet1e5 == "maternal"])
scen_summary <- do.call(rbind, lapply(scen_names, function(s) {
  cl <- res[[paste0("origin_", s)]]
  tm <- res[cl == "maternal", ]
  data.frame(scenario         = s,
             maternal         = nrow(tm),
             both             = sum(cl == "both"),
             fetal            = sum(cl == "fetal"),
             none             = sum(cl == "none"),
             mat_inconsistent = sum(cl == "maternal_inconsistent"),
             mat_small_effect = sum(cl == "maternal_small_effect"),
             n_cpg            = length(unique(tm$CpG)),
             n_snp            = length(unique(tm$snp_key)),
             n_locus          = length(unique(tm$snp_locus_mat)),
             n_lead           = length(unique(na.omit(tm$snp_lead_mat))),
             cpg_from_S0      = sum(unique(tm$CpG) %in% cpg_s0))
}))
scen_summary






#==============================================================================#----
# 4. Plots to compare the scenarios                                            #----
#==============================================================================#----
# 4.1 A. Counts per scenario: mQTLs, CpGs and loci classified as maternal
scen_counts <- do.call(rbind, lapply(seq_along(scen_cols), function(i) {
  tm <- res[res[[scen_cols[i]]] == "maternal", ]
  data.frame(scenario = scen_names[i],
             measure  = c("mQTLs", "CpGs", "Loci"),
             n        = c(nrow(tm), length(unique(tm$CpG)), length(unique(tm$snp_locus_mat))))
}))
scen_counts$scenario <- factor(scen_counts$scenario, levels = rev(scen_names))
scen_counts$measure  <- factor(scen_counts$measure, levels = c("mQTLs", "CpGs", "Loci"))

p_scen <- ggplot(scen_counts, aes(x = n, y = scenario)) +
  geom_col(fill = col_mat, width = 0.7) +
  geom_text(aes(label = n), hjust = -0.2, size = 3) +
  facet_wrap(~ measure, scales = "free_x") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Number classified as true maternal", y = NULL,
       title = "True maternal mQTLs under stricter definitions",
       subtitle = "S0: maternal P < 1e-5, fetal P >= 1e-5 · S1: fetal P >= 0.05 · S2: + maternal P < 1e-8 ·\nS3 / S4: S1 / S2 + same direction in BiSC and INMA and Q P >= 0.05") +
  theme_classic() +
  theme(plot.subtitle = element_text(size = 8))
save_plot(p_scen, file.path(dir_plots, "scenarios_counts_meta.png"), width = 9, height = 4.5)

# 4.2 B. Which of the S0 true maternal CpGs survive each scenario
keep_long <- do.call(rbind, lapply(seq_along(scen_cols), function(i) {
  data.frame(CpG = cpg_s0, scenario = scen_names[i],
             kept = cpg_s0 %in% res$CpG[res[[scen_cols[i]]] == "maternal"])
}))
n_kept  <- tapply(keep_long$kept, keep_long$CpG, sum)         # scenarios survived per CpG
gene_s0 <- sub("[;:].*", "", res$cpg_gene[match(cpg_s0, res$CpG)])
cpg_lab <- setNames(paste0(cpg_s0, ifelse(is.na(gene_s0) | gene_s0 == "", "", paste0(" (", gene_s0, ")"))), cpg_s0)

keep_long$cpg_lab  <- factor(cpg_lab[keep_long$CpG], levels = cpg_lab[names(sort(n_kept))])   # most robust on top
keep_long$scenario <- factor(keep_long$scenario, levels = scen_names)
keep_long$kept     <- factor(ifelse(keep_long$kept, "Maternal", "Not maternal"),
                             levels = c("Maternal", "Not maternal"))

p_keep <- ggplot(keep_long, aes(x = scenario, y = cpg_lab, fill = kept)) +
  geom_tile(colour = "white") +
  scale_fill_manual(values = c(Maternal = col_mat, `Not maternal` = "#E5E5E5"), name = NULL) +
  labs(x = NULL, y = NULL,
       title = sprintf("S0 true maternal CpGs (%d) under each definition", length(cpg_s0))) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid = element_blank(), legend.position = "top")
save_plot(p_keep, file.path(dir_plots, "scenarios_cpg_kept_meta.png"),
          width = 6, height = max(6, 0.13 * length(cpg_s0) + 2))
table(n_kept)                                      # CpGs by number of scenarios they survive

# 4.3 Long format for the scatter plots: one row per candidate x scenario
scen_long <- do.call(rbind, lapply(seq_along(scen_cols), function(i) {
  data.frame(mQTL = res$mQTL, CpG = res$CpG,
             coef_lm_mat = res$coef_lm_mat, coef_lm_fet = res$coef_lm_fet,
             pval_lm_mat = res$pval_lm_mat,
             mlogp_mat = res$mlogp_mat, mlogp_fet = res$mlogp_fet,
             scenario = scen_names[i], class = res[[scen_cols[i]]])
}))
scen_long$scenario <- factor(scen_long$scenario, levels = scen_names)
scen_long$class    <- factor(scen_long$class, levels = cls_levels)
scen_long <- scen_long[order(scen_long$class != "none"), ]          # "none" drawn first, behind

n_lab <- sapply(scen_names, function(s) {
  d <- scen_long[scen_long$scenario == s & scen_long$class == "maternal", ]
  sprintf("%s\n%d mQTLs, %d CpGs", s, nrow(d), length(unique(d$CpG)))
})
scen_long$panel <- factor(n_lab[as.character(scen_long$scenario)], levels = n_lab)
scen_thr <- scenarios
scen_thr$panel <- factor(n_lab[scen_thr$name], levels = n_lab)

# Labels: one per true maternal CpG of a scenario (its strongest SNP), gene of the CpG
get_labels <- function(d) {
  tm  <- d[d$class == "maternal", ]
  tm  <- tm[order(tm$CpG, tm$pval_lm_mat), ]
  lab <- tm[!duplicated(tm$CpG), ]
  g   <- sub("[;:].*", "", res$cpg_gene[match(lab$CpG, res$CpG)])
  lab$label <- ifelse(is.na(g) | g == "", lab$CpG, g)
  lab
}

# 4.4 C. Effect scatter, one panel per scenario
p_scen_scatter <- ggplot(scen_long, aes(x = coef_lm_mat, y = coef_lm_fet, colour = class)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 0.7, alpha = 0.7) +
  # Effect-size rules of S5 (|maternal| = 2 x |fetal|) and S6 (|maternal| = 0.2)
  geom_abline(data = scen_thr[!is.na(scen_thr$ratio_min), ], aes(slope = 1 / ratio_min, intercept = 0),
              linetype = "dotted", colour = "grey30") +
  geom_abline(data = scen_thr[!is.na(scen_thr$ratio_min), ], aes(slope = -1 / ratio_min, intercept = 0),
              linetype = "dotted", colour = "grey30") +
  geom_vline(data = scen_thr[!is.na(scen_thr$beta_min), ], aes(xintercept = beta_min),
             linetype = "dotted", colour = "grey30") +
  geom_vline(data = scen_thr[!is.na(scen_thr$beta_min), ], aes(xintercept = -beta_min),
             linetype = "dotted", colour = "grey30") +
  facet_wrap(~ panel, ncol = 3) +
  scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
  labs(x = "Maternal effect, adjusted for fetal genotype (meta)",
       y = "Fetal effect, adjusted for maternal genotype (meta)",
       title = "Classification of the 1,575 candidates under each definition") +
  theme_classic() +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))
save_plot(p_scen_scatter, file.path(dir_plots, "scenarios_scatter_meta.png"), width = 10, height = 10)

# 4.5 D. Labelled effect scatter, one page per scenario
plot_scen_labelled <- function(s) {
  d   <- scen_long[scen_long$scenario == s, ]
  lab <- get_labels(d)
  ggplot(d, aes(x = coef_lm_mat, y = coef_lm_fet, colour = class)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(size = 1, alpha = 0.6) +
    geom_point(data = lab, size = 2, shape = 21, fill = col_mat, colour = "black", stroke = 0.3) +
    geom_text_repel(data = lab, aes(label = label), colour = "black", size = 2.5,
                    max.overlaps = 30, min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
    labs(x = "Maternal effect, adjusted for fetal genotype (meta)",
         y = "Fetal effect, adjusted for maternal genotype (meta)",
         title = sub("\n", ": ", n_lab[s]),
         subtitle = "Labels: one per true maternal CpG (its strongest SNP), gene of the CpG") +
    theme_classic() +
    theme(legend.position = "bottom")
}
pdf(file.path(dir_plots, "scenarios_scatter_labelled_meta.pdf"), width = 9, height = 7.5)
for (s in scen_names) print(plot_scen_labelled(s))
dev.off()

# 4.6 E. -log10 P scatter, one panel per scenario, with its thresholds
p_scen_pval <- ggplot(scen_long, aes(x = mlogp_mat, y = mlogp_fet, colour = class)) +
  geom_vline(data = scen_thr, aes(xintercept = -log10(thr_mat)), linetype = "dashed", colour = "grey40") +
  geom_hline(data = scen_thr, aes(yintercept = -log10(thr_fet)), linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.7, alpha = 0.7) +
  facet_wrap(~ panel, ncol = 3) +
  scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
  labs(x = expression(-log[10]~P~"maternal (adjusted, meta)"),
       y = expression(-log[10]~P~"fetal (adjusted, meta)"),
       title = "Maternal vs fetal adjusted P-values under each definition",
       subtitle = "Dashed: maternal P threshold (vertical) and fetal P threshold (horizontal) of each scenario") +
  theme_classic() +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))
save_plot(p_scen_pval, file.path(dir_plots, "scenarios_pval_meta.png"), width = 10, height = 10)

# 4.7 F. Labelled -log10 P scatter, one page per scenario
plot_scen_pval_labelled <- function(s) {
  d   <- scen_long[scen_long$scenario == s, ]
  thr <- scen_thr[scen_thr$name == s, ]
  lab <- get_labels(d)
  ggplot(d, aes(x = mlogp_mat, y = mlogp_fet, colour = class)) +
    geom_vline(xintercept = -log10(thr$thr_mat), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(thr$thr_fet), linetype = "dashed", colour = "grey40") +
    geom_point(size = 1, alpha = 0.6) +
    geom_point(data = lab, size = 2, shape = 21, fill = col_mat, colour = "black", stroke = 0.3) +
    geom_text_repel(data = lab, aes(label = label), colour = "black", size = 2.5,
                    max.overlaps = 30, min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
    labs(x = expression(-log[10]~P~"maternal (adjusted, meta)"),
         y = expression(-log[10]~P~"fetal (adjusted, meta)"),
         title = sub("\n", ": ", n_lab[s]),
         subtitle = sprintf("Maternal P < %g; fetal P >= %g%s", thr$thr_mat, thr$thr_fet,
                            paste0(ifelse(thr$consistent, "; same direction in both cohorts, Q P >= 0.05", ""),
                                   ifelse(!is.na(thr$ratio_min), sprintf("; |maternal| >= %g x |fetal|", thr$ratio_min), ""),
                                   ifelse(!is.na(thr$beta_min),  sprintf("; |maternal| >= %g", thr$beta_min), "")))) +
    theme_classic() +
    theme(legend.position = "bottom")
}
pdf(file.path(dir_plots, "scenarios_pval_labelled_meta.pdf"), width = 9, height = 7.5)
for (s in scen_names) print(plot_scen_pval_labelled(s))
dev.off()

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

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----