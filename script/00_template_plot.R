#==============================================================================#
# Title: Maternal Genetic Effects on placental DNAm                            
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: Shared style for all plots in the project, so every figure has
# the same layout, fonts, colours and size. Load it at the top of any plotting
# script with:
# source("script/00_template_plot.R")
# Then add theme_mqtl() to each ggplot, use the palettes below for colours, and
# save with save_plot().

#==============================================================================#----
# PLOT                                                                         #----
#==============================================================================#----
# Example: how each plot in a script should look
#
# # Plot 1. Short description: what is on the x-axis, y-axis, colour and text.
# p1 <- ggplot(df, aes(x = Covariate, y = Component, fill = negLog10P)) +
#   geom_tile(colour = "white") +
#   fill_heat +
#   labs(title = "Title", subtitle = "Subtitle", x = "x-axis", y = "y-axis") +
#   theme_mqtl()
# save_plot(p1, "results/<folder>/<name>.png")

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

library(ggplot2)
library(khroma)
library(colorspace)

#==============================================================================#----
# THEME                                                                        #----
#==============================================================================#----
# Base theme for all plots: white background, no grid, consistent text sizes
theme_mqtl <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 2),
      plot.subtitle    = element_text(size = base_size - 1, colour = "grey30"),
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = base_size - 1, colour = "black"),
      axis.text.x      = element_text(angle = 45, hjust = 1),
      panel.grid       = element_blank(),
      panel.border     = element_rect(colour = "grey70", fill = NA, linewidth = 0.4),
      legend.position  = "right",
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 2),
      strip.text       = element_text(face = "bold", size = base_size - 1),
      plot.margin      = margin(10, 10, 10, 10)
    )
}

#==============================================================================#----
# COLOURS                                                                      #----
#==============================================================================#----
# Palettes from khroma (Paul Tol); all available palettes and hex codes in
# khroma_palettes_hex.txt. Maternal = orange (YlOrBr), fetal = blue (BuRd).
# Mothers' palettes are used for mp and m, children's for cp.

# Main maternal and fetal colours - every maternal vs fetal comparison
col_mat <- "#CC4C02"   # maternal - dark orange (YlOrBr)
col_fet <- "#2166AC"   # fetal    - dark blue (BuRd)

# Subsets - khroma "smooth rainbow"
col_subset <- c(mp = "#E8601C",   # paired mothers - orange (khroma "discrete rainbow")
                cp = "#4D8AC6",   # paired children - blue
                m  = "#8CBC68")   # all mothers - green

# mQTL type - mothers - YlOrBr, orange (9): darker = SNP closer to the CpG
col_mqtl_type_mp <- c(trans_d  = "#FEC44F",
                      trans_s  = "#FB9A29",
                      cis_long = "#CC4C02")

# mQTL type - children - BuRd, blue side (9): darker = SNP closer to the CpG
col_mqtl_type_cp <- c(trans_d  = "#92C5DE",
                      trans_s  = "#4393C3",
                      cis_long = "#2166AC")

# P-value set - mothers: orange-tinted greys + mothers' orange for Bonferroni
col_pval_mp <- c(all  = "#E8E0D8",   # light orange-grey
                 sugg = "#968A7E",   # dark orange-grey
                 bn   = "#CC4C02")   # mothers' orange (YlOrBr)

# P-value set - children: blue-tinted greys + children's blue for Bonferroni
col_pval_cp <- c(all  = "#DAE1E8",   # light blue-grey
                 sugg = "#7F8B97",   # dark blue-grey
                 bn   = "#2166AC")   # children's blue (BuRd)

# Origin of candidate maternal mQTLs (mutually adjusted models, Step 8)
col_class <- c(maternal              = col_mat,
               maternal_inconsistent = "#FEC44F",   # light orange
               both                  = "#555555",
               fetal                 = col_fet,
               none                  = "#CCCCCC",
               maternal_small_effect = "#D9C3A5")   # beige: maternal by P, effect too small

# Categories of candidate maternal mQTLs (Step 8 script 6): darker orange = more
# maternal, grey = similar, light blue = more fetal, purple = opposite signs
col_category <- c(only_maternal   = col_mat,     # orange
                  both_mat        = "#FB9A29",   # light orange
                  both            = "#555555",   # dark grey
                  both_fet        = "#92C5DE",   # light blue
                  discordant_sign = "#762A83")   # purple (review)

# Definitions of true maternal (Step 8, scenarios S0-S8) - YlOrBr (S0-S6, darker
# = stricter), tan / brown for S7-S8 (effect-size rules on S3)
col_scenario <- c(S0 = "#FEC44F",
                  S1 = "#FB9A29",
                  S2 = "#EC7014",
                  S3 = "#CC4C02",
                  S4 = "#993404",
                  S5 = "#662506",
                  S6 = "#3B1502",
                  S7 = "#C9A27E",   # S3-based effect scenarios: tan / brown
                  S8 = "#8C6239")

# Selected trans fetal hotspots (Step 10) - Tol muted, distinct from maternal
# orange and fetal blue
col_hotspot <- c("#882255", "#117733", "#44AA99", "#CC6677", "#332288", "#999933")

# Direction of the effect on DNAm - PRGn ends (purple / green), so it is not
# confused with maternal (orange) or fetal (blue)
col_dnam_dir <- c(hyper = "#762A83",   # higher DNAm
                  hypo  = "#1B7837")   # lower DNAm

# Continuous fill for heatmaps (e.g. -log10(P)) - used in gPCs and mPCs plots 
fill_heat <- scale_fill_gradient(name = "-log10(P)", low = "white", high = "darkred")


#==============================================================================#----
# COLORBLIDNESS CHECK                                                          #----
#==============================================================================#----


# 
# pal_check <- c(col_pval_mp, col_pval_cp, col_mqtl_type_mp, col_mqtl_type_cp,
#                col_class, col_dnam_dir)
# 
# # Rows: normal vision, deuteranopia, protanopia, tritanopia
# par(mfrow = c(4, 1), mar = c(1, 8, 1, 1))
# barplot(rep(1, length(pal_check)), col = pal_check, border = NA, axes = FALSE)
# mtext("normal", side = 2, las = 1, line = 1)
# barplot(rep(1, length(pal_check)), col = deutan(pal_check), border = NA, axes = FALSE)
# mtext("deutan", side = 2, las = 1, line = 1)
# barplot(rep(1, length(pal_check)), col = protan(pal_check), border = NA, axes = FALSE)
# mtext("protan", side = 2, las = 1, line = 1)
# barplot(rep(1, length(pal_check)), col = tritan(pal_check), border = NA, axes = FALSE)
# mtext("tritan", side = 2, las = 1, line = 1)


#==============================================================================#----
# SAVE                                                                         #----
#==============================================================================#----
# Save plots with the same size and resolution; creates the folder if needed
save_plot <- function(plot, file, width = 10, height = 6, dpi = 300) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggsave(file, plot, width = width, height = height, dpi = dpi, bg = "white")
}

#==============================================================================#----
# EFFECT SIZE BY mQTL TYPE                                                     #----
#==============================================================================#----
# plot_effect_by_type(): box plot of absolute effect size (|coef|) per mQTL type,
# with the number of mQTLs of each type under its box
plot_effect_by_type <- function(df, title_text, pal) {
  type_levels <- c("cis_long", "trans_s", "trans_d")
  
  df_plot <- data.frame(mqtl_type = factor(df$mqtl_type, levels = type_levels),
                        coef_abs  = abs(df$coef))
  
  # x-axis labels with N per type (e.g. "cis_long\n(n = 237,929)")
  n_type      <- table(df_plot$mqtl_type)
  type_labels <- paste0(type_levels, "\n(n = ", format(as.numeric(n_type), big.mark = ","), ")")
  
  ggplot(df_plot, aes(x = mqtl_type, y = coef_abs, fill = mqtl_type)) +
    geom_boxplot(colour = "black", outlier.size = 0.5) +
    scale_fill_manual(values = pal) +
    scale_x_discrete(labels = type_labels) +
    labs(title = title_text, x = "mQTL type", y = "|Effect size (coef)|") +
    theme_mqtl() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 0, hjust = 0.5))
}

#==============================================================================#----
# MANHATTAN PLOT BY mQTL TYPE                                                  #----
#==============================================================================#----
# plot_manhattan_by_type(): -log10(P) of each mQTL at its SNP genomic position
# (chromosomes laid end to end, separated by a gap and alternating background
# bands), points coloured by mQTL type; dashed lines at the suggestive (5e-8)
# and Bonferroni (1.2e-14) thresholds
plot_manhattan_by_type <- function(df, title_text, pal) {
  df_plot <- data.frame(chr       = as.integer(df$snp_chr),
                        pos       = as.numeric(df$snp_pos),
                        logp      = -log10(df$pval),
                        mqtl_type = factor(df$mqtl_type, levels = c("cis_long", "trans_s", "trans_d")))
  
  # Cumulative position: each chromosome starts where the previous one ends,
  # plus a gap of 20 Mb so chromosomes are visually separated
  chr_gap    <- 2e7
  chr_max    <- tapply(df_plot$pos, df_plot$chr, max)
  chr_offset <- c(0, cumsum(as.numeric(chr_max) + chr_gap))[-(length(chr_max) + 1)]
  names(chr_offset) <- names(chr_max)
  df_plot$pos_cum <- df_plot$pos + chr_offset[as.character(df_plot$chr)]
  
  # Chromosome label at the middle of each chromosome
  chr_mid <- tapply(df_plot$pos_cum, df_plot$chr, function(x) (min(x) + max(x)) / 2)
  
  # Light background band behind every other chromosome
  chr_bands <- data.frame(xmin = tapply(df_plot$pos_cum, df_plot$chr, min) - chr_gap / 2,
                          xmax = tapply(df_plot$pos_cum, df_plot$chr, max) + chr_gap / 2)
  chr_bands <- chr_bands[seq(2, nrow(chr_bands), by = 2), ]
  
  # Draw light types first, so darker (closer) types are on top
  df_plot <- df_plot[order(df_plot$mqtl_type, decreasing = TRUE), ]
  
  ggplot(df_plot, aes(x = pos_cum, y = logp, colour = mqtl_type)) +
    geom_rect(data = chr_bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "grey93") +
    geom_point(size = 0.6, alpha = 0.7) +
    geom_hline(yintercept = -log10(5e-8),    linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = -log10(1.2e-14), linetype = "dashed", colour = "grey20") +
    scale_colour_manual(values = pal, name = "mQTL type") +
    scale_x_continuous(breaks = chr_mid, labels = names(chr_mid), expand = c(0.01, 0)) +
    labs(title = title_text, x = "Chromosome (SNP position)", y = expression(-log[10](P))) +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 7))
}

# plot_manhattan_stacked_by_type(): -log10(P) of each mQTL, with SNPs stacked
# per chromosome (spread horizontally for visibility), points coloured by mQTL
# type; dashed lines at the suggestive (5e-8) and Bonferroni (1.2e-14) thresholds
plot_manhattan_stacked_by_type <- function(df, title_text, pal) {
  df_plot <- data.frame(chr       = factor(df$snp_chr, levels = 1:22),
                        logp      = -log10(df$pval),
                        mqtl_type = factor(df$mqtl_type, levels = c("cis_long", "trans_s", "trans_d")))
  
  # Draw light types first, so darker (closer) types are on top
  df_plot <- df_plot[order(df_plot$mqtl_type, decreasing = TRUE), ]
  
  ggplot(df_plot, aes(x = chr, y = logp, colour = mqtl_type)) +
    geom_point(position = position_jitter(width = 0.25, height = 0, seed = 1),
               size = 0.6, alpha = 0.7) +
    geom_hline(yintercept = -log10(5e-8),    linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = -log10(1.2e-14), linetype = "dashed", colour = "grey20") +
    scale_colour_manual(values = pal, name = "mQTL type") +
    labs(title = title_text, x = "Chromosome (SNP)", y = expression(-log[10](P))) +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

#==============================================================================#----
# SNP-CpG DISTANCE HISTOGRAM                                                   #----
#==============================================================================#----
# plot_distance_hist(): histogram of the signed SNP-CpG distance (SNP position
# minus CpG position, in Mb) for same-chromosome mQTLs within +/- window_mb;
# dashed lines at +/- 2 Mb mark the cis_long / trans_s boundary
plot_distance_hist <- function(df, window_mb, title_text, fill_col) {
  df_dist <- df[df$same_chr, ]
  dist_mb <- (as.numeric(df_dist$snp_pos) - as.numeric(df_dist$cpg_pos)) / 1e6
  dist_mb <- dist_mb[abs(dist_mb) <= window_mb]
  
  ggplot(data.frame(dist_mb = dist_mb), aes(x = dist_mb)) +
    geom_histogram(bins = 100, fill = fill_col, colour = "black", linewidth = 0.1) +
    geom_vline(xintercept = c(-2, 2), linetype = "dashed", colour = "grey40") +
    coord_cartesian(xlim = c(-window_mb, window_mb)) +
    labs(title = title_text,
         subtitle = paste0("Window: ±", window_mb, " Mb · N = ",
                           format(length(dist_mb), big.mark = ","), " mQTLs"),
         x = "SNP position − CpG position (Mb)", y = "Number of mQTLs") +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

# plot_distance_hist_sets(): as plot_distance_hist(), with all, suggestive and
# Bonferroni mQTLs overlaid in one histogram (sets are nested, so each set is
# drawn in front of the previous one, not stacked)
plot_distance_hist_sets <- function(df, window_mb, title_text, pal) {
  df_dist <- df[df$same_chr, ]
  df_dist$dist_mb <- (as.numeric(df_dist$snp_pos) - as.numeric(df_dist$cpg_pos)) / 1e6
  df_dist <- df_dist[abs(df_dist$dist_mb) <= window_mb, ]
  
  # One row per mQTL and set it belongs to
  dist_all  <- data.frame(dist_mb = df_dist$dist_mb,                  pval_set = "all")
  dist_sugg <- data.frame(dist_mb = df_dist$dist_mb[df_dist$pval_sug], pval_set = "sugg")
  dist_bn   <- data.frame(dist_mb = df_dist$dist_mb[df_dist$pval_bn],  pval_set = "bn")
  dist_sets <- rbind(dist_all, dist_sugg, dist_bn)
  dist_sets$pval_set <- factor(dist_sets$pval_set, levels = c("all", "sugg", "bn"))
  
  # Same bins for the three sets, so their bars line up
  bin_breaks <- seq(-window_mb, window_mb, length.out = 101)
  
  ggplot(dist_sets, aes(x = dist_mb, fill = pval_set)) +
    geom_histogram(breaks = bin_breaks, position = "identity", colour = "black", linewidth = 0.1) +
    geom_vline(xintercept = c(-2, 2), linetype = "dashed", colour = "grey40") +
    scale_fill_manual(values = pal, name = "P-value set",
                      labels = c(all = "All", sugg = "Suggestive", bn = "Bonferroni")) +
    labs(title = title_text,
         subtitle = paste0("Window: ±", window_mb, " Mb · N = ",
                           format(nrow(dist_all), big.mark = ","), " mQTLs"),
         x = "SNP position − CpG position (Mb)", y = "Number of mQTLs") +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

#==============================================================================#----
# EFFECT SIZE VS DISTANCE                                                      #----
#==============================================================================#----
# plot_effect_vs_distance(): effect size (coef) vs signed SNP-CpG distance
# (SNP position minus CpG position, in Mb) for same-chromosome mQTLs within
# +/- window_mb, for the P-value sets given in `sets` (all, sugg, bn).
# Several sets are overlaid: all drawn first, Bonferroni in front.
plot_effect_vs_distance <- function(df, title_text, pal, sets = c("all", "sugg", "bn"), window_mb = 10) {
  df_dist <- df[df$same_chr, ]
  df_dist$dist_mb <- (as.numeric(df_dist$snp_pos) - as.numeric(df_dist$cpg_pos)) / 1e6
  df_dist <- df_dist[abs(df_dist$dist_mb) <= window_mb, ]
  
  # One row per mQTL and requested set it belongs to
  pts <- data.frame()
  if ("all" %in% sets) {
    pts <- rbind(pts, data.frame(dist_mb = df_dist$dist_mb, coef = df_dist$coef, pval_set = "all"))
  }
  if ("sugg" %in% sets) {
    df_sugg <- df_dist[df_dist$pval_sug, ]
    pts <- rbind(pts, data.frame(dist_mb = df_sugg$dist_mb, coef = df_sugg$coef, pval_set = "sugg"))
  }
  if ("bn" %in% sets) {
    df_bn <- df_dist[df_dist$pval_bn, ]
    pts <- rbind(pts, data.frame(dist_mb = df_bn$dist_mb, coef = df_bn$coef, pval_set = "bn"))
  }
  pts$pval_set <- factor(pts$pval_set, levels = c("all", "sugg", "bn"))
  pts <- pts[order(pts$pval_set), ]                       # all first, Bonferroni on top
  
  # Subtitle: window and N per set
  set_labels <- c(all = "All", sugg = "Suggestive", bn = "Bonferroni")
  n_set      <- table(droplevels(pts$pval_set))
  n_text     <- paste0(set_labels[names(n_set)], " N = ", format(as.numeric(n_set), big.mark = ","),
                       collapse = " · ")
  
  ggplot(pts, aes(x = dist_mb, y = coef, colour = pval_set)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_vline(xintercept = c(-2, 2), linetype = "dashed", colour = "grey40") +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_colour_manual(values = pal, name = "P-value set", labels = set_labels) +
    coord_cartesian(xlim = c(-window_mb, window_mb)) +
    labs(title = title_text,
         subtitle = paste0("Window: ±", window_mb, " Mb · ", n_text),
         x = "SNP position − CpG position (Mb)", y = "Effect size (coef)") +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

#==============================================================================#----
# -log10(P) VS DISTANCE                                                        #----
#==============================================================================#----
# plot_logp_vs_distance(): -log10(P) vs signed SNP-CpG distance (SNP position
# minus CpG position, in Mb) for same-chromosome mQTLs within +/- window_mb,
# for the P-value sets given in `sets` (all, sugg, bn). Several sets are
# overlaid: all drawn first, Bonferroni in front. Dashed horizontal lines at
# the suggestive (5e-8) and Bonferroni (1.2e-14) thresholds.
plot_logp_vs_distance <- function(df, title_text, pal, sets = c("all", "sugg", "bn"), window_mb = 10) {
  df_dist <- df[df$same_chr, ]
  df_dist$dist_mb <- (as.numeric(df_dist$snp_pos) - as.numeric(df_dist$cpg_pos)) / 1e6
  df_dist$logp    <- -log10(df_dist$pval)
  df_dist <- df_dist[abs(df_dist$dist_mb) <= window_mb, ]
  
  # One row per mQTL and requested set it belongs to
  # One row per mQTL and requested set it belongs to (sets without mQTLs are skipped)
  pts <- data.frame()
  if ("all" %in% sets && nrow(df_dist) > 0) {
    pts <- rbind(pts, data.frame(dist_mb = df_dist$dist_mb, logp = df_dist$logp,
                                 chr = df_dist$snp_chr, pval_set = "all"))
  }
  if ("sugg" %in% sets && any(df_dist$pval_sug)) {
    df_sugg <- df_dist[df_dist$pval_sug, ]
    pts <- rbind(pts, data.frame(dist_mb = df_sugg$dist_mb, logp = df_sugg$logp,
                                 chr = df_sugg$snp_chr, pval_set = "sugg"))
  }
  if ("bn" %in% sets && any(df_dist$pval_bn)) {
    df_bn <- df_dist[df_dist$pval_bn, ]
    pts <- rbind(pts, data.frame(dist_mb = df_bn$dist_mb, logp = df_bn$logp,
                                 chr = df_bn$snp_chr, pval_set = "bn"))
  }
  pts$pval_set <- factor(pts$pval_set, levels = c("all", "sugg", "bn"))
  pts <- pts[order(pts$pval_set), ]                       # all first, Bonferroni on top
  # Chromosomes in numeric order, labelled "chr 1", "chr 2", ... in facet panels
  pts$chr <- factor(pts$chr, levels = 1:22, labels = paste("chr", 1:22))
  
  # Subtitle: window and N per set
  set_labels <- c(all = "All", sugg = "Suggestive", bn = "Bonferroni")
  n_set      <- table(droplevels(pts$pval_set))
  n_text     <- paste0(set_labels[names(n_set)], " N = ", format(as.numeric(n_set), big.mark = ","),
                       collapse = " · ")
  
  ggplot(pts, aes(x = dist_mb, y = logp, colour = pval_set)) +
    geom_hline(yintercept = -log10(5e-8),    linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = -log10(1.2e-14), linetype = "dashed", colour = "grey20") +
    geom_vline(xintercept = c(-2, 2), linetype = "dashed", colour = "grey40") +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_colour_manual(values = pal, name = "P-value set", labels = set_labels) +
    coord_cartesian(xlim = c(-window_mb, window_mb)) +
    labs(title = title_text,
         subtitle = paste0("Window: ±", window_mb, " Mb · ", n_text),
         x = "SNP position − CpG position (Mb)", y = expression(-log[10](P))) +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) + 
    if (nlevels(droplevels(pts$pval_set)) == 1) theme(legend.position = "none") else NULL
}


#==============================================================================#----
# DNAm BY MATERNAL AND FETAL GENOTYPE                                          #----
#==============================================================================#----
# plot_genotype_boxplots(): for one mQTL, box plots of DNAm (RNT) by the
# child's genotype (left) and by the mother's genotype (right). Dosages are
# rounded to genotypes (0, 1, 2 copies of the effect allele); the number of
# placentas per genotype is shown under each box.
plot_genotype_boxplots <- function(df_one, title_text, subtitle_text, pal_m, pal_c) {
  df_one$geno_m <- factor(round(df_one$snp_m), levels = 0:2)
  df_one$geno_c <- factor(round(df_one$snp_c), levels = 0:2)
  
  # x-axis labels with N per genotype, e.g. "1\n(n = 182)"
  labels_m <- paste0(0:2, "\n(n = ", as.numeric(table(df_one$geno_m)), ")")
  labels_c <- paste0(0:2, "\n(n = ", as.numeric(table(df_one$geno_c)), ")")
  ea       <- df_one$ea_key[1]
  
  plot_child <- ggplot(df_one[!is.na(df_one$geno_c), ], aes(x = geno_c, y = dnam, fill = geno_c)) +
    geom_boxplot(outlier.size = 0.8) +
    scale_fill_manual(values = setNames(pal_c, 0:2), drop = FALSE) +
    scale_x_discrete(labels = labels_c, drop = FALSE) +
    labs(title = "Child", x = paste0("Genotype (copies of ", ea, ")"), y = "DNAm (RNT)") +
    theme_mqtl() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5))
  
  plot_mother <- ggplot(df_one[!is.na(df_one$geno_m), ], aes(x = geno_m, y = dnam, fill = geno_m)) +
    geom_boxplot(outlier.size = 0.8) +
    scale_fill_manual(values = setNames(pal_m, 0:2), drop = FALSE) +
    scale_x_discrete(labels = labels_m, drop = FALSE) +
    labs(title = "Mother", x = paste0("Genotype (copies of ", ea, ")"), y = "DNAm (RNT)") +
    theme_mqtl() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5))
  
  (plot_child | plot_mother) +
    plot_annotation(title = title_text, subtitle = subtitle_text)
}


# plot_genotype_violins(): for one mQTL, violin plots of DNAm (RNT) by the
# child's genotype (A) and the mother's genotype (B), with individual placentas
# as jittered points and the mean as a black bar. Both panels share the y-axis.
plot_genotype_violins <- function(df_one, title_text, subtitle_text, pal_m, pal_c) {
  df_one$geno_m <- factor(round(df_one$snp_m), levels = 0:2)
  df_one$geno_c <- factor(round(df_one$snp_c), levels = 0:2)
  
  # x-axis labels with N per genotype
  labels_m <- paste0(0:2, "\nn = ", as.numeric(table(df_one$geno_m)))
  labels_c <- paste0(0:2, "\nn = ", as.numeric(table(df_one$geno_c)))
  ea       <- df_one$ea_key[1]
  
  # Same y-range for both panels (DNAm range plus 5%)
  y_lim <- range(df_one$dnam, na.rm = TRUE) + c(-1, 1) * 0.05 * diff(range(df_one$dnam, na.rm = TRUE))
  
  plot_child <- ggplot(df_one[!is.na(df_one$geno_c), ], aes(x = geno_c, y = dnam, fill = geno_c)) +
    geom_violin(trim = FALSE) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.5) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.4) +
    scale_fill_manual(values = setNames(pal_c, 0:2), drop = FALSE) +
    scale_x_discrete(labels = labels_c, drop = FALSE) +
    coord_cartesian(ylim = y_lim) +
    labs(title = "Child", x = paste0("Genotype (copies of ", ea, ")"), y = "DNAm (RNT)") +
    theme_mqtl() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5))
  
  plot_mother <- ggplot(df_one[!is.na(df_one$geno_m), ], aes(x = geno_m, y = dnam, fill = geno_m)) +
    geom_violin(trim = FALSE) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.5) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.4) +
    scale_fill_manual(values = setNames(pal_m, 0:2), drop = FALSE) +
    scale_x_discrete(labels = labels_m, drop = FALSE) +
    coord_cartesian(ylim = y_lim) +
    labs(title = "Mother", x = paste0("Genotype (copies of ", ea, ")"), y = "DNAm (RNT)") +
    theme_mqtl() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 0, hjust = 0.5))
  
  (plot_child | plot_mother) +
    plot_annotation(title = title_text, subtitle = subtitle_text, tag_levels = "A")
}