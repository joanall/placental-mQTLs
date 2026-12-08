#==============================================================================#
# Title: Maternal Genetic Effects on placental DNAm
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: Helper functions used across the analysis scripts. Load with:
#   source("script/00_functions.R")

#==============================================================================#----
# THRESHOLDS                                                                   #----
#==============================================================================#----
# Significance thresholds used across the project
p_sugg <- 5e-8      # suggestive (genome-wide)
p_bonf <- 1.2e-14   # Bonferroni: 0.05 / (5,075,839 SNPs x 790,664 CpGs) = 1.25e-14, rounded down

#==============================================================================#----
# COUNTS                                                                       #----
#==============================================================================#----
# count_mqtls(): prints the number of mQTLs (rows), unique SNPs and unique CpGs
# of a results table, and returns them invisibly as a named vector
count_mqtls <- function(df, label, snp_col = "variant_id", cpg_col = "phenotype_id") {
  n_mqtl <- c(n_mqtls = nrow(df),
              n_snps  = length(unique(df[[snp_col]])),
              n_cpgs  = length(unique(df[[cpg_col]])))
  cat(sprintf("%-40s mQTLs = %s | SNPs = %s | CpGs = %s\n", label,
              format(n_mqtl[["n_mqtls"]], big.mark = ","),
              format(n_mqtl[["n_snps"]],  big.mark = ","),
              format(n_mqtl[["n_cpgs"]],  big.mark = ",")))
  invisible(n_mqtl)
}

#==============================================================================#----
# ASSOCIATION TESTS                                                            #----
#==============================================================================#----
# Test association of each component with each covariate:
# linear regression, with ANOVA p-value for categorical covariates
test_association <- function(components, covariates, data, max_levels = 5) {
  results <- data.frame()
  for (component in components) {
    for (covar in covariates) {
      x <- data[[covar]]
      is_cat <- is.factor(x) || is.character(x) || length(unique(na.omit(x))) <= max_levels
      
      model_data <- data.frame(y = data[[component]], x = if (is_cat) factor(x) else x)
      model <- lm(y ~ x, data = model_data)
      
      if (is_cat) {
        p_val <- anova(model)[["Pr(>F)"]][1]           # categorical: overall test
      } else {
        p_val <- summary(model)$coefficients[2, 4]     # continuous: slope
      }
      results <- rbind(results, data.frame(
        Component = component,
        Covariate = covar,
        Type      = if (is_cat) "categorical" else "continuous",
        P.Value   = p_val,
        Radj2     = summary(model)$adj.r.squared,
        N         = nobs(model)
      ))
    }
  }
  results
}


#==============================================================================#----
# FORMATTING                                                                   #----
#==============================================================================#----
# get_stars(): significance stars from a P-value
# Significance stars
get_stars <- function(p) {
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
}


#==============================================================================#----
# PCs HEATMAP PLOT                                                             #----
#==============================================================================#----
# Heatmap: fill = -log10(P), text = R2 + P + stars
plot_heatmap <- function(df, title, y_lab) {
  ggplot(df, aes(x = Covariate, y = Component, fill = negLog10P)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = Label), size = 3, lineheight = 0.9) +
    fill_heat +
    labs(title = title,
         subtitle = "Fill = -log10(P); text = adjusted R², P-value, FDR stars",
         x = "Covariate", y = y_lab) +
    theme_mqtl()
}

#==============================================================================#----
# META-ANALYSIS QC PLOTS                                                       #----
#==============================================================================#----
# plot_distribution(): histogram of a numeric vector, computed before plotting
# so it stays fast for tens of millions of values
plot_distribution <- function(x, title, xlab, bins = 100) {
  x <- x[is.finite(x)]
  h <- hist(x, breaks = bins, plot = FALSE)
  df <- data.frame(mid = h$mids, count = h$counts)
  ggplot(df, aes(x = mid, y = count)) +
    geom_col(width = diff(h$breaks)[1], fill = "#0072B2") +
    labs(title = title,
         subtitle = paste0("N = ", format(length(x), big.mark = ",")),
         x = xlab, y = "Count") +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

# save_qc_plots(): distribution plots of the main GWAMA columns,
# one PNG per column plus one multi-page PDF with all of them
save_qc_plots <- function(df, label, file_prefix) {
  qc_cols   <- c("beta", "se", "_-log10_p-value", "q_p-value", "i2")
  qc_labels <- c("Meta-analysis beta", "Meta-analysis SE", "-log10(P)", "Q-test P-value", "I2")
  qc_tags   <- c("beta", "se", "log10p", "qtest", "i2")
  
  plots <- list()
  for (k in seq_along(qc_cols)) {
    plots[[k]] <- plot_distribution(df[[qc_cols[k]]],
                                    paste0(qc_labels[k], ": ", label), qc_labels[k])
    save_plot(plots[[k]], paste0(file_prefix, "_", qc_tags[k], ".png"), width = 8, height = 5)
  }
  
  pdf(paste0(file_prefix, ".pdf"), width = 8, height = 5)
  for (p in plots) print(p)
  dev.off()
}

# plot_concordance(): scatter of two analyses of the same values, with the
# identity line and the correlation; points on the line = identical results
plot_concordance <- function(x, y, title, xlab, ylab) {
  r <- cor(x, y, use = "complete.obs")
  df <- data.frame(x = x, y = y)
  ggplot(df, aes(x = x, y = y)) +
    geom_point(size = 0.4, alpha = 0.3, colour = "#0072B2") +
    geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = "dashed") +
    labs(title = title,
         subtitle = paste0("r = ", sprintf("%.5f", r), " · N = ", format(nrow(df), big.mark = ",")),
         x = xlab, y = ylab) +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

#==============================================================================#----
# CHROMOSOME COUNT SNPs / CpGs                                                 #----
#==============================================================================#----
# get_chr_counts(): unique CpGs or SNPs per chromosome, for each P-value set
# (all, suggestive, Bonferroni). Sets are nested, so a CpG/SNP can be counted
# in more than one set.
get_chr_counts <- function(df, feature) {
  chr_col <- paste0(feature, "_chr")
  
  # mQTLs in each set
  df_all  <- df
  df_sugg <- df[df$pval_sug, ]
  df_bn   <- df[df$pval_bn, ]
  
  # Unique CpGs/SNPs per chromosome in each set
  uniq_all  <- df_all[!duplicated(df_all[[feature]]), ]
  uniq_sugg <- df_sugg[!duplicated(df_sugg[[feature]]), ]
  uniq_bn   <- df_bn[!duplicated(df_bn[[feature]]), ]
  
  counts_all  <- as.data.frame(table(chr = factor(uniq_all[[chr_col]],  levels = 1:22)))
  counts_sugg <- as.data.frame(table(chr = factor(uniq_sugg[[chr_col]], levels = 1:22)))
  counts_bn   <- as.data.frame(table(chr = factor(uniq_bn[[chr_col]],   levels = 1:22)))
  
  counts_all$pval_set  <- "all"
  counts_sugg$pval_set <- "sugg"
  counts_bn$pval_set   <- "bn"
  
  counts <- rbind(counts_all, counts_sugg, counts_bn)
  counts$pval_set <- factor(counts$pval_set, levels = c("all", "sugg", "bn"))
  
  # Checks: "all" counts every unique CpG/SNP once; Bonferroni <= suggestive <= all
  stopifnot(sum(counts_all$Freq) == length(unique(df[[feature]])))
  stopifnot(all(counts_bn$Freq <= counts_sugg$Freq), all(counts_sugg$Freq <= counts_all$Freq))
  counts
}

#==============================================================================#----
# CHROMOSOME DISTRIBUTION PLOTS                                                #----
#==============================================================================#----
# plot_chr_distribution(): bar plot of counts per chromosome, one bar per P-value set
plot_chr_distribution <- function(counts, title_text, y_lab, pal) {
  ggplot(counts, aes(x = chr, y = Freq, fill = pval_set)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = pal, name = "P-value set",
                      labels = c(all = "All", sugg = "Suggestive", bn = "Bonferroni")) +
    labs(title = title_text, x = "Chromosome", y = y_lab) +
    theme_mqtl() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

