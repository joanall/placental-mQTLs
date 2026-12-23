#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Classifies the 1,575 candidate maternal mQTLs by comparing the
# meta-analysed fetal and maternal effects of the mutually adjusted models
# (script 5), to define the final true maternal mQTLs. Criteria proposed by
# Mariona Bustamante, based on three features:
#   - sign:       same or opposite sign of b_child (coef_lm_fet) and b_mother (coef_lm_mat)
#   - log2_ratio: log2(|b_child| / |b_mother|); < 0 = larger maternal effect
#   - ratio:      |b_child| / |b_mother| = 2^log2_ratio (child magnitude as % of the mother's)
#
# Categories (cut-offs in the SET UP section):
#   - discordant_sign: opposite signs, any log2_ratio
#                      --> effects in opposite directions; can be true maternal or
#                          not, so they are checked manually (true_mat = NA)
#   - only_maternal:   same sign | log2_ratio < -1.0        | b_child < 50% of b_mother
#                      --> fetal effect very small relative to the maternal one
#   - both_mat:        same sign | -1.0 <= log2_ratio < -0.4 | b_child 50% to 75.8%
#                      --> effect in both, but the maternal magnitude is larger
#   - both:            same sign | -0.4 <= log2_ratio <= 0.4 | b_child 75.8% to 132%
#                      --> similar magnitudes in child and mother
#   - both_fet:        same sign | log2_ratio > 0.4         | b_child > 132%
#                      --> child magnitude larger than the mother's despite the
#                          maternal selection
#
# Final true maternal mQTLs: the categories in cat_true_mat (default only_maternal
# and both_mat, i.e. same sign and child effect < 75.8% of the maternal one).
# discordant_sign mQTLs are left undecided (true_mat = NA) until they are
# reviewed manually; they are listed in the sheet discordant.
#
# Reference cut-offs for log2_ratio (2^cut-off = child magnitude vs mother):
#   -1.0 -> 50.0% | -0.5 -> 70.7% | -0.4 -> 75.8% (used) | -0.3 -> 81.2%
# The number of mQTLs per category with each reference cut-off is given in the
# summary table (sheet cutoffs), as a sensitivity check.

# [INPUT]:
# - Meta-analysed mutually adjusted models, characterised (script 5; columns
#   described in its header): results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs.rds

# [OUTPUT]: results/8_Maternal_mQTLs/
# - meta_lm_cand_mat_mQTLs_class.rds: all 1,575 candidates, all columns of the
#   input plus:
#     sign_lm_fet_mat  : "same" or "opposite" sign of coef_lm_fet and coef_lm_mat
#     log2r_lm_fet_mat : log2(|coef_lm_fet| / |coef_lm_mat|)
#     ratio_lm_fet_mat : |coef_lm_fet| / |coef_lm_mat| (child effect as a
#                        proportion of the maternal one)
#     category_mat     : discordant_sign, only_maternal, both_mat, both, both_fet
#     true_mat         : TRUE if category_mat is in cat_true_mat, NA for
#                        discordant_sign (manual review), FALSE otherwise
# - true_mat_mqtls_meta.rds: the true maternal mQTLs only (true_mat = TRUE;
#   discordant_sign not included until reviewed)
# - true_maternal_categories.xlsx, sheets:
#     summary     : per category, N mQTLs, CpGs, SNPs and maternal loci, and
#                   median pval_lm_mat and pval_lm_fet
#     cutoffs     : N mQTLs per category with each reference cut-off (-0.3 to -0.5)
#     true_mat    : list of true maternal mQTLs, sorted by category and pval_lm_mat
#     discordant  : discordant_sign mQTLs for manual review, with the cohort-specific
#                   effects and an empty review_true_mat column for the decision
# - plots_categories/:
#     log2r_hist_categories.png  : distribution of log2_ratio, with the cut-offs
#     effects_categories.png     : |b_mother| vs |b_child|, coloured by category


#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
library(ggplot2)
library(writexl)

dir_out   <- "results/8_Maternal_mQTLs"
dir_plots <- file.path(dir_out, "plots_categories")
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)

# Cut-offs on log2_ratio = log2(|b_child| / |b_mother|)
cut_only_mat <- -1.0     # below: only_maternal (child < 50% of mother)
cut_mainly   <- -0.4     # -1.0 to -0.4: both_mat (child 50% to 75.8%)
cut_fet      <-  0.4     # -0.4 to 0.4: both; above: both_fet (child > 132%)

# Categories counted as true maternal
cat_true_mat <- c("only_maternal", "both_mat")

# Reference cut-offs for cut_mainly, compared in the summary (sheet cutoffs)
cut_mainly_ref <- c(-0.3, -0.4, -0.5)

cat_levels <- c("only_maternal", "both_mat", "both", "both_fet", "discordant_sign")


#==============================================================================#----
# 1. Load data                                                                 #----
#==============================================================================#----
res <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs.rds"))       # 1,575
stopifnot(nrow(res) == 1575, !anyDuplicated(res$mQTL),
          !anyNA(res$coef_lm_mat), !anyNA(res$coef_lm_fet))


#==============================================================================#----
# 2. Sign, log2 ratio and ratio of the adjusted effects                        #----
#==============================================================================#----
# b_child = coef_lm_fet (fetal effect adjusted for the maternal genotype)
# b_mother = coef_lm_mat (maternal effect adjusted for the fetal genotype)
res$sign_lm_fet_mat  <- ifelse(sign(res$coef_lm_fet) == sign(res$coef_lm_mat), "same", "opposite")
res$log2r_lm_fet_mat <- log2(abs(res$coef_lm_fet) / abs(res$coef_lm_mat))
res$ratio_lm_fet_mat <- abs(res$coef_lm_fet) / abs(res$coef_lm_mat)
stopifnot(all(is.finite(res$log2r_lm_fet_mat)))   # no zero effects

table(res$sign_lm_fet_mat)
summary(res$log2r_lm_fet_mat)


#==============================================================================#----
# 3. Categories                                                                #----
#==============================================================================#----
# classify_mat(): category of each mQTL from its sign and log2 ratio; the cut-off
# between both_mat and both (cut_mainly) is an argument, for the sensitivity check
classify_mat <- function(sign_fm, log2r, cut_mainly) {
  out <- ifelse(log2r < cut_only_mat, "only_maternal",
         ifelse(log2r < cut_mainly,   "both_mat",
         ifelse(log2r <= cut_fet,     "both", "both_fet")))
  out[sign_fm == "opposite"] <- "discordant_sign"
  factor(out, levels = cat_levels)
}

res$category_mat <- classify_mat(res$sign_lm_fet_mat, res$log2r_lm_fet_mat, cut_mainly)
res$true_mat     <- res$category_mat %in% cat_true_mat
res$true_mat[res$category_mat == "discordant_sign"] <- NA   # manual review

table(res$category_mat, useNA = "ifany")
table(res$true_mat, useNA = "ifany")                         # NA = discordant_sign

# Checks: categories match the rules
same <- res$sign_lm_fet_mat == "same"
stopifnot(all(res$category_mat[!same] == "discordant_sign"),
          all(res$ratio_lm_fet_mat[same & res$category_mat == "only_maternal"] < 0.5),
          all(res$ratio_lm_fet_mat[same & res$category_mat == "both_mat"] >= 0.5 &
              res$ratio_lm_fet_mat[same & res$category_mat == "both_mat"] < 2^cut_mainly),
          all(res$ratio_lm_fet_mat[same & res$category_mat == "both_fet"] > 2^cut_fet))


#==============================================================================#----
# 4. Summary tables                                                            #----
#==============================================================================#----
# 4.1 Per category: N mQTLs, CpGs, SNPs, maternal loci and median P-values
summ_cat <- data.frame(category = cat_levels)
summ_cat$true_mat   <- ifelse(summ_cat$category == "discordant_sign", "review",
                              summ_cat$category %in% cat_true_mat)
summ_cat$n_mqtl     <- sapply(cat_levels, function(k) sum(res$category_mat == k))
summ_cat$n_cpg      <- sapply(cat_levels, function(k) length(unique(res$CpG[res$category_mat == k])))
summ_cat$n_snp      <- sapply(cat_levels, function(k) length(unique(res$snp_key[res$category_mat == k])))
summ_cat$n_locus    <- sapply(cat_levels, function(k) length(unique(res$snp_locus_mat[res$category_mat == k])))
summ_cat$median_pval_lm_mat <- sapply(cat_levels, function(k) median(res$pval_lm_mat[res$category_mat == k]))
summ_cat$median_pval_lm_fet <- sapply(cat_levels, function(k) median(res$pval_lm_fet[res$category_mat == k]))
rownames(summ_cat) <- NULL
stopifnot(sum(summ_cat$n_mqtl) == nrow(res))
summ_cat

# 4.2 Sensitivity: N mQTLs per category with each reference cut-off
summ_cut <- data.frame(category = cat_levels)
for (k in cut_mainly_ref) {
  cat_k <- classify_mat(res$sign_lm_fet_mat, res$log2r_lm_fet_mat, k)
  summ_cut[[paste0("cut_", k, "_child_", round(100 * 2^k, 1), "pct")]] <-
    as.vector(table(cat_k)[cat_levels])
}
summ_cut

# 4.3 True maternal and discordant mQTLs (lists)
list_cols <- c("mQTL", "CpG", "cpg_gene", "snp_key", "snp_rs_mat", "snp_locus_mat",
               "snp_gene_mat", "mqtl_type", "ea_key", "nea_key", "n_cohorts",
               "category_mat", "coef_lm_mat", "se_lm_mat", "pval_lm_mat",
               "direction_lm_mat", "coef_lm_fet", "se_lm_fet", "pval_lm_fet",
               "direction_lm_fet", "log2r_lm_fet_mat", "ratio_lm_fet_mat")
stopifnot(all(list_cols %in% colnames(res)))

true_mat_meta <- res[which(res$true_mat), ]                  # TRUE only (NA excluded)
true_mat_meta <- true_mat_meta[order(true_mat_meta$category_mat, true_mat_meta$pval_lm_mat), ]
count_mqtls(true_mat_meta, "True maternal mQTLs", snp_col = "snp_key", cpg_col = "CpG")

discordant <- res[res$category_mat == "discordant_sign", ]
discordant <- discordant[order(discordant$pval_lm_mat), ]

# Discordant: also the cohort-specific effects, and an empty column for the
# manual decision (TRUE / FALSE)
review_cols <- c("coef_lm_mat_bisc", "pval_lm_mat_bisc", "coef_lm_fet_bisc", "pval_lm_fet_bisc",
                 "coef_lm_mat_inma", "pval_lm_mat_inma", "coef_lm_fet_inma", "pval_lm_fet_inma")
stopifnot(all(review_cols %in% colnames(res)))

tab_true_mat   <- true_mat_meta[, list_cols]
tab_discordant <- discordant[, c(list_cols, review_cols)]
tab_discordant$review_true_mat <- NA                         # to fill in manually
tab_true_mat$category_mat   <- as.character(tab_true_mat$category_mat)
tab_discordant$category_mat <- as.character(tab_discordant$category_mat)


#==============================================================================#----
# 5. Plots                                                                     #----
#==============================================================================#----
# 5.1 Distribution of log2_ratio (same-sign mQTLs), with the cut-offs
p_hist <- ggplot(res[same, ], aes(x = log2r_lm_fet_mat, fill = category_mat)) +
  geom_histogram(binwidth = 0.1, boundary = 0, colour = NA) +
  geom_vline(xintercept = c(cut_only_mat, cut_mainly, cut_fet), linetype = "dashed", linewidth = 0.4) +
  scale_fill_manual(values = col_category, drop = FALSE, name = "Category") +
  labs(x = "log2(|b child| / |b mother|)", y = "Number of mQTLs",
       subtitle = paste0("Same-sign mQTLs (n = ", sum(same), "); discordant sign: n = ", sum(!same))) +
  theme_classic(base_size = 11)
ggsave(file.path(dir_plots, "log2r_hist_categories.png"), p_hist, width = 7, height = 4, dpi = 300)

# 5.2 |b_mother| vs |b_child|, with the ratio lines
lim_max <- max(abs(c(res$coef_lm_mat, res$coef_lm_fet)))
p_eff <- ggplot(res, aes(x = abs(coef_lm_mat), y = abs(coef_lm_fet), colour = category_mat)) +
  geom_abline(slope = 2^c(cut_only_mat, cut_mainly, cut_fet), intercept = 0,
              linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_point(size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = col_category, drop = FALSE, name = "Category") +
  coord_equal(xlim = c(0, lim_max), ylim = c(0, lim_max)) +
  labs(x = "|b mother| (maternal effect, adjusted)", y = "|b child| (fetal effect, adjusted)") +
  theme_classic(base_size = 11)
ggsave(file.path(dir_plots, "effects_categories.png"), p_eff, width = 6, height = 5, dpi = 300)


#==============================================================================#----
# 6. Save                                                                      #----
#==============================================================================#----
saveRDS(res,           file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))
saveRDS(true_mat_meta, file.path(dir_out, "true_mat_mqtls_meta.rds"))
write_xlsx(list(summary    = summ_cat,
                cutoffs    = summ_cut,
                true_mat   = tab_true_mat,
                discordant = tab_discordant),
           file.path(dir_out, "true_maternal_categories.xlsx"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
