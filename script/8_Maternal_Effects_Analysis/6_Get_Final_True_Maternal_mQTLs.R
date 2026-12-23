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
#     pval_sug_lm_mat  : TRUE if pval_lm_mat <= 5e-8 (meta-analysed maternal
#                        effect, adjusted for the fetal genotype)
#     pval_sug_lm_fet  : TRUE if pval_lm_fet <= 5e-8 (meta-analysed fetal
#                        effect, adjusted for the maternal genotype)
#   The P-value flags do not remove any mQTL: all candidates are kept for the
#   locus definition, and the flags are used to describe or filter later.
# - true_mat_mqtls_meta.rds: the true maternal mQTLs only (true_mat = TRUE;
#   discordant_sign not included until reviewed)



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

# P-value threshold for the flags of the meta-analysed adjusted effects
pval_thr <- 5e-8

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
# opposite     same 
#      106     1469 

summary(res$log2r_lm_fet_mat)
# Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
# -10.88307  -0.83334  -0.41933  -0.69196  -0.07797   5.65058 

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
# only_maternal        both_mat            both        both_fet discordant_sign 
# 161             570             608             130             106 

table(res$true_mat, useNA = "ifany")                         # NA = discordant_sign
# FALSE  TRUE  <NA> 
#   738   731   106 

# Checks: categories match the rules
same <- res$sign_lm_fet_mat == "same"
stopifnot(all(res$category_mat[!same] == "discordant_sign"),
          all(res$ratio_lm_fet_mat[same & res$category_mat == "only_maternal"] < 0.5),
          all(res$ratio_lm_fet_mat[same & res$category_mat == "both_mat"] >= 0.5 &
                res$ratio_lm_fet_mat[same & res$category_mat == "both_mat"] < 2^cut_mainly),
          all(res$ratio_lm_fet_mat[same & res$category_mat == "both_fet"] > 2^cut_fet))


#==============================================================================#----
# 4. P-value flags of the meta-analysed adjusted effects                       #----
#==============================================================================#----
# Flags only: no mQTL is removed, so all candidates are kept for the locus step
res$pval_sug_lm_mat <- res$pval_lm_mat <= pval_thr
res$pval_sug_lm_fet <- res$pval_lm_fet <= pval_thr
stopifnot(!anyNA(res$pval_sug_lm_mat), !anyNA(res$pval_sug_lm_fet))

table(res$pval_sug_lm_mat, useNA = "ifany")
# FALSE  TRUE 
# 884   691 

table(res$category_mat, res$pval_sug_lm_mat, useNA = "ifany")   # flag per category
#                  FALSE TRUE
# only_maternal     101   60
# both_mat          240  330
# both              385  223
# both_fet          130    0
# discordant_sign    28   78



#==============================================================================#----
# 5. Save                                                                      #----
#==============================================================================#----
saveRDS(res,           file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----