#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Summary tables of the true maternal categories built in
# script 6, for the 1,575 candidate maternal mQTLs:
#   1. Per category (and in total and for the true maternal mQTLs): N mQTLs,
#      CpGs, SNPs, maternal loci and lead SNPs, and N mQTLs with and without
#      the P-value flags of the meta-analysed adjusted effects (P <= 5e-8)
#   2. Lists: true maternal mQTLs (one row per mQTL and one row per CpG) and
#      discordant_sign mQTLs for the manual review
# Categories and cut-offs are described in the header of script 6; the cut-offs
# in SET UP must be the same as in script 6 (they are only used to check the
# categories). The distribution of the log2 ratio with the cut-off lines is
# plotted in a separate script.

# [INPUT]:
# - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_class.rds (script 6): all
#   1,575 candidates, with the columns of script 5 plus sign_lm_fet_mat,
#   log2r_lm_fet_mat, ratio_lm_fet_mat, category_mat, true_mat,
#   pval_sug_lm_mat and pval_sug_lm_fet

# [OUTPUT]: results/8_Maternal_mQTLs/
# - true_maternal_categories.xlsx, sheets:
#     summary        : per category, total and true maternal: N mQTLs, CpGs,
#                      SNPs, maternal loci (snp_locus_mat) and lead SNPs
#                      (snp_lead_mat), and N mQTLs:
#                        n_mat_sug / n_mat_not_sug : pval_sug_lm_mat TRUE / FALSE
#                        n_fet_sug / n_fet_not_sug : pval_sug_lm_fet TRUE / FALSE
#                        n_mat_sug_fet_not         : pval_sug_lm_mat TRUE and
#                                                    pval_sug_lm_fet FALSE
#     true_mat_mqtls : true maternal mQTLs (true_mat = TRUE), one row per mQTL,
#                      sorted by category and pval_lm_mat
#     true_mat_cpgs  : true maternal CpGs, one row per CpG with its SNP of
#                      lowest pval_lm_mat (snp_key_top), N mQTLs and N loci
#     discordant     : discordant_sign mQTLs, sorted by pval_lm_mat, with the
#                      cohort-specific effects and an empty review_true_mat
#                      column for the manual decision (TRUE / FALSE)
# - true_mat_mqtls_meta.rds: true maternal mQTLs (true_mat = TRUE), all columns



#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_functions.R")
library(writexl)

dir_out <- "results/8_Maternal_mQTLs"

# Cut-offs on log2_ratio = log2(|b_child| / |b_mother|), as in script 6
cut_only_mat <- -1.0     # below: only_maternal (child < 50% of mother)
cut_mainly   <- -0.4     # -1.0 to -0.4: both_mat (child 50% to 75.8%)
cut_fet      <-  0.4     # -0.4 to 0.4: both; above: both_fet (child > 132%)

# Categories counted as true maternal, as in script 6
cat_true_mat <- c("only_maternal", "both_mat")

cat_levels <- c("only_maternal", "both_mat", "both", "both_fet", "discordant_sign")

# classify_mat(): same function as in script 6
classify_mat <- function(sign_fm, log2r, cut_mainly) {
  out <- ifelse(log2r < cut_only_mat, "only_maternal",
                ifelse(log2r < cut_mainly,   "both_mat",
                       ifelse(log2r <= cut_fet,     "both", "both_fet")))
  out[sign_fm == "opposite"] <- "discordant_sign"
  factor(out, levels = cat_levels)
}


#==============================================================================#----
# 1. Load data                                                                 #----
#==============================================================================#----
res <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))   # 1,575
stopifnot(nrow(res) == 1575, !anyDuplicated(res$mQTL),
          all(levels(res$category_mat) == cat_levels),
          !anyNA(res$pval_sug_lm_mat), !anyNA(res$pval_sug_lm_fet))

# Check: the categories of script 6 match the cut-offs of this script
stopifnot(all(classify_mat(res$sign_lm_fet_mat, res$log2r_lm_fet_mat, cut_mainly) ==
                res$category_mat))

table(res$category_mat, useNA = "ifany")
# only_maternal        both_mat            both        both_fet discordant_sign 
#           161             570             608             130             106 

table(res$true_mat, useNA = "ifany")                          # NA = discordant_sign
# FALSE  TRUE  <NA> 
#   738   731   106 

#==============================================================================#----
# 2. Summary per category                                                      #----
#==============================================================================#----
# count_set(): counts for the mQTLs in in_set (logical vector over res)
count_set <- function(in_set) {
  data.frame(n_mqtl             = sum(in_set),
             n_cpg              = length(unique(res$CpG[in_set])),
             n_snp              = length(unique(res$snp_key[in_set])),
             n_locus            = length(unique(na.omit(res$snp_locus_mat[in_set]))),
             n_lead             = length(unique(na.omit(res$snp_lead_mat[in_set]))),
             n_mat_sug          = sum(res$pval_sug_lm_mat[in_set]),
             n_mat_not_sug      = sum(!res$pval_sug_lm_mat[in_set]),
             n_fet_sug          = sum(res$pval_sug_lm_fet[in_set]),
             n_fet_not_sug      = sum(!res$pval_sug_lm_fet[in_set]),
             n_mat_sug_fet_not  = sum(res$pval_sug_lm_mat[in_set] & !res$pval_sug_lm_fet[in_set]))
}

in_true_mat <- res$true_mat %in% TRUE                         # NA (discordant) excluded

summ_cat <- do.call(rbind, lapply(cat_levels, function(k) count_set(res$category_mat == k)))
summ_cat <- rbind(summ_cat,
                  count_set(rep(TRUE, nrow(res))),
                  count_set(in_true_mat))
summ_cat <- data.frame(category = c(cat_levels, "total", "true_maternal"),
                       true_mat = c(ifelse(cat_levels == "discordant_sign", "review",
                                           cat_levels %in% cat_true_mat), "", "TRUE"),
                       summ_cat)
rownames(summ_cat) <- NULL

stopifnot(sum(summ_cat$n_mqtl[summ_cat$category %in% cat_levels]) == nrow(res),
          summ_cat$n_mqtl[summ_cat$category == "true_maternal"] ==
            sum(summ_cat$n_mqtl[summ_cat$category %in% cat_true_mat]),
          all(summ_cat$n_mat_sug + summ_cat$n_mat_not_sug == summ_cat$n_mqtl),
          all(summ_cat$n_fet_sug + summ_cat$n_fet_not_sug == summ_cat$n_mqtl))
summ_cat
# category true_mat n_mqtl n_cpg n_snp n_locus n_lead n_mat_sug n_mat_not_sug n_fet_sug n_fet_not_sug n_mat_sug_fet_not
# 1   only_maternal     TRUE    161    47   136      42     43        60           101         0           161                60
# 2        both_mat     TRUE    570    28   519      20     22       330           240        16           554               314
# 3            both    FALSE    608    37   555      26     30       223           385        78           530               164
# 4        both_fet    FALSE    130    37   125      32     33         0           130        58            72                 0
# 5 discordant_sign   review    106    38   104      36     36        78            28         0           106                78
# 6           total            1575   139  1225     116    125       691           884       152          1423               616
# 7   true_maternal     TRUE    731    68   647      56     59       390           341        16           715               374

#==============================================================================#----
# 3. Lists of true maternal and discordant mQTLs                               #----
#==============================================================================#----
list_cols <- c("mQTL", "CpG", "cpg_gene", "snp_key", "snp_rs_mat", "snp_locus_mat",
               "snp_lead_mat", "snp_gene_mat", "mqtl_type", "ea_key", "nea_key",
               "n_cohorts", "category_mat",
               "coef_lm_mat", "se_lm_mat", "pval_lm_mat", "pval_sug_lm_mat",
               "direction_lm_mat", "q_pval_lm_mat", "i2_lm_mat",
               "coef_lm_fet", "se_lm_fet", "pval_lm_fet", "pval_sug_lm_fet",
               "direction_lm_fet", "log2r_lm_fet_mat", "ratio_lm_fet_mat")
stopifnot(all(list_cols %in% colnames(res)))

# 3.1 True maternal mQTLs, one row per mQTL
true_mat_meta <- res[in_true_mat, ]
true_mat_meta <- true_mat_meta[order(true_mat_meta$category_mat, true_mat_meta$pval_lm_mat), ]
count_mqtls(true_mat_meta, "True maternal mQTLs", snp_col = "snp_key", cpg_col = "CpG")
# True maternal mQTLs                      mQTLs = 731 | SNPs = 647 | CpGs = 68

tab_true_mat <- true_mat_meta[, list_cols]
tab_true_mat$category_mat <- as.character(tab_true_mat$category_mat)

# 3.2 True maternal CpGs, one row per CpG with its SNP of lowest maternal P
tab_cpg <- true_mat_meta[order(true_mat_meta$CpG, true_mat_meta$pval_lm_mat), list_cols]
tab_cpg <- tab_cpg[!duplicated(tab_cpg$CpG), ]
tab_cpg$n_mqtl  <- as.vector(table(true_mat_meta$CpG)[tab_cpg$CpG])
tab_cpg$n_locus <- as.vector(tapply(true_mat_meta$snp_locus_mat, true_mat_meta$CpG,
                                    function(x) length(unique(na.omit(x))))[tab_cpg$CpG])
tab_cpg <- tab_cpg[order(tab_cpg$pval_lm_mat), ]
colnames(tab_cpg)[colnames(tab_cpg) == "snp_key"] <- "snp_key_top"
tab_cpg$category_mat <- as.character(tab_cpg$category_mat)
stopifnot(nrow(tab_cpg) == length(unique(true_mat_meta$CpG)),
          sum(tab_cpg$n_mqtl) == nrow(true_mat_meta))

# 3.3 Discordant mQTLs, with the cohort-specific effects and an empty column
# for the manual decision (TRUE / FALSE)
review_cols <- c("coef_lm_mat_bisc", "pval_lm_mat_bisc", "coef_lm_fet_bisc", "pval_lm_fet_bisc",
                 "coef_lm_mat_inma", "pval_lm_mat_inma", "coef_lm_fet_inma", "pval_lm_fet_inma")
stopifnot(all(review_cols %in% colnames(res)))

discordant <- res[res$category_mat == "discordant_sign", ]
discordant <- discordant[order(discordant$pval_lm_mat), ]

tab_discordant <- discordant[, c(list_cols, review_cols)]
tab_discordant$category_mat    <- as.character(tab_discordant$category_mat)
tab_discordant$review_true_mat <- NA                         # to fill in manually
stopifnot(nrow(tab_discordant) == sum(is.na(res$true_mat)))


#==============================================================================#----
# 4. Save                                                                      #----
#==============================================================================#----
write_xlsx(list(summary        = summ_cat,
                true_mat_mqtls = tab_true_mat,
                true_mat_cpgs  = tab_cpg,
                discordant     = tab_discordant),
           file.path(dir_out, "true_maternal_categories.xlsx"))

saveRDS(true_mat_meta, file.path(dir_out, "true_mat_mqtls_meta.rds"))


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----