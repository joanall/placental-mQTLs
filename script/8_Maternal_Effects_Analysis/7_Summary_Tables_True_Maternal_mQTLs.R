#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: Summary tables of the mutually adjusted models of candidate
# maternal mQTLs (number of mQTLs, CpGs and SNPs):
#   Table A - classification of candidates (maternal, both, fetal, none), for
#             all candidates (SEL_test) and the Bonferroni subset (SEL_fin)
#   Table B - confirmed maternal mQTLs by mQTL type and by significance in
#             the meta-analyses
#   Table C - list of confirmed maternal mQTLs with meta-analysis and mutually
#             adjusted results, sorted by maternal P-value
#
# [INPUT]:
# - Candidates with classification (script 5):
#   results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs_class.rds
# - mQTL table with genomic and effect features (script 1):
#   results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds
#
# [OUTPUT]: results/8_Maternal_mQTLs/summary_tables_true_maternal_mqtls.xlsx
#   sheets "A_classification", "B_true_maternal", "C_list_true_maternal"

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(writexl)

dir_out <- "results/8_Maternal_mQTLs"

# 1. Load data
res_class <- readRDS(file.path(dir_out, "res_lm_cand_mat_mQTLs_class.rds"))
features  <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))

# 2. Add the per-subset meta-analysis statistics (removed in script 5), with
#    the prefix "meta_", so they are not confused with the mutually adjusted
#    coef_m / coef_c. Everything else (features, SNP annotation) is already in
#    res_class from script 5.
meta_cols <- c("coef_m", "pval_m", "coef_mp", "pval_mp", "coef_cp", "pval_cp")
feat_meta <- features[, c("mqtl", meta_cols)]
colnames(feat_meta)[-1] <- paste0("meta_", colnames(feat_meta)[-1])

cand <- merge(res_class, feat_meta, by.x = "mQTL", by.y = "mqtl")
stopifnot(nrow(cand) == nrow(res_class),                 # every candidate matched
          !any(grepl("\\.x$|\\.y$", colnames(cand))))    # no duplicated columns

# 3. Counts for a set of mQTLs: mQTLs, unique CpGs and SNPs, and from the
# maternal SNP annotation (Step 7): loci and lead SNPs
count_set <- function(in_set) {
  c(n_mqtl  = sum(in_set),
    n_cpg   = length(unique(cand$CpG[in_set])),
    n_snp   = length(unique(cand$snp_key[in_set])),
    n_locus = length(unique(na.omit(cand$snp_locus_mat[in_set]))),
    n_lead  = length(unique(na.omit(cand$snp_lead_mat[in_set]))))
}

#==============================================================================#----
# TABLE A: classification of candidates                                        #----
#==============================================================================#----
classes <- c("maternal", "both", "fetal", "none")

table_a <- rbind(
  sapply(classes, function(cl) count_set(cand$origin_adj == cl)),
  sapply(classes, function(cl) count_set(cand$origin_adj == cl & cand$SEL_fin))
)
table_a <- data.frame(candidates = rep(c("SEL_test", "SEL_fin"), each = 5),
                      count      = rownames(table_a),
                      table_a, row.names = NULL)
table_a
# table_a
# candidates   count maternal both fetal none
# 1    SEL_test  n_mqtl      264   95   149 1067
# 2    SEL_test   n_cpg       20    4    16  119
# 3    SEL_test   n_snp      233   95   147  895
# 4    SEL_test n_locus       16    4    15   97
# 5    SEL_test  n_lead       17    4    15  106
# 6     SEL_fin  n_mqtl      202   95    84  394
# 7     SEL_fin   n_cpg        8    4     6   20
# 8     SEL_fin   n_snp      185   95    83  355
# 9     SEL_fin n_locus        7    4     5   17
# 10    SEL_fin  n_lead        7    4     5   19
# Check: classes add up to all candidates
stopifnot(sum(table_a$maternal[1], table_a$both[1], table_a$fetal[1], table_a$none[1]) == nrow(cand))

#==============================================================================#----
# TABLE B: confirmed maternal mQTLs by feature                                 #----
#==============================================================================#----
is_mat <- cand$origin_adj == "maternal"

sets_b <- list(
  all_true_maternal = is_mat,
  trans_d           = is_mat & cand$mqtl_type == "trans_d",
  trans_s           = is_mat & cand$mqtl_type == "trans_s",
  bn_mp             = is_mat & cand$pval_sig_mp == "bn",
  sug_m_or_mp       = is_mat & (cand$pval_sig_m != "na" | cand$pval_sig_mp != "na"),
  in_SEL_fin        = is_mat & cand$SEL_fin
)

table_b <- t(sapply(sets_b, count_set))
table_b <- data.frame(set = rownames(table_b), table_b, row.names = NULL)
table_b
# set n_mqtl n_cpg n_snp n_locus n_lead
# 1 all_true_maternal    264    20   233      16     17
# 2           trans_d    264    20   233      16     17
# 3           trans_s      0     0     0       0      0
# 4             bn_mp    202     8   185       7      7
# 5       sug_m_or_mp    264    20   233      16     17
# 6        in_SEL_fin    202     8   185       7      7
#==============================================================================#----
# TABLE C: list of confirmed maternal mQTLs                                    #----
#==============================================================================#----
table_c <- cand[is_mat, c("mQTL", "CpG", "cpg_gene", "snp_key", "ea_key", "mqtl_type",
                          "snp_rs_mat", "snp_locus_mat", "snp_lead_mat", "snp_gene_mat",
                          "meta_coef_mp", "meta_pval_mp", "meta_coef_cp", "meta_pval_cp", "log2r_mp_cp",
                          "coef_m", "se_m", "pval_m", "coef_c", "se_c", "pval_c", "n")]
table_c <- table_c[order(table_c$pval_m), ]
rownames(table_c) <- NULL
# head(table_c)
# mQTL        CpG      cpg_gene         snp_key ea_key mqtl_type snp_rs_mat snp_locus_mat snp_lead_mat snp_gene_mat meta_coef_mp meta_pval_mp
# 1   cg27025247_4:4599145:C_T cg27025247 SMG6;SMG6;SRR   4:4599145:C_T      C   trans_d rs28858968           116   rs62289944    STX18-AS1     0.513840     2.30e-16
# 2   cg27025247_4:4597411:C_G cg27025247 SMG6;SMG6;SRR   4:4597411:C_G      C   trans_d  rs4689895           116   rs62289944    STX18-AS1     0.529234     1.58e-17
# 3 cg06238316_20:45113281:C_T cg06238316        ZNF714 20:45113281:C_T      C   trans_d   rs678628           536     rs467245       ZNF840    -0.504254     1.97e-14
# 4 cg06238316_20:45113742:A_G cg06238316        ZNF714 20:45113742:A_G      A   trans_d   rs652870           536     rs467245       ZNF840    -0.504254     1.97e-14
# 5 cg06238316_20:45114217:A_G cg06238316        ZNF714 20:45114217:A_G      A   trans_d   rs455900           536     rs467245       ZNF840    -0.504254     1.97e-14
# 6 cg06238316_20:45115610:A_T cg06238316        ZNF714 20:45115610:A_T      A   trans_d   rs467245           536     rs467245       ZNF840    -0.505724     1.75e-14
# meta_coef_cp meta_pval_cp log2r_mp_cp     coef_m       se_m       pval_m      coef_c       se_c     pval_c   n
# 1           NA           NA          NA  0.5401069 0.08945425 3.522508e-09  0.15451153 0.09283991 0.09682628 427
# 2      0.46636     1.93e-14  -0.1824617  0.5232701 0.08892819 8.362472e-09  0.16920891 0.09238271 0.06774055 427
# 3           NA           NA          NA -0.5466667 0.09729471 3.574071e-08 -0.02130006 0.10500872 0.83936075 427
# 4           NA           NA          NA -0.5463498 0.09729339 3.635647e-08 -0.02144073 0.10501503 0.83832409 427
# 5           NA           NA          NA -0.5463498 0.09729339 3.635647e-08 -0.02144073 0.10501503 0.83832409 427
# 6           NA           NA          NA -0.5463052 0.09734266 3.700598e-08 -0.02182332 0.10515359 0.83569387 427

#==============================================================================#----
# SAVE                                                                         #----
#==============================================================================#----
write_xlsx(list(A_classification     = table_a,
                B_true_maternal      = table_b,
                C_list_true_maternal = table_c),
           file.path(dir_out, "summary_tables_true_maternal_mqtls.xlsx"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----