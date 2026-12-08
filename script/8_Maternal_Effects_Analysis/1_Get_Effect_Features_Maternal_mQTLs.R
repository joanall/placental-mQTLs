#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Adds variables comparing maternal and fetal effects to the
# annotated suggestive maternal mQTLs (Step 7a), one row per mQTL. These are
# used to select candidate maternal mQTLs (SEL_test, SEL_fin), which are then
# tested with mutually adjusted models.
#   - Rows: suggestive maternal mQTLs (P <= 5e-8 in m or mp), annotated in
#     Step 7a: m and mp statistics, maternal SNP annotation, CpG annotation
#   - cp statistics: from Step 6 (all cp results, also where cp is not
#     suggestive), needed for log2R, the Q test and the adjusted effects
#   - Fetal SNP annotation: from Step 7b, by SNP, suffix _fet
# mQTLs suggestive only in children are not included: they cannot be candidates.

# [INPUT]:
#   - results/7_Maternal_Annotation/5_mqtl_annot_maternal/mqtl_annot_maternal_sug.rds (66,735 mQTLs)
#   - results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds (all cp mQTLs)
#   - results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds (482,895 mQTLs)

# [OUTPUT]: results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds
#
# Columns already in the data (Step 7a):
# - Features: mqtl, snp, snp_chr, snp_pos, cpg, cpg_chr, cpg_pos, same_chr,
#     mqtl_dist, mqtl_type
# - Statistics (_m, _mp): ea, nea, eaf, coef, se, pval, i2, direction, pval_sug
#     (NA if the mQTL is not in that meta-analysis)
# - Maternal SNP annotation, suffix _mat: uniqID, snp_rs, snp_locus, snp_ind,
#     snp_r2, snp_lead, snp_m_lead, snp_gene, snp_gene_pos, snp_gene_dist,
#     snp_cadd, snp_rdb, snp_m_chr_st, snp_c_chr_st, ano_type, locus_cpg,
#     snp_top, snp_is_top
# - CpG annotation: cpg_gene, cpg_gene_group, cpg_island, cpg_island_grp,
#     cpg_chr_state, cpg_pmd, cpg_gdmr, cpg_in_m, cpg_in_mp
#
# Added here:
# - cp statistics (_cp): ea, nea, eaf, coef, se, pval, i2, direction (Step 6)
# - Fetal SNP annotation, suffix _fet: snp_rs, snp_locus, snp_ind, snp_lead,
#     snp_m_lead, snp_gene, snp_gene_pos, ano_type (NA if the SNP is not
#     suggestive in cp)
# - pval_sig_{m,mp,cp}: bn (P <= 1.2e-14), sug (P <= 5e-8), na (P > 5e-8 or not in the meta-analysis)
# - sig_m_cp, sig_mp_cp: combination of the categories in mothers and children,
#     e.g. bn_na (Bonferroni in mothers, not suggestive in children)
# - log2r_mp_cp: log2(|coef_cp| / |coef_mp|); < 0 means larger effect in mothers
# - log2r_cat_mp_cp: mp (log2R < -0.5), mp_cp (-0.5 to 0.5), cp (> 0.5)
# - q_stat_mp_cp, q_pval_mp_cp: heterogeneity coef_cp vs coef_mp (chi-square, 1 df)
# - q_sig_mp_cp: mp (q_pval < 0.1 and log2R < 0), cp (q_pval < 0.1 and log2R > 0)
# - coef_mp_adj, se_mp_adj, pval_mp_adj: maternal effect adjusted for the
#     estimated fetal effect (mother-child genotype correlation of 0.5)
# - coef_cp_adj, se_cp_adj, pval_cp_adj: fetal effect adjusted for the
#     estimated maternal effect
# - pval_sig_mp_adj, pval_sig_cp_adj: TRUE if adjusted P < 1e-5
# - SEL_test: trans mQTL, suggestive in m or mp, and not suggestive in cp or
#     log2R < 0 (expected N = 1,575)
# - SEL_fin: trans mQTL, Bonferroni in mp, and not suggestive in cp or
#     log2R < 0 (expected N = 775)
# Note: in snp_m_lead, "m" means multiple lead SNPs, not m = all mothers.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
# Thresholds
p_sug     <- 5e-8      # suggestive
p_bn      <- 1.2e-14   # Bonferroni
log2r_cut <- 0.5       # log2R categories
q_cut     <- 0.1       # Q-test
p_adj_cut <- 1e-5      # adjusted P (summary tables use 1e-5)

dir_out <- "results/8_Maternal_mQTLs"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
mqtl_mat <- readRDS("results/7_Maternal_Annotation/5_mqtl_annot_maternal/mqtl_annot_maternal_sug.rds")  # 66,735 mQTLs
mqtl_cp  <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")                         # 4,832,495 mQTLs (all cp)
mqtl_fet <- readRDS("results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds")        # 482,895 mQTLs

#==============================================================================#----
# 1. Maternal mQTLs: maternal SNP annotation with suffix _mat                  #----
#==============================================================================#----
# SNP annotation columns of Step 7a get _mat, so they stay apart from the fetal ones
snp_anno_cols <- c("uniqID", "snp_rs", "snp_locus", "snp_ind", "snp_r2", "snp_lead",
                   "snp_m_lead", "snp_gene", "snp_gene_pos", "snp_gene_dist", "snp_cadd",
                   "snp_rdb", "snp_m_chr_st", "snp_c_chr_st", "ano_type",
                   "locus_cpg", "snp_top", "snp_is_top")
df <- mqtl_mat
stopifnot(all(snp_anno_cols %in% colnames(df)))
colnames(df)[colnames(df) %in% snp_anno_cols] <- paste0(colnames(df)[colnames(df) %in% snp_anno_cols], "_mat")
stopifnot(!anyDuplicated(df$mqtl))
nrow(df)                                           # 66,735

#==============================================================================#----
# 2. cp statistics (Step 6, all cp results)                                    #----
#==============================================================================#----
stat_cols <- c("mqtl", "ea", "nea", "eaf", "coef", "se", "pval", "i2", "direction")
stats_cp  <- mqtl_cp[mqtl_cp$mqtl %in% df$mqtl, stat_cols]
colnames(stats_cp)[-1] <- paste0(colnames(stats_cp)[-1], "_cp")

df <- merge(df, stats_cp, by = "mqtl", all.x = TRUE)
stopifnot(nrow(df) == nrow(mqtl_mat))
table(in_cp = !is.na(df$pval_cp))                  # maternal mQTLs with / without cp results
rm(mqtl_cp)                                        # large object, not needed further

# Check: same effect allele in every meta-analysis where the mQTL is present
stopifnot(all(df$ea_m  == df$ea_mp, na.rm = TRUE),
          all(df$ea_m  == df$ea_cp, na.rm = TRUE),
          all(df$ea_mp == df$ea_cp, na.rm = TRUE))

#==============================================================================#----
# 3. Fetal SNP annotation (Step 7b), by SNP, suffix _fet                       #----
#==============================================================================#----
# Kept apart from the maternal annotation: loci and lead SNPs come from
# different FUMA runs
fet_cols  <- c("snp", "snp_rs", "snp_locus", "snp_ind", "snp_lead", "snp_m_lead",
               "snp_gene", "snp_gene_pos", "ano_type")
annot_fet <- mqtl_fet[!duplicated(mqtl_fet$snp), fet_cols]
colnames(annot_fet)[-1] <- paste0(colnames(annot_fet)[-1], "_fet")

df <- merge(df, annot_fet, by = "snp", all.x = TRUE)
stopifnot(nrow(df) == nrow(mqtl_mat))
rm(mqtl_fet)

# Checks: every maternal mQTL has maternal annotation, and every mQTL
# suggestive in cp has fetal annotation (Step 7 used these SNP sets)
stopifnot(!anyNA(df$snp_locus_mat),
          !anyNA(df$snp_locus_fet[!is.na(df$pval_cp) & df$pval_cp <= p_sug]))
table(fet_annot = !is.na(df$snp_locus_fet))        # SNPs also suggestive in cp

#==============================================================================#----
# SIGNIFICANCE CATEGORIES: pval_sig_*, sig_m_cp, sig_mp_cp                     #----
#==============================================================================#----
# 6. bn / sug / na per meta-analysis
df$pval_sig_m  <- ifelse(is.na(df$pval_m)  | df$pval_m  > p_sug, "na", ifelse(df$pval_m  <= p_bn, "bn", "sug"))
df$pval_sig_mp <- ifelse(is.na(df$pval_mp) | df$pval_mp > p_sug, "na", ifelse(df$pval_mp <= p_bn, "bn", "sug"))
df$pval_sig_cp <- ifelse(is.na(df$pval_cp) | df$pval_cp > p_sug, "na", ifelse(df$pval_cp <= p_bn, "bn", "sug"))

# 7. Combined categories, mothers and children
df$sig_m_cp  <- paste(df$pval_sig_m,  df$pval_sig_cp, sep = "_")
df$sig_mp_cp <- paste(df$pval_sig_mp, df$pval_sig_cp, sep = "_")
table(df$sig_m_cp,  useNA = "ifany")
table(df$sig_mp_cp, useNA = "ifany")


#==============================================================================#----
# LOG2 RATIO: log2r_mp_cp, log2r_cat_mp_cp                                     #----
#==============================================================================#----
# 8. log2(|coef_cp| / |coef_mp|): < 0 means a larger effect in mothers
df$log2r_mp_cp <- log2(abs(df$coef_cp) / abs(df$coef_mp))

df$log2r_cat_mp_cp <- NA
df$log2r_cat_mp_cp[df$log2r_mp_cp < -log2r_cut] <- "mp"
df$log2r_cat_mp_cp[df$log2r_mp_cp >= -log2r_cut & df$log2r_mp_cp <= log2r_cut] <- "mp_cp"
df$log2r_cat_mp_cp[df$log2r_mp_cp >  log2r_cut] <- "cp"
table(df$log2r_cat_mp_cp, useNA = "ifany")

#==============================================================================#----
# HETEROGENEITY mp vs cp: q_stat_mp_cp, q_pval_mp_cp, q_sig_mp_cp              #----
#==============================================================================#----
# 9. Q-test comparing coef_cp and coef_mp
df$q_stat_mp_cp <- (df$coef_cp - df$coef_mp)^2 / (df$se_cp^2 + df$se_mp^2)
df$q_pval_mp_cp <- pchisq(df$q_stat_mp_cp, df = 1, lower.tail = FALSE)

df$q_sig_mp_cp <- NA
df$q_sig_mp_cp[df$q_pval_mp_cp < q_cut & df$log2r_mp_cp < 0] <- "mp"
df$q_sig_mp_cp[df$q_pval_mp_cp < q_cut & df$log2r_mp_cp > 0] <- "cp"
table(df$q_sig_mp_cp, useNA = "ifany")

#==============================================================================#----
# ADJUSTED EFFECTS: *_mp_adj, *_cp_adj                                         #----
#==============================================================================#----
# 10. Maternal effect adjusted for the estimated fetal effect, and vice versa,
#     assuming a mother-child genotype correlation of 0.5
df$coef_mp_adj <- (df$coef_mp - 0.5 * df$coef_cp) / (1 - 0.5^2)
df$se_mp_adj   <- sqrt(df$se_mp^2 + 0.25 * df$se_cp^2) / 0.75
df$pval_mp_adj <- 2 * pnorm(-abs(df$coef_mp_adj / df$se_mp_adj))

df$coef_cp_adj <- (df$coef_cp - 0.5 * df$coef_mp) / (1 - 0.5^2)
df$se_cp_adj   <- sqrt(df$se_cp^2 + 0.25 * df$se_mp^2) / 0.75
df$pval_cp_adj <- 2 * pnorm(-abs(df$coef_cp_adj / df$se_cp_adj))

df$pval_sig_mp_adj <- df$pval_mp_adj < p_adj_cut
df$pval_sig_cp_adj <- df$pval_cp_adj < p_adj_cut

#==============================================================================#----
# CANDIDATE MATERNAL mQTLs: SEL_test, SEL_fin                                  #----
#==============================================================================#----
# 11. Trans mQTLs only (cis_long excluded)
is_trans       <- df$mqtl_type != "cis_long"
cp_not_sug     <- df$pval_sig_cp == "na"
mat_larger     <- !is.na(df$log2r_mp_cp) & df$log2r_mp_cp < 0

# SEL_test: suggestive in m or mp, and not suggestive in cp or larger maternal effect
df$SEL_test <- is_trans & (df$pval_sig_m != "na" | df$pval_sig_mp != "na") & (cp_not_sug | mat_larger)

# SEL_fin: Bonferroni in mp, and not suggestive in cp or larger maternal effect
df$SEL_fin  <- is_trans & df$pval_sig_mp == "bn" & (cp_not_sug | mat_larger)

# Check against the counts from Mariona's selection
# c(SEL_test = sum(df$SEL_test), expected = 1575)
# c(n_cpg = length(unique(df$cpg[df$SEL_test])), expected = 139)
# c(SEL_fin  = sum(df$SEL_fin),  expected = 775)
# c(n_cpg = length(unique(df$cpg[df$SEL_fin])),  expected = 27)

#==============================================================================#----
# SAVE                                                                         #----
#==============================================================================#----
saveRDS(df, file.path(dir_out, "mqtl_meta_effect_features.rds"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----


