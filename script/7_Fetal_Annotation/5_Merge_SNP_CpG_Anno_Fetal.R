#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Annotated database of the suggestive fetal mQTLs (paired
# children meta-analysis, cp, P <= 5e-8): one row per mQTL (482,895) with
#   1. mQTL features and cp meta-analysis statistics (suffix _cp)
#   2. SNP annotation (script 3), by SNP
#   3. CpG annotation (script 4), by CpG
#   4. New columns:
#      - locus_cpg: combination of fetal locus and CpG (snp_locus_cpg)
#      - snp_top: most significant SNP of each locus_cpg (smallest P, ties at
#        P = 0 broken by |z|, as in script 1); snp_is_top: TRUE for its row
# Positions and genes that appear in both the Step 6 table and an annotation
# table are checked to be identical, and kept once.
# Same structure as 5_Merge_SNP_CpG_Anno_Maternal.R.

# [INPUT]:
#   - results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds
#   - results/7_Fetal_Annotation/3_snp_annot_fetal/snp_annot_fetal_sug.rds   (159,047 SNPs)
#   - results/7_Fetal_Annotation/4_cpg_annot_fetal/cpg_annot_fetal_sug.rds

# [OUTPUT]: results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds
#   One row per suggestive fetal mQTL:
#   - Features: mqtl, snp, snp_chr, snp_pos, cpg, same_chr, mqtl_dist, mqtl_type
#   - Statistics (_cp): ea, nea, eaf, coef, se, pval, i2, direction, pval_sug, pval_bn
#   - SNP annotation: uniqID, snp_rs, snp_locus, snp_ind, snp_r2, snp_lead,
#     snp_m_lead, snp_gene, snp_gene_pos, snp_gene_dist, snp_cadd, snp_rdb,
#     snp_m_chr_st, snp_c_chr_st, ano_type
#   - CpG annotation: cpg_chr, cpg_pos, cpg_gene, cpg_gene_group, cpg_island,
#     cpg_island_grp, cpg_chr_state, cpg_pmd, cpg_gdmr, cpg_in_bn
#   - New: locus_cpg, snp_top, snp_is_top

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_out <- "results/7_Fetal_Annotation/5_mqtl_annot_fetal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
mqtl_cp       <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds") # 483495 mQLTs
snp_annot_fet <- readRDS("results/7_Fetal_Annotation/3_snp_annot_fetal/snp_annot_fetal_sug.rds")  # 159,047 SNPs
cpg_annot_fet <- readRDS("results/7_Fetal_Annotation/4_cpg_annot_fetal/cpg_annot_fetal_sug.rds") # 7476 CpGs

#==============================================================================#----
# 1. One row per suggestive fetal mQTL, with cp statistics                     #----
#==============================================================================#----
feat_cols <- c("mqtl", "snp", "snp_chr", "snp_pos", "cpg", "cpg_chr", "cpg_pos",
               "cpg_gene", "same_chr", "mqtl_dist", "mqtl_type")
stat_cols <- c("ea", "nea", "eaf", "coef", "se", "pval", "i2", "direction", "pval_sug", "pval_bn")

mqtl_annot <- mqtl_cp[mqtl_cp$pval_sug, c(feat_cols, stat_cols)]
colnames(mqtl_annot)[colnames(mqtl_annot) %in% stat_cols] <-
  paste0(colnames(mqtl_annot)[colnames(mqtl_annot) %in% stat_cols], "_cp")
nrow(mqtl_annot)                                   # 482,895
stopifnot(!anyDuplicated(mqtl_annot$mqtl))
table(mqtl_annot$mqtl_type)
# cis_long  trans_d  trans_s 
# 237929   176597    68369 

#==============================================================================#----
# 2. SNP annotation (script 3), by SNP                                         #----
#==============================================================================#----
stopifnot(all(mqtl_annot$snp %in% snp_annot_fet$snp))    # every SNP annotated

# Check: SNP chromosome and position agree, then keep the Step 6 ones
chk <- merge(mqtl_annot[!duplicated(mqtl_annot$snp), c("snp", "snp_chr", "snp_pos")],
             snp_annot_fet[, c("snp", "snp_chr", "snp_pos")], by = "snp")
stopifnot(all(as.character(chk$snp_chr.x) == as.character(chk$snp_chr.y)),
          all(chk$snp_pos.x == chk$snp_pos.y))

snp_cols <- setdiff(colnames(snp_annot_fet), c("snp_chr", "snp_pos"))
n_mqtl <- nrow(mqtl_annot)
mqtl_annot <- merge(mqtl_annot, snp_annot_fet[, snp_cols], by = "snp", all.x = TRUE)
stopifnot(nrow(mqtl_annot) == n_mqtl, !anyNA(mqtl_annot$snp_locus))
table(mqtl_annot$ano_type)
# fuma manual 
# 470542  12353 

#==============================================================================#----
# 3. CpG annotation (script 4), by CpG                                         #----
#==============================================================================#----
stopifnot(all(mqtl_annot$cpg %in% cpg_annot_fet$cpg))    # every CpG annotated

# Check: CpG chromosome and position agree; compare genes (Step 6 vs EPIC deduplicated)
chk <- merge(mqtl_annot[!duplicated(mqtl_annot$cpg), c("cpg", "cpg_chr", "cpg_pos", "cpg_gene")],
             cpg_annot_fet[, c("cpg", "cpg_chr", "cpg_pos", "cpg_gene")], by = "cpg")
stopifnot(all(as.character(chk$cpg_chr.x) == as.character(chk$cpg_chr.y)),
          all(chk$cpg_pos.x == chk$cpg_pos.y))
gene_x <- sapply(strsplit(chk$cpg_gene.x, ";"), function(v) paste(unique(v[v != ""]), collapse = ";"))
gene_x[is.na(chk$cpg_gene.x)] <- ""
sum(gene_x != chk$cpg_gene.y)                      # expected 0 (maternal: 0)

# Keep the CpG annotation versions (deduplicated genes)
mqtl_annot <- mqtl_annot[, setdiff(colnames(mqtl_annot), c("cpg_chr", "cpg_pos", "cpg_gene"))]
mqtl_annot <- merge(mqtl_annot, cpg_annot_fet, by = "cpg", all.x = TRUE)
stopifnot(nrow(mqtl_annot) == n_mqtl, !anyNA(mqtl_annot$cpg_pos))

#==============================================================================#----
# 4. locus_cpg and top SNP                                                     #----
#==============================================================================#----
# locus_cpg: one fetal locus acting on one CpG (several SNPs in LD)
mqtl_annot$locus_cpg <- paste(mqtl_annot$snp_locus, mqtl_annot$cpg, sep = "_")

# snp_top: smallest P; ties (409 SNPs with P = 0) broken by |z|, as script 1
mqtl_annot <- mqtl_annot[order(mqtl_annot$locus_cpg, mqtl_annot$pval_cp,
                               -abs(mqtl_annot$coef_cp / mqtl_annot$se_cp)), ]
is_first <- !duplicated(mqtl_annot$locus_cpg)
mqtl_annot$snp_top    <- mqtl_annot$snp[is_first][match(mqtl_annot$locus_cpg, mqtl_annot$locus_cpg[is_first])]
mqtl_annot$snp_is_top <- mqtl_annot$snp == mqtl_annot$snp_top

stopifnot(sum(mqtl_annot$snp_is_top) == length(unique(mqtl_annot$locus_cpg)))
summary(as.numeric(table(mqtl_annot$locus_cpg)))   # SNPs per locus-CpG pair

#==============================================================================#----
# 5. Summary and save                                                          #----
#==============================================================================#----
summ <- function(d) c(n_mqtl      = nrow(d),
                      n_snp       = length(unique(d$snp)),
                      n_cpg       = length(unique(d$cpg)),
                      n_locus     = length(unique(d$snp_locus)),
                      n_lead      = length(unique(na.omit(d$snp_lead))),
                      n_locus_cpg = length(unique(d$locus_cpg)))
rbind(sug = summ(mqtl_annot), bn = summ(mqtl_annot[mqtl_annot$pval_bn_cp, ]))
# n_mqtl  n_snp n_cpg n_locus n_lead n_locus_cpg
# sug 482895 159047  7476    1322   3303        8801
# bn  372196 131334  5577    1131   2623        6586

table(mqtl_annot$mqtl_type, bn = mqtl_annot$pval_bn_cp)
#           bn
#           FALSE   TRUE
# cis_long  60659 177270
# trans_d   37460 139137
# trans_s   12580  55789


# Column order: features, statistics, SNP annotation, CpG annotation, new columns
first_cols <- c("mqtl", "snp", "snp_chr", "snp_pos", "cpg", "cpg_chr", "cpg_pos",
                "same_chr", "mqtl_dist", "mqtl_type")
new_cols   <- c("locus_cpg", "snp_top", "snp_is_top")
mqtl_annot <- mqtl_annot[, c(first_cols, setdiff(colnames(mqtl_annot), c(first_cols, new_cols)), new_cols)]
rownames(mqtl_annot) <- NULL

saveRDS(mqtl_annot, file.path(dir_out, "mqtl_annot_fetal_sug.rds"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----