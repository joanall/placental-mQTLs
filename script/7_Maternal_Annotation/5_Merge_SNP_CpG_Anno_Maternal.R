#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Annotated database of the suggestive maternal mQTLs (P <= 5e-8
# in all mothers, m, or paired mothers, mp): one row per mQTL (66,735) with
#   1. mQTL features and meta-analysis statistics of m and mp (suffix _m, _mp;
#      NA where the mQTL is not in that meta-analysis)
#   2. SNP annotation (script 3), by SNP
#   3. CpG annotation (script 4), by CpG
#   4. New columns:
#      - locus_cpg: combination of maternal locus and CpG (snp_locus_cpg)
#      - snp_top: most significant SNP of each locus_cpg (smallest m P-value,
#        then smallest mp P-value, as in script 1); snp_is_top: TRUE for its row
# Positions and genes that appear in both the Step 6 tables and an annotation
# table are checked to be identical, and kept once.

# [INPUT]:
#   - results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{m,mp}.rds
#   - results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds   (33,913 SNPs)
#   - results/7_Maternal_Annotation/4_cpg_annot_maternal/cpg_annot_maternal_sug.rds

# [OUTPUT]: results/7_Maternal_Annotation/5_mqtl_annot_maternal/mqtl_annot_maternal_sug.rds
#   One row per suggestive maternal mQTL:
#   - Features: mqtl, snp, snp_chr, snp_pos, cpg, same_chr, mqtl_dist, mqtl_type
#   - Statistics (_m, _mp): ea, nea, eaf, coef, se, pval, i2, direction, pval_sug
#   - SNP annotation: uniqID, snp_rs, snp_locus, snp_ind, snp_r2, snp_lead,
#     snp_m_lead, snp_gene, snp_gene_pos, snp_gene_dist, snp_cadd, snp_rdb,
#     snp_m_chr_st, snp_c_chr_st, ano_type
#   - CpG annotation: cpg_chr, cpg_pos, cpg_gene, cpg_gene_group, cpg_island,
#     cpg_island_grp, cpg_chr_state, cpg_pmd, cpg_gdmr, cpg_in_m, cpg_in_mp
#   - New: 
#     locus_cpg: one maternal locus acting on one CpG (several SNPs in LD) 
#     snp_top: SNP with the smallest m P-value, then smallest mp P-value 
#     snp_is_top

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_out <- "results/7_Maternal_Annotation/5_mqtl_annot_maternal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
mqtl_m        <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_m.rds")
mqtl_mp       <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")
snp_annot_mat <- readRDS("results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds")  # 33,913 SNPs
cpg_annot_mat <- readRDS("results/7_Maternal_Annotation/4_cpg_annot_maternal/cpg_annot_maternal_sug.rds") # 1390 CpGs

#==============================================================================#----
# 1. One row per suggestive maternal mQTL, with m and mp statistics            #----
#==============================================================================#----
# 1.1 Suggestive maternal mQTLs (same set as script 1)
mat_ids <- union(mqtl_m$mqtl[mqtl_m$pval_sug], mqtl_mp$mqtl[mqtl_mp$pval_sug])
length(mat_ids)                                    # 66,735

# 1.2 Features: the same for an mQTL in every meta-analysis, taken once
feat_cols <- c("mqtl", "snp", "snp_chr", "snp_pos", "cpg", "cpg_chr", "cpg_pos",
               "cpg_gene", "same_chr", "mqtl_dist", "mqtl_type")
features <- rbind(mqtl_m[, feat_cols], mqtl_mp[, feat_cols])
features <- features[!duplicated(features$mqtl), ]
features <- features[features$mqtl %in% mat_ids, ]
stopifnot(nrow(features) == length(mat_ids))

# 1.3 Statistics per meta-analysis, suffix _m and _mp
stat_cols <- c("mqtl", "ea", "nea", "eaf", "coef", "se", "pval", "i2", "direction", "pval_sug")
stats_m  <- mqtl_m[mqtl_m$mqtl   %in% mat_ids, stat_cols]
stats_mp <- mqtl_mp[mqtl_mp$mqtl %in% mat_ids, stat_cols]
colnames(stats_m)[-1]  <- paste0(colnames(stats_m)[-1],  "_m")
colnames(stats_mp)[-1] <- paste0(colnames(stats_mp)[-1], "_mp")

mqtl_annot <- merge(features, stats_m,  by = "mqtl", all.x = TRUE)
mqtl_annot <- merge(mqtl_annot, stats_mp, by = "mqtl", all.x = TRUE)
stopifnot(nrow(mqtl_annot) == length(mat_ids))

table(m = !is.na(mqtl_annot$pval_m), mp = !is.na(mqtl_annot$pval_mp))   # in which meta-analyses
#            mp
# m       FALSE  TRUE
# FALSE     0  1928
# TRUE   6769 58038

# Check: same effect allele in m and mp
sum(mqtl_annot$ea_m != mqtl_annot$ea_mp, na.rm = TRUE)   # expected 0
stopifnot(all(mqtl_annot$ea_m == mqtl_annot$ea_mp, na.rm = TRUE))

#==============================================================================#----
# 2. SNP annotation (script 3), by SNP                                         #----
#==============================================================================#----
stopifnot(all(mqtl_annot$snp %in% snp_annot_mat$snp))    # every SNP annotated

# Check: SNP chromosome and position agree, then keep the Step 6 ones
chk <- merge(mqtl_annot[!duplicated(mqtl_annot$snp), c("snp", "snp_chr", "snp_pos")],
             snp_annot_mat[, c("snp", "snp_chr", "snp_pos")], by = "snp")
stopifnot(all(as.character(chk$snp_chr.x) == as.character(chk$snp_chr.y)),
          all(chk$snp_pos.x == chk$snp_pos.y))

snp_cols <- setdiff(colnames(snp_annot_mat), c("snp_chr", "snp_pos"))
mqtl_annot <- merge(mqtl_annot, snp_annot_mat[, snp_cols], by = "snp", all.x = TRUE)
stopifnot(nrow(mqtl_annot) == length(mat_ids), !anyNA(mqtl_annot$snp_locus))
table(mqtl_annot$ano_type)
# fuma manual 
# 65040   1695 

#==============================================================================#----
# 3. CpG annotation (script 4), by CpG                                         #----
#==============================================================================#----
stopifnot(all(mqtl_annot$cpg %in% cpg_annot_mat$cpg))    # every CpG annotated

# Check: CpG chromosome and position agree; compare genes (Step 6 vs EPIC deduplicated)
chk <- merge(mqtl_annot[!duplicated(mqtl_annot$cpg), c("cpg", "cpg_chr", "cpg_pos", "cpg_gene")],
             cpg_annot_mat[, c("cpg", "cpg_chr", "cpg_pos", "cpg_gene")], by = "cpg")
stopifnot(all(as.character(chk$cpg_chr.x) == as.character(chk$cpg_chr.y)),
          all(chk$cpg_pos.x == chk$cpg_pos.y))
gene_x <- sapply(strsplit(chk$cpg_gene.x, ";"), function(v) paste(unique(v[v != ""]), collapse = ";"))
gene_x[is.na(chk$cpg_gene.x)] <- ""
sum(gene_x != chk$cpg_gene.y)                      # expected 0: same genes once deduplicated
head(chk[gene_x != chk$cpg_gene.y, ])

# Keep the CpG annotation versions (deduplicated genes)
mqtl_annot <- mqtl_annot[, setdiff(colnames(mqtl_annot), c("cpg_chr", "cpg_pos", "cpg_gene"))]
mqtl_annot <- merge(mqtl_annot, cpg_annot_mat, by = "cpg", all.x = TRUE)
stopifnot(nrow(mqtl_annot) == length(mat_ids), !anyNA(mqtl_annot$cpg_pos))

#==============================================================================#----
# 4. locus_cpg and top SNP                                                     #----
#==============================================================================#----
# locus_cpg: one maternal locus acting on one CpG (several SNPs in LD)
mqtl_annot$locus_cpg <- paste(mqtl_annot$snp_locus, mqtl_annot$cpg, sep = "_")

# snp_top: SNP with the smallest m P-value, then smallest mp P-value (as script 1)
mqtl_annot <- mqtl_annot[order(mqtl_annot$locus_cpg, mqtl_annot$pval_m, mqtl_annot$pval_mp), ]
is_first <- !duplicated(mqtl_annot$locus_cpg)
mqtl_annot$snp_top    <- mqtl_annot$snp[is_first][match(mqtl_annot$locus_cpg, mqtl_annot$locus_cpg[is_first])]
mqtl_annot$snp_is_top <- mqtl_annot$snp == mqtl_annot$snp_top

stopifnot(sum(mqtl_annot$snp_is_top) == length(unique(mqtl_annot$locus_cpg)))
length(unique(mqtl_annot$locus_cpg))               # 1564 locus-CpG pairs
summary(as.numeric(table(mqtl_annot$locus_cpg)))   # SNPs per locus-CpG pair

#==============================================================================#----
# 5. Summary and save                                                          #----
#==============================================================================#----
c(n_mqtl      = nrow(mqtl_annot),
  n_snp       = length(unique(mqtl_annot$snp)),
  n_cpg       = length(unique(mqtl_annot$cpg)),
  n_locus     = length(unique(mqtl_annot$snp_locus)),
  n_lead      = length(unique(na.omit(mqtl_annot$snp_lead))),
  n_locus_cpg = length(unique(mqtl_annot$locus_cpg)))
# n_mqtl       n_snp       n_cpg 
# 66735       33913        1390 
# n_locus      n_lead n_locus_cpg 
# 622         899        1564 

table(mqtl_annot$mqtl_type)
# cis_long  trans_d  trans_s 
# 22540    32826    11369 

# Column order: features, statistics, SNP annotation, CpG annotation, new columns
first_cols <- c("mqtl", "snp", "snp_chr", "snp_pos", "cpg", "cpg_chr", "cpg_pos",
                "same_chr", "mqtl_dist", "mqtl_type")
new_cols   <- c("locus_cpg", "snp_top", "snp_is_top")
mqtl_annot <- mqtl_annot[, c(first_cols, setdiff(colnames(mqtl_annot), c(first_cols, new_cols)), new_cols)]
rownames(mqtl_annot) <- NULL

saveRDS(mqtl_annot, file.path(dir_out, "mqtl_annot_maternal_sug.rds"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----