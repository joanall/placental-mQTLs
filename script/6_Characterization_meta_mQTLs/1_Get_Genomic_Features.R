#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Characterises the meta-analysed mQTLs (present in both
# cohorts). GWAMA columns are renamed, SNP and CpG are extracted from the mQTL
# ID, SNPs on chromosome X are removed, CpGs are annotated with chromosome,
# position and gene (Illumina EPIC, hg19), and each SNP-CpG pair is classified
# by distance (trans_d, trans_s, cis_long). Suggestive (P <= 5e-8) and
# Bonferroni (P <= 1.2e-14) mQTLs are flagged.

# [INPUT]: meta mqtls for each subset 
# #   results/5_Meta_mQTLs/{mp,cp,m}/mqtl_meta_{mp,cp,m}.rds 

# [OUTPUT]: characterised mQTLs, one file per meta-analysis:
#   results/6_Charact_Meta_mQTLs/{mp,cp,m}/mqtl_meta_charact_{mp,cp,m}.rds
# Columns:
# From  GWAMA (renamed): mqtl, ea, nea, coef, pval, q_pval, q_stat, direction 
# New ones: rs_number, snp_chr, snp_pos, cpg, cpg_chr, cpg_pos, cpg_gene, same_chr, mqtl_dist, mqtl_type, 
# pval_sug, pval_bn

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(minfi)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

# EPIC annotation (hg19): load once 
epic_annot <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data 
meta_mp <- readRDS("results/5_Meta_mQTLs/mp/mqtl_meta_mp.rds") # 60,077 x 17

# 2. Remove unnecessary columns
meta_mp <- meta_mp[, !(colnames(meta_mp) %in% c("z", 
                                                "_-log10_p-value", 
                                                "beta_95L", 
                                                "beta_95U", 
                                                "n_samples", 
                                                "n_studies"))]

# 3. Rename cols
colnames(meta_mp)[which(colnames(meta_mp) == "rs_number")] <- "mqtl"
colnames(meta_mp)[which(colnames(meta_mp) == "reference_allele")] <- "ea"
colnames(meta_mp)[which(colnames(meta_mp) == "other_allele")] <- "nea"
colnames(meta_mp)[which(colnames(meta_mp) == "beta")] <- "coef"
colnames(meta_mp)[which(colnames(meta_mp) == "p-value")] <- "pval"
colnames(meta_mp)[which(colnames(meta_mp) == "q_p-value")] <- "q_pval"
colnames(meta_mp)[which(colnames(meta_mp) == "q_statistic")] <- "q_stat"
colnames(meta_mp)[which(colnames(meta_mp) == "effects")] <- "direction"

# 4. Get "cpg" and "snp" from "mqtl" (i.e."cg24108215_1:100002882:G_T")
# Split mqtl (i.e."cg24108215_1:100002882:G_T") based on "_" into 2 fragments (ie. "cg24108215" "1:100002882:G_T")
split_1 <- stringr::str_split_fixed(meta_mp$mqtl, "_", 2) 
meta_mp$cpg <- split_1[,1]
meta_mp$snp <- split_1[,2]

# 5. Get SNP chr and pos from snp (i.e "1:100002882:G_T")
# Split snp on ":" into 3 fragments (i.e. "1" "100002882" "G_T")
split_2 <- stringr::str_split_fixed(meta_mp$snp, ":", 3) 
meta_mp$snp_chr <- split_2[,1]
meta_mp$snp_pos <- split_2[,2]

# 6. Remove chromosome "X" from Snp_chr
meta_mp <- meta_mp[!(meta_mp$snp_chr %in% "X"), ] 

# 7. Get CPG - chr, pos and gene from Illumina EPIC hg19 annotation
# Rownames are Cpgs = iterate/look through rownames
meta_mp$cpg_chr <- epic_annot[meta_mp$cpg, "chr"]
meta_mp$cpg_chr <- sub("chr", "", meta_mp$cpg_chr) #(chr = chr20 - remove chr)
meta_mp$cpg_pos <- epic_annot[meta_mp$cpg, "pos"]
meta_mp$cpg_gene <- epic_annot[meta_mp$cpg, "UCSC_RefGene_Name"]

# 8. Flag TRUE/FALSE SNP-CpG in same chromosome - "same_chr"
meta_mp$same_chr <- as.numeric(meta_mp$snp_chr) == as.numeric(meta_mp$cpg_chr)

# 10. SNP-CpG distance (bp), only for pairs in the same chromosome
meta_mp$mqtl_dist <- ifelse(meta_mp$same_chr,
                            abs(as.numeric(meta_mp$cpg_pos) - as.numeric(meta_mp$snp_pos)),
                            NA)

# 11. Classify SNP-CpG pair based on distance 
# - trans_d (trans in different chromosomes); 
# - trans_s (trans in the same chromosome >2 Mb)
# - cis_long: same chromosome, 0.5-2 Mb apart (pairs < 0.5 Mb were removed in TensorQTL)
meta_mp$mqtl_type <- NA
meta_mp$mqtl_type[!meta_mp$same_chr] <- "trans_d"
meta_mp$mqtl_type[meta_mp$same_chr & meta_mp$mqtl_dist >  2e6] <- "trans_s"
meta_mp$mqtl_type[meta_mp$same_chr & meta_mp$mqtl_dist <= 2e6] <- "cis_long"

# 8. Flag suggestive mQTLs, pval_sug = TRUE if pval <= 5e-08
meta_mp$pval_sug <- meta_mp$pval <= 5e-8

# 9. Flag bonferroni mQLTs, pval_bn = TRUE if pval <= 1.2e-14
meta_mp$pval_bn <- meta_mp$pval <= 1.2e-14

# 10. Reorder columns for final output and save
col_order <- c( "mqtl", "snp", "snp_chr", "snp_pos", "cpg","cpg_chr", "cpg_pos", 
"cpg_gene", "same_chr", "mqtl_dist", "mqtl_type", "ea", "nea", "eaf", "coef", "se", 
"pval", "pval_sug", "pval_bn", "q_stat", "q_pval", "i2","direction") 

meta_mp <- meta_mp[, col_order]

# 11. Save 
dir.create("results/6_Charact_Meta_mQTLs/mp", recursive = TRUE, showWarnings = FALSE)
saveRDS(meta_mp, "results/6_Charact_Meta_mQTLs/mp/mqtl_meta_charact_mp.rds")



#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----

# 1. Load data 
meta_cp <- readRDS("results/5_Meta_mQTLs/cp/mqtl_meta_cp.rds") 

# 2. Remove unnecessary columns
meta_cp <- meta_cp[, !(colnames(meta_cp) %in% c("z", 
                                                "_-log10_p-value", 
                                                "beta_95L", 
                                                "beta_95U", 
                                                "n_samples", 
                                                "n_studies"))]

# 3. Rename cols
colnames(meta_cp)[which(colnames(meta_cp) == "rs_number")] <- "mqtl"
colnames(meta_cp)[which(colnames(meta_cp) == "reference_allele")] <- "ea"
colnames(meta_cp)[which(colnames(meta_cp) == "other_allele")] <- "nea"
colnames(meta_cp)[which(colnames(meta_cp) == "beta")] <- "coef"
colnames(meta_cp)[which(colnames(meta_cp) == "p-value")] <- "pval"
colnames(meta_cp)[which(colnames(meta_cp) == "q_p-value")] <- "q_pval"
colnames(meta_cp)[which(colnames(meta_cp) == "q_statistic")] <- "q_stat"
colnames(meta_cp)[which(colnames(meta_cp) == "effects")] <- "direction"

# 4. Get "cpg" and "snp" from "mqtl" (i.e."cg24108215_1:100002882:G_T")
# Split mqtl (i.e."cg24108215_1:100002882:G_T") based on "_" into 2 fragments (ie. "cg24108215" "1:100002882:G_T")
split_1 <- stringr::str_split_fixed(meta_cp$mqtl, "_", 2) 
meta_cp$cpg <- split_1[,1]
meta_cp$snp <- split_1[,2]

# 5. Get SNP chr and pos from snp (i.e "1:100002882:G_T")
# Split snp on ":" into 3 fragments (i.e. "1" "100002882" "G_T")
split_2 <- stringr::str_split_fixed(meta_cp$snp, ":", 3) 
meta_cp$snp_chr <- split_2[,1]
meta_cp$snp_pos <- split_2[,2]

# 6. Remove chromosome "X" from Snp_chr
meta_cp <- meta_cp[!(meta_cp$snp_chr %in% "X"), ] 

# 7. Get CPG - chr, pos and gene from Illumina EPIC hg19 annotation
# Rownames are Cpgs = iterate/look through rownames
meta_cp$cpg_chr <- epic_annot[meta_cp$cpg, "chr"]
meta_cp$cpg_chr <- sub("chr", "", meta_cp$cpg_chr) #(chr = chr20 - remove chr)
meta_cp$cpg_pos <- epic_annot[meta_cp$cpg, "pos"]
meta_cp$cpg_gene <- epic_annot[meta_cp$cpg, "UCSC_RefGene_Name"]

# 8. Flag TRUE/FALSE SNP-CpG in same chromosome - "same_chr"
meta_cp$same_chr <- as.numeric(meta_cp$snp_chr) == as.numeric(meta_cp$cpg_chr)

# 10. SNP-CpG distance (bp), only for pairs in the same chromosome
meta_cp$mqtl_dist <- ifelse(meta_cp$same_chr,
                            abs(as.numeric(meta_cp$cpg_pos) - as.numeric(meta_cp$snp_pos)),
                            NA)

# 11. Classify SNP-CpG pair based on distance 
# - trans_d (trans in different chromosomes); 
# - trans_s (trans in the same chromosome >2 Mb)
# - cis_long: same chromosome, 0.5-2 Mb apart (pairs < 0.5 Mb were removed in TensorQTL)
meta_cp$mqtl_type <- NA
meta_cp$mqtl_type[!meta_cp$same_chr] <- "trans_d"
meta_cp$mqtl_type[meta_cp$same_chr & meta_cp$mqtl_dist >  2e6] <- "trans_s"
meta_cp$mqtl_type[meta_cp$same_chr & meta_cp$mqtl_dist <= 2e6] <- "cis_long"

# 8. Flag suggestive mQTLs, pval_sug = TRUE if pval <= 5e-08
meta_cp$pval_sug <- meta_cp$pval <= 5e-8

# 9. Flag bonferroni mQLTs, pval_bn = TRUE if pval <= 1.2e-14
meta_cp$pval_bn <- meta_cp$pval <= 1.2e-14

# 10. Reorder columns for final output and save
col_order <- c( "mqtl", "snp", "snp_chr", "snp_pos", "cpg","cpg_chr", "cpg_pos", 
                "cpg_gene", "same_chr", "mqtl_dist", "mqtl_type", "ea", "nea", "eaf", "coef", "se", 
                "pval", "pval_sug", "pval_bn", "q_stat", "q_pval", "i2","direction") 

meta_cp <- meta_cp[, col_order]

# 11. Save 
dir.create("results/6_Charact_Meta_mQTLs/cp", recursive = TRUE, showWarnings = FALSE)
saveRDS(meta_cp, "results/6_Charact_Meta_mQTLs/cp/mqtl_meta_charact_cp.rds")


#==============================================================================#----
# All mothers (m)                                                              #----
#==============================================================================#----

# 1. Load data 
meta_m <- readRDS("results/5_Meta_mQTLs/m/mqtl_meta_m.rds") 

# 2. Remove unnecessary columns
meta_m <- meta_m[, !(colnames(meta_m) %in% c("z", 
                                                "_-log10_p-value", 
                                                "beta_95L", 
                                                "beta_95U", 
                                                "n_samples", 
                                                "n_studies"))]

# 3. Rename cols
colnames(meta_m)[which(colnames(meta_m) == "rs_number")] <- "mqtl"
colnames(meta_m)[which(colnames(meta_m) == "reference_allele")] <- "ea"
colnames(meta_m)[which(colnames(meta_m) == "other_allele")] <- "nea"
colnames(meta_m)[which(colnames(meta_m) == "beta")] <- "coef"
colnames(meta_m)[which(colnames(meta_m) == "p-value")] <- "pval"
colnames(meta_m)[which(colnames(meta_m) == "q_p-value")] <- "q_pval"
colnames(meta_m)[which(colnames(meta_m) == "q_statistic")] <- "q_stat"
colnames(meta_m)[which(colnames(meta_m) == "effects")] <- "direction"

# 4. Get "cpg" and "snp" from "mqtl" (i.e."cg24108215_1:100002882:G_T")
# Split mqtl (i.e."cg24108215_1:100002882:G_T") based on "_" into 2 fragments (ie. "cg24108215" "1:100002882:G_T")
split_1 <- stringr::str_split_fixed(meta_m$mqtl, "_", 2) 
meta_m$cpg <- split_1[,1]
meta_m$snp <- split_1[,2]

# 5. Get SNP chr and pos from snp (i.e "1:100002882:G_T")
# Split snp on ":" into 3 fragments (i.e. "1" "100002882" "G_T")
split_2 <- stringr::str_split_fixed(meta_m$snp, ":", 3) 
meta_m$snp_chr <- split_2[,1]
meta_m$snp_pos <- split_2[,2]

# 6. Remove chromosome "X" from Snp_chr
meta_m <- meta_m[!(meta_m$snp_chr %in% "X"), ] 

# 7. Get CPG - chr, pos and gene from Illumina EPIC hg19 annotation
# Rownames are Cpgs = iterate/look through rownames
meta_m$cpg_chr <- epic_annot[meta_m$cpg, "chr"]
meta_m$cpg_chr <- sub("chr", "", meta_m$cpg_chr) #(chr = chr20 - remove chr)
meta_m$cpg_pos <- epic_annot[meta_m$cpg, "pos"]
meta_m$cpg_gene <- epic_annot[meta_m$cpg, "UCSC_RefGene_Name"]

# 8. Flag TRUE/FALSE SNP-CpG in same chromosome - "same_chr"
meta_m$same_chr <- as.numeric(meta_m$snp_chr) == as.numeric(meta_m$cpg_chr)

# 10. SNP-CpG distance (bp), only for pairs in the same chromosome
meta_m$mqtl_dist <- ifelse(meta_m$same_chr,
                            abs(as.numeric(meta_m$cpg_pos) - as.numeric(meta_m$snp_pos)),
                            NA)

# 11. Classify SNP-CpG pair based on distance 
# - trans_d (trans in different chromosomes); 
# - trans_s (trans in the same chromosome >2 Mb)
# - cis_long: same chromosome, 0.5-2 Mb apart (pairs < 0.5 Mb were removed in TensorQTL)
meta_m$mqtl_type <- NA
meta_m$mqtl_type[!meta_m$same_chr] <- "trans_d"
meta_m$mqtl_type[meta_m$same_chr & meta_m$mqtl_dist >  2e6] <- "trans_s"
meta_m$mqtl_type[meta_m$same_chr & meta_m$mqtl_dist <= 2e6] <- "cis_long"

# 8. Flag suggestive mQTLs, pval_sug = TRUE if pval <= 5e-08
meta_m$pval_sug <- meta_m$pval <= 5e-8

# 9. Flag bonferroni mQLTs, pval_bn = TRUE if pval <= 1.2e-14
meta_m$pval_bn <- meta_m$pval <= 1.2e-14

# 10. Reorder columns for final output and save
col_order <- c( "mqtl", "snp", "snp_chr", "snp_pos", "cpg","cpg_chr", "cpg_pos", 
                "cpg_gene", "same_chr", "mqtl_dist", "mqtl_type", "ea", "nea", "eaf", "coef", "se", 
                "pval", "pval_sug", "pval_bn", "q_stat", "q_pval", "i2","direction") 

meta_m <- meta_m[, col_order]

# 11. Save 
dir.create("results/6_Charact_Meta_mQTLs/m", recursive = TRUE, showWarnings = FALSE)
saveRDS(meta_m, "results/6_Charact_Meta_mQTLs/m/mqtl_meta_charact_m.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

