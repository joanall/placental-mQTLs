#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Sofia Aguilar
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#
# [DESCRIPTION]: Meta-analysis (GWAMA, fixed effects, inverse-variance) of the
# mutually adjusted models of the 1,575 candidate maternal mQTLs (SEL_test) in
# BiSC (427 pairs) and INMA (337 pairs), with the genomic features of each
# candidate added. True maternal mQTLs are defined from these meta-analysed
# effects in the next script.
# Mutually adjusted model in each cohort: DNAm ~ SNP_mother + SNP_child + covariates

# [INPUT]: in results/8_Maternal_mQTLs/
#   - res_lm_cand_mat_mQTLs.rds      : BiSC mutually adjusted models (script 4)
#   - INMA_res_lm_cand_mat_mQTLs.rds : INMA mutually adjusted models (Itziar)
#   - mqtl_meta_effect_features.rds  : characterised maternal mQTLs (script 1)

# [OUTPUT]: results/8_Maternal_mQTLs/
#   - meta_true_maternal/         : GWAMA input files, file lists and outputs (.out)
#   - meta_lm_cand_mat_mQTLs.rds  : one row per candidate (1,575), 109 columns:
# columns definitions ----------------------------------------------------------
# IDs
# - mQTL               : mQTL ID (CpG_SNP)
# - CpG                : CpG probe ID
# - snp_key            : SNP ID used in the models (chr:pos:allele1_allele2)
# - ea_key             : effect allele of the models and of all coefficients
#
# Meta-analysed mutually adjusted models (BiSC + INMA; this script)
#   _lm_mat = maternal effect adjusted for the fetal genotype
#   _lm_fet = fetal effect adjusted for the maternal genotype
# - coef_lm_mat        : maternal effect per copy of ea_key (SD of RNT DNAm)
# - se_lm_mat          : standard error of coef_lm_mat
# - pval_lm_mat        : P-value of coef_lm_mat
# - q_pval_lm_mat      : Cochran's Q P-value, heterogeneity BiSC vs INMA (NA if n_cohorts = 1)
# - i2_lm_mat          : I2, % of variation due to heterogeneity
# - direction_lm_mat   : direction in BiSC and INMA ("+", "-", "?" = missing), e.g. "++", "+-", "+?"
# - coef_lm_fet        : fetal effect per copy of ea_key (SD of RNT DNAm)
# - se_lm_fet          : standard error of coef_lm_fet
# - pval_lm_fet        : P-value of coef_lm_fet
# - q_pval_lm_fet      : Cochran's Q P-value, heterogeneity BiSC vs INMA (NA if n_cohorts = 1)
# - i2_lm_fet          : I2, % of variation due to heterogeneity
# - direction_lm_fet   : direction in BiSC and INMA
# - n_cohorts          : 2 (BiSC + INMA) or 1 (BiSC only: 94 candidates without alleles in INMA)
#
# Cohort-specific mutually adjusted models (INMA flipped to ea_key; INMA NA for the 94 BiSC-only)
# - coef_lm_mat_bisc   : maternal effect in BiSC
# - se_lm_mat_bisc     : standard error of coef_lm_mat_bisc
# - pval_lm_mat_bisc   : P-value of coef_lm_mat_bisc
# - coef_lm_fet_bisc   : fetal effect in BiSC
# - se_lm_fet_bisc     : standard error of coef_lm_fet_bisc
# - pval_lm_fet_bisc   : P-value of coef_lm_fet_bisc
# - coef_lm_mat_inma   : maternal effect in INMA
# - se_lm_mat_inma     : standard error of coef_lm_mat_inma
# - pval_lm_mat_inma   : P-value of coef_lm_mat_inma
# - coef_lm_fet_inma   : fetal effect in INMA
# - se_lm_fet_inma     : standard error of coef_lm_fet_inma
# - pval_lm_fet_inma   : P-value of coef_lm_fet_inma
#
# Genomic features (step 6)
# - snp                : SNP ID (CPAID)
# - snp_chr            : SNP chromosome
# - snp_pos            : SNP position (GRCh37)
# - cpg                : CpG probe ID (same as CpG)
# - cpg_chr            : CpG chromosome
# - cpg_pos            : CpG position (hg19)
# - same_chr           : SNP and CpG on the same chromosome (TRUE / FALSE)
# - mqtl_dist          : SNP-CpG distance (bp; NA if different chromosomes)
# - mqtl_type          : trans_s (same chromosome, > 2 Mb) or trans_d (different chromosomes)
#
# mQTL meta-analyses (GWAMA, step 5; not adjusted for the other genotype)
# - meta_coef_m        : effect in all mothers (m)
# - meta_pval_m        : P-value in all mothers (m)
# - pval_sug_m         : TRUE if meta_pval_m <= 5e-8 (step 6)
# - meta_coef_mp       : effect in paired mothers (mp)
# - meta_pval_mp       : P-value in paired mothers (mp)
# - pval_sug_mp        : TRUE if meta_pval_mp <= 5e-8 (step 6)
#
# Maternal SNP annotation (FUMA, step 7a script 3), suffix _mat
# - uniqID_mat         : FUMA SNP ID (chr:pos:allele1:allele2, alleles in alphabetical order)
# - snp_rs_mat         : rsID
# - snp_locus_mat      : genomic risk locus (FUMA, or manual locus)
# - snp_ind_mat        : independent significant SNP with which the SNP has the maximum r2
# - snp_r2_mat         : that maximum r2
# - snp_lead_mat       : lead SNP of snp_ind_mat (if several, the one with the lowest P)
# - snp_m_lead_mat     : all lead SNPs of snp_ind_mat, separated by ";" (m = multiple)
# - snp_gene_mat       : nearest gene (ANNOVAR; Ensembl v102, protein coding)
# - snp_gene_pos_mat   : functional consequence (ANNOVAR), e.g. intronic, intergenic, exonic, UTR3
# - snp_gene_dist_mat  : distance to the nearest gene (bp; 0 if inside the gene)
# - snp_cadd_mat       : CADD score (higher = more deleterious; NA if not available)
# - snp_rdb_mat        : RegulomeDB score (1a to 7; 1a = strongest evidence of a regulatory element)
# - snp_m_chr_st_mat   : most active 15-core chromatin state across 127 Roadmap tissues and cell types
# - snp_c_chr_st_mat   : most common 15-core chromatin state across 127 Roadmap tissues and cell types
# - ano_type_mat       : "fuma" if the locus comes from FUMA, "manual" otherwise
#
# CpG annotation (step 7a script 4)
# - cpg_gene           : UCSC RefGene name(s) of the CpG
# - cpg_gene_group     : UCSC RefGene group(s) (TSS1500, TSS200, 5'UTR, 1stExon, Body, ExonBnd, 3'UTR)
# - cpg_island         : relation to CpG island (Island, N/S_Shore, N/S_Shelf, OpenSea)
# - cpg_island_grp     : cpg_island grouped (Island, Shore, Shelf, OpenSea)
# - cpg_chr_state      : chromatin state in fetal placenta (Roadmap E091, 15-state model)
# - cpg_pmd            : placental PMD overlapped (NA if none)
# - cpg_gdmr           : placental imprinted gDMR overlapped (NA if none)
# - cpg_in_m           : CpG in the suggestive m mQTLs
# - cpg_in_mp          : CpG in the suggestive mp mQTLs
#
# Locus-CpG (step 7a script 5)
# - locus_cpg_mat      : combination of maternal locus and CpG
# - snp_top_mat        : most significant SNP of each locus_cpg_mat (smallest m P, then smallest mp P)
# - snp_is_top_mat     : TRUE if this mQTL's SNP is snp_top_mat
#
# Paired children (step 5) and fetal SNP annotation (step 7b), script 1
# - meta_coef_cp       : effect in paired children (cp)
# - meta_pval_cp       : P-value in paired children (cp)
# - snp_rs_fet         : rsID (fetal annotation; _fet columns NA if the SNP is not suggestive in cp)
# - snp_locus_fet      : fetal genomic risk locus
# - snp_ind_fet        : independent significant SNP (fetal annotation)
# - snp_lead_fet       : lead SNP (fetal annotation)
# - snp_m_lead_fet     : all lead SNPs (fetal annotation)
# - snp_gene_fet       : nearest gene (fetal annotation)
# - snp_gene_pos_fet   : functional consequence (fetal annotation)
# - ano_type_fet       : "fuma" or "manual" (fetal annotation)
#
# Maternal vs fetal comparison (script 1)
# - pval_sig_m         : bn (P <= 1.2e-14), sug (P <= 5e-8), na (P > 5e-8 or not in the meta-analysis), m
# - pval_sig_mp        : as pval_sig_m, paired mothers (mp)
# - pval_sig_cp        : as pval_sig_m, paired children (cp)
# - sig_m_cp           : pval_sig_m and pval_sig_cp combined, e.g. bn_na (Bonferroni in mothers, not suggestive in children)
# - sig_mp_cp          : pval_sig_mp and pval_sig_cp combined
# - log2r_mp_cp        : log2(|meta_coef_cp| / |meta_coef_mp|); < 0 = larger effect in mothers
# - log2r_cat_mp_cp    : mp (log2r < -0.5), mp_cp (-0.5 to 0.5), cp (> 0.5)
# - q_stat_mp_cp       : heterogeneity meta_coef_cp vs meta_coef_mp (chi-square, 1 df)
# - q_pval_mp_cp       : P-value of q_stat_mp_cp
# - q_sig_mp_cp        : mp (q_pval < 0.1 and log2r < 0), cp (q_pval < 0.1 and log2r > 0)
# - coef_mp_adj        : maternal effect adjusted for the estimated fetal effect (mother-child genotype r = 0.5)
# - se_mp_adj          : standard error of coef_mp_adj
# - pval_mp_adj        : P-value of coef_mp_adj
# - coef_cp_adj        : fetal effect adjusted for the estimated maternal effect
# - se_cp_adj          : standard error of coef_cp_adj
# - pval_cp_adj        : P-value of coef_cp_adj
# - pval_sig_mp_adj    : TRUE if pval_mp_adj < 1e-5
# - pval_sig_cp_adj    : TRUE if pval_cp_adj < 1e-5
# - SEL_test           : trans, suggestive in m or mp, and not suggestive in cp or log2r < 0 (all 1,575)
# - SEL_fin            : trans, Bonferroni in mp, and not suggestive in cp or log2r < 0 (775)
#
# Added in section 6 (this script)
# - nea_key            : other allele
# - meta_mat_source    : "m" if the mQTL is in the m meta-analysis, otherwise "mp"
# - meta_coef_mat      : maternal mQTL effect, from meta_mat_source
# - meta_se_mat        : standard error of meta_coef_mat
# - meta_pval_mat      : P-value of meta_coef_mat
# - meta_eaf_mat       : effect allele frequency, from meta_mat_source
# - meta_i2_mat        : I2 of the maternal mQTL meta-analysis
# - meta_direction_mat : direction in BiSC and INMA of the maternal mQTL meta-analysis
#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
path_to_gwama <- "/home/isglobal.lan/jllaurado/.conda/envs/mqtl_env/bin/GWAMA"
stopifnot(file.exists(path_to_gwama))

dir_out  <- "results/8_Maternal_mQTLs"
dir_meta <- file.path(dir_out, "meta_true_maternal")
dir.create(dir_meta, recursive = TRUE, showWarnings = FALSE)


#==============================================================================#----
# 1. Load data                                                                 #----
#==============================================================================#----
bisc     <- readRDS(file.path(dir_out, "res_lm_cand_mat_mQTLs.rds"))        # 1,575
inma     <- readRDS(file.path(dir_out, "INMA_res_lm_cand_mat_mQTLs.rds"))   # 1,575
features <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))    # all maternal mQTLs (script 1)

# Same candidates, same order
stopifnot(!anyDuplicated(bisc$mQTL), setequal(bisc$mQTL, inma$mQTL))
inma <- inma[match(bisc$mQTL, inma$mQTL), ]
stopifnot(identical(bisc$mQTL, inma$mQTL))

# Candidates tested in INMA, with the same effect allele as BiSC
inma_ok <- !is.na(inma$coef_m)
table(inma_ok)                                     # TRUE 1,481, FALSE 94 (no alleles in INMA)
stopifnot(all(bisc$ea_key[inma_ok] == inma$ea_key[inma_ok]))

#==============================================================================#----
# 2. Flip INMA effects to the BiSC effect allele                               #----
#==============================================================================#----
# INMA genotypes count the other allele (opposite sign in 1,478 / 1,481), so
# coef_m and coef_c are multiplied by -1; SE and P do not change. The flip is
# applied only if the correlation with BiSC is clearly negative, as a guard
# against flipping already aligned effects.
cor_m <- cor(bisc$coef_m[inma_ok], inma$coef_m[inma_ok])
cor_m                                              # -0.92 (before flip)
if (cor_m < -0.5) {
  message("INMA coef_m and coef_c flipped to the BiSC effect allele (cor coef_m = ", round(cor_m, 2), ")")
  inma$coef_m <- -inma$coef_m
  inma$coef_c <- -inma$coef_c
}
stopifnot(cor(bisc$coef_m[inma_ok], inma$coef_m[inma_ok]) > 0.8)

#==============================================================================#----
# 3. GWAMA input files                                                         #----
#==============================================================================#----
# Other allele: the allele of snp_key (chr:pos:allele1_allele2) that is not ea_key
nea_from_key <- function(snp_key, ea) {
  alleles <- sub("^[^:]+:[^:]+:", "", snp_key)
  a1 <- sub("_.*", "", alleles)
  a2 <- sub(".*_", "", alleles)
  ifelse(ea == a1, a2, a1)
}



# One file per cohort and effect (m = maternal, c = fetal); mQTLs without
# results in a cohort are left out of that cohort's file
write_gwama <- function(res, effect, file) {
  beta <- res[[paste0("coef_", effect)]]
  keep <- !is.na(beta)
  out  <- data.frame(MARKERNAME = res$mQTL,
                     EA         = res$ea_key,
                     NEA        = nea_from_key(res$snp_key, res$ea_key),
                     BETA       = beta,
                     SE         = res[[paste0("se_", effect)]],
                     N          = res$n)[keep, ]
  write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
  nrow(out)
}

#==============================================================================#----
# 4. Run GWAMA: maternal effect and fetal effect                               #----
#==============================================================================#----
run_gwama <- function(effect) {
  files <- file.path(dir_meta, paste0(c("bisc", "inma"), "_lm_", effect, ".txt"))
  n_rows <- c(bisc = write_gwama(bisc, effect, files[1]),
              inma = write_gwama(inma, effect, files[2]))
  print(n_rows)                                    # bisc 1,575, inma 1,481
  
  filelist <- file.path(dir_meta, paste0("filelist_lm_", effect, ".txt"))
  writeLines(files, filelist)
  
  out_prefix <- file.path(dir_meta, paste0("meta_lm_", effect))
  system2(path_to_gwama, args = c("--filelist", filelist, "--output", out_prefix, "-qt"))
  
  out_file <- paste0(out_prefix, ".out")
  stopifnot(file.exists(out_file))
  read.table(out_file, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
}

meta_m <- run_gwama("m")                           # maternal effect
meta_c <- run_gwama("c")                           # fetal effect
c(nrow(meta_m), nrow(meta_c))                      # 1,575 each

#==============================================================================#----
# 5. Combine maternal and fetal meta-analyses in one table                     #----
#==============================================================================#----
# GWAMA results with suffix _lm_mat / _lm_fet (lm = mutually adjusted model),
# aligned to ea_key (GWAMA reports the effect for its reference_allele; sign
# changed where it is the other allele)
format_meta <- function(meta, sfx) {
  ea   <- bisc$ea_key[match(meta$rs_number, bisc$mQTL)]
  flip <- meta$reference_allele != ea
  print(table(flipped = flip))                     # expected all FALSE
  out <- data.frame(mQTL      = meta$rs_number,
                    coef      = ifelse(flip, -meta$beta, meta$beta),
                    se        = meta$se,
                    pval      = meta$`p-value`,
                    q_pval    = meta$`q_p-value`,
                    i2        = meta$i2,
                    direction = meta$effects,
                    n_cohorts = meta$n_studies)
  colnames(out)[-1] <- paste0(colnames(out)[-1], "_lm_", sfx)
  out
}

res_meta <- bisc[, c("mQTL", "CpG", "snp_key", "ea_key")]
res_meta <- merge(res_meta, format_meta(meta_m, "mat"), by = "mQTL")   # flipped FALSE 1,575
res_meta <- merge(res_meta, format_meta(meta_c, "fet"), by = "mQTL")   # flipped FALSE 1,575
stopifnot(nrow(res_meta) == nrow(bisc))

res_meta$n_cohorts <- res_meta$n_cohorts_lm_mat
res_meta$n_cohorts_lm_mat <- res_meta$n_cohorts_lm_fet <- NULL
table(res_meta$n_cohorts)                          # 2: 1,481; 1 (BiSC only): 94

# Cohort effects (same effect allele as the meta-analysis, ea_key; INMA flipped
# in section 2; SE and P unchanged by the flip), for the forest plots and tables
stopifnot(all(c("coef_m", "se_m", "pval_m", "coef_c", "se_c", "pval_c") %in% colnames(bisc)),
          all(c("coef_m", "se_m", "pval_m", "coef_c", "se_c", "pval_c") %in% colnames(inma)))
cohort_cols <- data.frame(mQTL             = bisc$mQTL,
                          coef_lm_mat_bisc = bisc$coef_m, se_lm_mat_bisc = bisc$se_m, pval_lm_mat_bisc = bisc$pval_m,
                          coef_lm_fet_bisc = bisc$coef_c, se_lm_fet_bisc = bisc$se_c, pval_lm_fet_bisc = bisc$pval_c,
                          coef_lm_mat_inma = inma$coef_m, se_lm_mat_inma = inma$se_m, pval_lm_mat_inma = inma$pval_m,
                          coef_lm_fet_inma = inma$coef_c, se_lm_fet_inma = inma$se_c, pval_lm_fet_inma = inma$pval_c)
# Check: single-cohort meta P = BiSC P (the 94 not tested in INMA)
stopifnot(all(is.na(cohort_cols$coef_lm_mat_inma) == !inma_ok))
res_meta <- merge(res_meta, cohort_cols, by = "mQTL")
stopifnot(nrow(res_meta) == nrow(bisc))

#==============================================================================#----
# 6. Add characterisation (script 1)                                           #----
#==============================================================================#----
# 6.1 mQTL meta-analysis statistics (step 5) get the prefix "meta_"
meta_stats <- paste0(rep(c("ea", "nea", "eaf", "coef", "se", "pval", "i2", "direction"), each = 3),
                     c("_m", "_mp", "_cp"))
colnames(features)[colnames(features) %in% meta_stats] <-
  paste0("meta_", colnames(features)[colnames(features) %in% meta_stats])

n_res    <- nrow(res_meta)
res_meta <- merge(res_meta, features, by.x = "mQTL", by.y = "mqtl", all.x = TRUE)
stopifnot(nrow(res_meta) == n_res, !anyNA(res_meta$cpg))   # every candidate found in the features file

# 6.2 One effect allele and one other allele per mQTL (identical in m, mp, cp)
res_meta$nea_key <- ifelse(!is.na(res_meta$meta_nea_m),  res_meta$meta_nea_m,
                           ifelse(!is.na(res_meta$meta_nea_mp), res_meta$meta_nea_mp, res_meta$meta_nea_cp))
meta_ea <- ifelse(!is.na(res_meta$meta_ea_m),  res_meta$meta_ea_m,
                  ifelse(!is.na(res_meta$meta_ea_mp), res_meta$meta_ea_mp, res_meta$meta_ea_cp))
stopifnot(all(meta_ea == res_meta$ea_key))         # model allele = meta-analysis effect allele

# 6.3 Maternal mQTL meta-analysis statistics: m when available, otherwise mp
mat_from_m <- !is.na(res_meta$meta_coef_m)
res_meta$meta_mat_source    <- ifelse(mat_from_m, "m", "mp")
res_meta$meta_coef_mat      <- ifelse(mat_from_m, res_meta$meta_coef_m,      res_meta$meta_coef_mp)
res_meta$meta_se_mat        <- ifelse(mat_from_m, res_meta$meta_se_m,        res_meta$meta_se_mp)
res_meta$meta_pval_mat      <- ifelse(mat_from_m, res_meta$meta_pval_m,      res_meta$meta_pval_mp)
res_meta$meta_eaf_mat       <- ifelse(mat_from_m, res_meta$meta_eaf_m,       res_meta$meta_eaf_mp)
res_meta$meta_i2_mat        <- ifelse(mat_from_m, res_meta$meta_i2_m,        res_meta$meta_i2_mp)
res_meta$meta_direction_mat <- ifelse(mat_from_m, res_meta$meta_direction_m, res_meta$meta_direction_mp)
stopifnot(!anyNA(res_meta$meta_coef_mat))
table(res_meta$meta_mat_source)                    # m 1,481, mp 94

# 6.4 Remove the per-subset mQTL meta-analysis columns, except coef and P of
#     m, mp and cp (kept for the per-mQTL tables)
meta_keep <- paste0("meta_", c("coef_m", "pval_m", "coef_mp", "pval_mp", "coef_cp", "pval_cp"))
res_meta  <- res_meta[, !(colnames(res_meta) %in% setdiff(paste0("meta_", meta_stats), meta_keep))]
stopifnot(all(c(meta_keep, "log2r_mp_cp", "SEL_test", "SEL_fin") %in% colnames(res_meta)))
table(SEL_test = res_meta$SEL_test, SEL_fin = res_meta$SEL_fin)   # all candidates are SEL_test

#==============================================================================#----
# 7. Save                                                                      #----
#==============================================================================#----
saveRDS(res_meta, file.path(dir_out, "meta_lm_cand_mat_mQTLs.rds"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----