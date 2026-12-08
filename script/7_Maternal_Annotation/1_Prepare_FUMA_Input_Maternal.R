#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#
# [DESCRIPTION]: Prepares the FUMA input (SNP2GENE module;
# https://fuma.ctglab.nl/tutorial) to annotate the SNPs of the suggestive
# maternal mQTLs. FUMA works with SNPs, not SNP-CpG pairs, so each SNP is kept
# once. Run in FUMA with the same settings for the maternal and fetal sets.
#   1. mQTLs suggestive (P <= 5e-8) in all mothers (m) or paired mothers (mp):
#      66,735 mQTLs
#   2. One row per SNP: the mQTL with the smallest m P-value or, for SNPs
#      without m results, the smallest mp P-value: 33,913 SNPs
#   3. Statistics (A1, A2, BETA, SE, P, N) from the same meta-analysis as the
#      kept P-value: m for 32,845 SNPs, mp for 1,068 SNPs (no m results)
#   4. SNP list linking our SNP ID (CPAID) to the FUMA uniqID

# [INPUT]: characterised mQTLs per meta-analysis (Step 6):
#   results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{m,mp}.rds

# [OUTPUT]: results/7_Maternal_Annotation/1_fuma_input_maternal/
#   - fuma_input_maternal_sug.txt.gz: FUMA input, one row per SNP
#       CHR   chromosome (1-22)
#       POS   position (GRCh37/hg19)
#       A1    effect allele
#       A2    other allele
#       BETA  effect size of A1
#       SE    standard error of BETA
#       P     P-value (no missing values)
#       N     meta-analysis sample size (m: 527 + 337; mp: 427 + 337)
#   - snps_fuma_input_maternal_sug.txt: SNP list
#       snp     our SNP ID (CPAID, chr:pos:allele1_allele2)
#       uniqID  FUMA SNP ID (chr:pos:allele1:allele2, alleles in alphabetical
#               order), built from the CPAID, not from A1/A2

# NOTE 1 - m first or mp first? (TO ASK MARIONA)
# Now m is used when available (larger N, more precise; same as Mariona), and
# mp otherwise. Reasons to put mp first:
#   - The maternal vs fetal comparison (log2R, Q test, mutually adjusted
#     models) uses paired samples (mp vs cp), so loci and lead SNPs defined
#     from m would come from a different sample.
#   - If m is dropped later (e.g. reviewers ask for paired samples only),
#     FUMA must be rerun with mp, and lead SNPs and loci could change.
#   - FUMA only makes a SNP a lead SNP if P <= 5e-8. A SNP suggestive in mp
#     but not in m gets its m P-value, so it cannot be a lead SNP or define a
#     locus. sum(fuma_mat$P > 5e-8) gives how many SNPs are affected.

# NOTE 2 - Difference with Mariona's input (5_mqtl_m_sug_ano.R, l. 371-439):
# Same 33,913 SNPs and order (pval_m, then pval_mp). For the 1,068 SNPs
# without m results she copied P, BETA and SE from mp but not the alleles
# (ea_m, nea_m stayed NA), so FUMA dropped them (32,014 SNPs annotated). Here
# the alleles also come from mp, so FUMA annotated 1,063 of them (33,077 in
# total), which changes lead SNPs and loci in those regions
# (see Check_FUMA_MB_JLLP.R).


#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_out <- "results/7_Maternal_Annotation/1_fuma_input_maternal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# Meta-analysis sample sizes (BiSC + INMA)
n_m  <- 527 + 337
n_mp <- 427 + 337

#==============================================================================#-----
# Maternal mQTLs                                                               #-----
#==============================================================================#-----
# 1. Load data
mqtl_m  <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_m.rds")
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")

# 2. Suggestive maternal mQTLs: suggestive in m or in mp
mat_ids <- union(mqtl_m$mqtl[mqtl_m$pval_sug], mqtl_mp$mqtl[mqtl_mp$pval_sug])
length(mat_ids) # 66,735 mQTLs

# 3. One row per mQTL with its SNP and both the m and mp results
snp_info <- rbind(mqtl_m[, c("mqtl", "snp", "snp_chr", "snp_pos")],
                  mqtl_mp[, c("mqtl", "snp", "snp_chr", "snp_pos")])
snp_info <- snp_info[!duplicated(snp_info$mqtl), ]

stats_m  <- mqtl_m[, c("mqtl", "ea", "nea", "coef", "se", "pval")]
stats_mp <- mqtl_mp[, c("mqtl", "ea", "nea", "coef", "se", "pval")]
colnames(stats_m)[-1]  <- paste0(colnames(stats_m)[-1],  "_m")
colnames(stats_mp)[-1] <- paste0(colnames(stats_mp)[-1], "_mp")

mat_mqtl <- merge(data.frame(mqtl = mat_ids), snp_info, by = "mqtl")
mat_mqtl <- merge(mat_mqtl, stats_m,  by = "mqtl", all.x = TRUE)
mat_mqtl <- merge(mat_mqtl, stats_mp, by = "mqtl", all.x = TRUE)
stopifnot(nrow(mat_mqtl) == length(mat_ids))

# 4. One row per SNP: smallest m P-value, then smallest mp P-value (NA last)
mat_mqtl <- mat_mqtl[order(mat_mqtl$pval_m, mat_mqtl$pval_mp), ]
mat_snp  <- mat_mqtl[!duplicated(mat_mqtl$snp), ]
nrow(mat_snp)                                      # expected 33,913 OK (Mariona)

# 5. Statistics: all mothers when available, otherwise paired mothers
from_m <- !is.na(mat_snp$pval_m)
table(from_m)
# FALSE  TRUE 
# 1068 32845  33,913 SNPs - OK 
fuma_mat <- data.frame(
  CHR  = as.integer(mat_snp$snp_chr),
  POS  = as.integer(mat_snp$snp_pos),
  A1   = ifelse(from_m, mat_snp$ea_m,   mat_snp$ea_mp),
  A2   = ifelse(from_m, mat_snp$nea_m,  mat_snp$nea_mp),
  BETA = ifelse(from_m, mat_snp$coef_m, mat_snp$coef_mp),
  SE   = ifelse(from_m, mat_snp$se_m,   mat_snp$se_mp),
  P    = ifelse(from_m, mat_snp$pval_m, mat_snp$pval_mp),
  N    = ifelse(from_m, n_m, n_mp)
)
fuma_mat <- fuma_mat[order(fuma_mat$CHR, fuma_mat$POS), ]

# Checks: no missing values, one row per SNP (chr, pos and alleles; some
# positions have two different SNPs)
stopifnot(!anyNA(fuma_mat),
          !anyDuplicated(paste(fuma_mat$CHR, fuma_mat$POS,
                               pmin(fuma_mat$A1, fuma_mat$A2), pmax(fuma_mat$A1, fuma_mat$A2))))

head(fuma_mat)
# CHR     POS A1 A2      BETA       SE        P   N
# 20327   1  998582  C  G -0.372862 0.045719 3.66e-16 864
# 27057   1 1018704  G  A -0.306346 0.041956 2.96e-13 864
# 29320   1 2256933  A  G  0.438876 0.062765 2.81e-12 864
# 29082   1 2257695  A  G  0.440384 0.062598 2.07e-12 864
# 29983   1 2498618  T  G -0.327351 0.047412 5.23e-12 864
# 29657   1 2498862  C  G -0.329428 0.047449 3.99e-12 864

# SNPs with P > 5e-8 in the FUMA input (suggestive only in mp, given their m P)
sum(fuma_mat$P > 5e-8)                             # cannot be lead SNPs in FUMA


# Check: very small P-values (fetal set had 409 P = 0 and 400 P < 1e-300)
sum(fuma_mat$P == 0)                               # expected 0
sum(fuma_mat$P < 1e-300)                           # expected 0

# 6. SNP list
# FUMA's uniqID (chr:pos:allele1:allele2, alleles in alphabetical order) is our
# SNP ID (CPAID, chr:pos:allele1_allele2) with "_" replaced by ":"
snps_input_mat <- data.frame(
    snp    = mat_snp$snp,
    uniqID = sub("_", ":", mat_snp$snp)
  )

stopifnot(!anyDuplicated(snps_input_mat$uniqID))

# Check: meta-analysis alleles vs SNP ID alleles (expected 5 mismatches)
snp_from_m <- !is.na(mat_snp$pval_m)
a1_mat <- as.character(ifelse(snp_from_m, mat_snp$ea_m,  mat_snp$ea_mp))
a2_mat <- as.character(ifelse(snp_from_m, mat_snp$nea_m, mat_snp$nea_mp))
alleles_meta    <- paste(pmin(a1_mat, a2_mat), pmax(a1_mat, a2_mat), sep = "_")
alleles_snpid   <- sub("^[^:]+:[^:]+:", "", mat_snp$snp)
allele_mismatch <- alleles_meta != alleles_snpid
sum(allele_mismatch)                               # expected 5
mat_snp$snp[allele_mismatch]
table(snp_from_m[allele_mismatch])                 # are they mp-only SNPs?

# 7. Save
write.table(fuma_mat, gzfile(file.path(dir_out, "fuma_input_maternal_sug.txt.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(snps_input_mat, file.path(dir_out, "snps_fuma_input_maternal_sug.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----