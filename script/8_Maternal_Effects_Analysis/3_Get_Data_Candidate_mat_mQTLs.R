#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Builds the data frame for the mutually adjusted models of
# candidate maternal mQTLs:
#   DNAm (CpG) ~ maternal SNP + fetal SNP + sex + 6 cell types + gPC1-5 + mPC1-5
#
# Candidates are the SEL_test mQTLs (script 1): trans mQTLs suggestive
# (P <= 5e-8) in all mothers (m) or paired mothers (mp), and either not
# suggestive in paired children (cp) or with a larger maternal than fetal
# effect (log2R < 0): 1,575 mQTLs. Candidates whose SNP is not in the mother or
# child genotypes cannot be tested and are dropped (counted in step 1.2).
#
# SNP matching: in the meta-analysis, alleles were aligned to the HRC reference
# in EasyQC (effect allele ea, other allele nea), while PLINK files name
# variants chr:pos:REF_ALT. SNPs are therefore matched on chromosome, position
# and both alleles regardless of order. Alleles come from the all-mothers
# results (ea_m), or from paired mothers (ea_mp) for candidates without
# all-mothers results (same choice as the FUMA input, step 7).
#
# Genotypes are read from the PLINK 2 files (.pvar to locate each SNP, .pgen
# for the dosages, .psam for sample IDs) as ALT dosages, and flipped where
# needed so that mother and child both count the effect allele (ea_key).
# Mothers, children, covariates and DNAm are linked by placenta (Basename).

# [INPUT]:
# - Effect features (script 1): results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds
# - PLINK 2 genotypes, paired mothers and paired children:
#   db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp
#   db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp
# - Paired dictionaries: db/mp/id_dict_pladnam_gwas_mp.rds, db/cp/id_dict_pladnam_gwas_cp.rds
# - Covariates: db/mp/pheno_mp.txt
# - DNAm (RNT1): db/mp/rnt_pladnam_mp.bed
#
# [OUTPUT]: results/8_Maternal_mQTLs/df_cand_mat_mQTLs.rds
# - One row per pair and candidate mQTL (427 pairs x tested candidates):
#   mqtl, cpg, snp_key, ea_key, Basename, dnam (RNT1), snp_m and snp_c
#   (dosages of ea_key for mother and child), and all pheno columns

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(pgenlibr)
library(data.table)

dir_out <- "results/8_Maternal_mQTLs"

#==============================================================================#----
# 1. Candidate mQTLs                                                           #----
#==============================================================================#----
# 1.1 Load the effect features and keep the candidates (SEL_test)
mqtl_mf      <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))
mqtl_mf_cand <- mqtl_mf[mqtl_mf$SEL_test, ]
nrow(mqtl_mf_cand)                                 # 1,575 candidates

# Alleles for the key: all mothers (m), or paired mothers (mp) where m is missing
ea_key  <- ifelse(is.na(mqtl_mf_cand$ea_m),  mqtl_mf_cand$ea_mp,  mqtl_mf_cand$ea_m)
nea_key <- ifelse(is.na(mqtl_mf_cand$nea_m), mqtl_mf_cand$nea_mp, mqtl_mf_cand$nea_m)
stopifnot(!anyNA(ea_key), !anyNA(nea_key))         # every candidate has alleles

mqtl_mf_cand$ea_key  <- ea_key
mqtl_mf_cand$snp_key <- paste0(mqtl_mf_cand$snp_chr, ":", mqtl_mf_cand$snp_pos, ":",
                               pmin(ea_key, nea_key), "_", pmax(ea_key, nea_key))
#                           mqtl          snp_key
# 1: cg20994022_10:125750931:A_G  10:125750931:A_G
# 2: cg20994022_10:125750960:A_G  10:125750960:A_G

# 1.2 Keep candidates whose SNP is in both the mother and the child genotypes
pvar_mp <- fread("db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp.pvar")
pvar_cp <- fread("db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp.pvar")
pvar_mp$snp_key <- paste0(pvar_mp$`#CHROM`, ":", pvar_mp$POS, ":",
                          pmin(pvar_mp$REF, pvar_mp$ALT), "_", pmax(pvar_mp$REF, pvar_mp$ALT))
pvar_cp$snp_key <- paste0(pvar_cp$`#CHROM`, ":", pvar_cp$POS, ":",
                          pmin(pvar_cp$REF, pvar_cp$ALT), "_", pmax(pvar_cp$REF, pvar_cp$ALT))

in_geno <- mqtl_mf_cand$snp_key %in% pvar_mp$snp_key & mqtl_mf_cand$snp_key %in% pvar_cp$snp_key
table(in_geno)                                     # FALSE: candidates not tested (SNP missing)
mqtl_mf_cand <- mqtl_mf_cand[in_geno, ]
nrow(mqtl_mf_cand)                                 # __ candidates tested

snp_keys <- unique(mqtl_mf_cand$snp_key)
ea_snp   <- mqtl_mf_cand$ea_key[match(snp_keys, mqtl_mf_cand$snp_key)]

#==============================================================================#----
# 2. Genotypes of the mothers                                                  #----
#==============================================================================#----
# 2.1 Row of each candidate SNP in the .pvar
idx_snp_mp <- match(snp_keys, pvar_mp$snp_key)
stopifnot(!anyNA(idx_snp_mp))

# 2.2 ALT dosages of those SNPs
pgen_mp <- NewPgen("db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp.pgen")
geno_mp <- ReadList(pgen_mp, variant_subset = idx_snp_mp, meanimpute = FALSE)

# 2.3 Rownames = sample ID (FID_IID), colnames = SNP key
psam_mp <- fread("db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp.psam")
rownames(geno_mp) <- psam_mp$`#IID`
colnames(geno_mp) <- snp_keys

# 2.4 Align to the effect allele (ea_key): flip where the effect allele is REF
ref_snp <- pvar_mp$REF[idx_snp_mp]
alt_snp <- pvar_mp$ALT[idx_snp_mp]
stopifnot(all(ea_snp == ref_snp | ea_snp == alt_snp))   # effect allele is REF or ALT
flip_mp <- ea_snp == ref_snp
geno_mp[, flip_mp] <- 2 - geno_mp[, flip_mp]
# 1:152941345:C_T 1:237550323:A_C 1:43165341:A_C
# 120254_12025411       1.9959717       0.9910278   0.0009765625
# 120049_12004912       1.8189697       1.9799805   0.0000000000

#==============================================================================#----
# 3. Genotypes of the children                                                 #----
#==============================================================================#----
# 3.1 Row of each candidate SNP in the .pvar; same REF/ALT as in mothers, so the
# same flip applies
idx_snp_cp <- match(snp_keys, pvar_cp$snp_key)
stopifnot(!anyNA(idx_snp_cp),
          all(pvar_cp$REF[idx_snp_cp] == ref_snp))

# 3.2 ALT dosages of those SNPs
pgen_cp <- NewPgen("db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp.pgen")
geno_cp <- ReadList(pgen_cp, variant_subset = idx_snp_cp, meanimpute = FALSE)

# 3.3 Rownames = sample ID (FID_IID), colnames = SNP key
psam_cp <- fread("db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp.psam")
rownames(geno_cp) <- psam_cp$`#IID`
colnames(geno_cp) <- snp_keys

# 3.4 Align to the same allele as mothers (ea_key)
geno_cp[, flip_mp] <- 2 - geno_cp[, flip_mp]

# Check: effect allele frequency similar in mothers and children (near 0)
summary(colMeans(geno_mp, na.rm = TRUE) / 2 - colMeans(geno_cp, na.rm = TRUE) / 2)

#==============================================================================#----
# 4. Link mother and child by placenta (Basename)                              #----
#==============================================================================#----
dict_mp <- readRDS("db/mp/id_dict_pladnam_gwas_mp.rds")
dict_cp <- readRDS("db/cp/id_dict_pladnam_gwas_cp.rds")

# Checks: same placentas in the same order in both dictionaries (row i = mother
# i and her child), and every sample in the genotypes
stopifnot(identical(dict_mp$Basename, dict_cp$Basename),
          all(dict_mp$FID_IID %in% rownames(geno_mp)),
          all(dict_cp$FID_IID %in% rownames(geno_cp)))

# Reorder genotypes by dictionary and name rows by placenta
geno_m <- geno_mp[dict_mp$FID_IID, , drop = FALSE]
geno_c <- geno_cp[dict_cp$FID_IID, , drop = FALSE]
rownames(geno_m) <- dict_mp$Basename
rownames(geno_c) <- dict_cp$Basename
nrow(geno_m)                                       # 427 pairs

# Check: mother-child genotype correlation per SNP, expected around 0.5
summary(diag(cor(geno_m, geno_c)))
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
# 0.4026  0.4792  0.4919  0.4978  0.5205  0.6031  # OK

#==============================================================================#----
# 5. Methylation data                                                          #----
#==============================================================================#----
rnt_mp <- as.data.frame(fread("db/mp/rnt_pladnam_mp.bed"))
rownames(rnt_mp) <- rnt_mp$ID

# Candidate CpGs, as placentas x CpGs, rows named by placenta
cpgs_cand <- unique(mqtl_mf_cand$cpg)
stopifnot(all(cpgs_cand %in% rownames(rnt_mp)),
          all(dict_mp$FID_IID %in% colnames(rnt_mp)))
dnam_mat <- t(as.matrix(rnt_mp[cpgs_cand, dict_mp$FID_IID]))
rownames(dnam_mat) <- dict_mp$Basename

#==============================================================================#----
# 6. Data frame: one row per pair and mQTL                                     #----
#==============================================================================#----
n_pairs <- nrow(geno_m)
n_mqtl  <- nrow(mqtl_mf_cand)

df_long <- data.frame(
  mqtl     = rep(mqtl_mf_cand$mqtl,    each = n_pairs),
  cpg      = rep(mqtl_mf_cand$cpg,     each = n_pairs),
  snp_key  = rep(mqtl_mf_cand$snp_key, each = n_pairs),
  ea_key   = rep(mqtl_mf_cand$ea_key,  each = n_pairs),
  Basename = rep(rownames(geno_m),     times = n_mqtl),
  dnam     = as.vector(dnam_mat[, mqtl_mf_cand$cpg]),
  snp_m    = as.vector(geno_m[,   mqtl_mf_cand$snp_key]),
  snp_c    = as.vector(geno_c[,   mqtl_mf_cand$snp_key])
)

# 6.1 Add covariates (pheno), by placenta
pheno_mp <- as.data.frame(fread("db/mp/pheno_mp.txt"))
stopifnot(all(dict_mp$Basename %in% pheno_mp$Basename),
          !anyDuplicated(pheno_mp$Basename))
df_long <- merge(df_long, pheno_mp, by = "Basename")
stopifnot(nrow(df_long) == n_pairs * n_mqtl)       # no pair lost or duplicated
#              Basename                        mqtl        cpg          snp_key ea_key
# 1 204776840105_R08C01 cg00551389_10:128912684:A_C cg00551389 10:128912684:A_C      C
# 2 204776840105_R08C01  cg19015303_12:12398144:A_G cg19015303  12:12398144:A_G      A

#==============================================================================#----
# 7. Save                                                                      #----
#==============================================================================#----
saveRDS(df_long, file.path(dir_out, "df_cand_mat_mQTLs.rds"))
# One row per mother-child pair (427) and candidate mQTL:
# __ candidates x 427 pairs = __ rows (all 1,575 tested: 672,525 rows)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----