#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: CHECK ONLY. Compares the mutually adjusted model results of
# BiSC and INMA (Itziar) for the 1,575 candidate maternal mQTLs (SEL_test),
# before the meta-analysis. The final true maternal mQTLs are the ones
# classified after meta-analysing both cohorts (next script), not the ones
# classified in each cohort.
#   1. Same candidates in both cohorts
#   2. Same effect allele (needed to combine effects)
#   3. Sample size and missing results
#   4. Classification in each cohort (P < 1e-5), reproducing Itziar's counts
#   5. Agreement between cohorts: overlap of "maternal" mQTLs, direction and
#      correlation of the effects
#
# Classification in each cohort (mutually adjusted models, P < 1e-5):
#            both  fetal  maternal  none   | maternal: n_mqtl  n_cpg  n_snp
#   BiSC       95    149       264  1,067  |              264     20    233
#   INMA       37    228       197  1,113  |              197     22    188

# [INPUT]: mutually adjusted model results, one row per candidate mQTL (script 4):
# - BiSC: results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds
# - INMA (Itziar): results/8_Maternal_mQTLs/INMA_res_lm_cand_mat_mQTLs.rds

# [OUTPUT]: none (check only)

# Findings (December 2026):
#   - Same 1,575 candidates in both cohorts
#   - 94 not tested in INMA: no alleles in their snp_key ("chr:pos:_")
#     (INMA_94_mqtls_without_alleles.csv). Not rerun: they enter the
#     meta-analysis with BiSC only
#   - INMA effects have the opposite sign for almost all tested mQTLs (coef_m
#     1,478 / 1,481; cor -0.92): INMA genotypes count the other allele. Not
#     rerun: INMA effects are flipped in the meta-analysis script (script 8)
#   - Effect sizes agree moderately (cor |coef_m| = 0.43) and only 6 CpGs are
#     shared between the two cohorts' maternal lists: limited power per cohort,
#     resolved by the meta-analysis

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
bisc <- readRDS("results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds")        # 1,575 candidates
inma <- readRDS("results/8_Maternal_mQTLs/INMA_res_lm_cand_mat_mQTLs.rds")   # 1,575 candidates

p_thr <- 1e-5                                      # as in script 5

#==============================================================================#----
# 1. Same candidates                                                           #----
#==============================================================================#----
dim(bisc)                                          # 1,575 x 11
dim(inma)                                          # 1,575 x 11
identical(colnames(bisc), colnames(inma))          # same columns (script 4) - OK 

stopifnot(!anyDuplicated(bisc$mQTL), !anyDuplicated(inma$mQTL))
length(intersect(bisc$mQTL, inma$mQTL))            # 1,575 candidates in both (1,575 expected) - OK 
setdiff(bisc$mQTL, inma$mQTL)                      # in BiSC only (expected none) - OK 
setdiff(inma$mQTL, bisc$mQTL)                      # in INMA only (expected none) - OK 

# Same order in both, to compare row by row
inma <- inma[match(bisc$mQTL, inma$mQTL), ]
stopifnot(identical(bisc$mQTL, inma$mQTL))

#==============================================================================#----
# 2. Effect allele                                                             #----
#==============================================================================#----
# Same effect allele (ea_key) in both cohorts, so effects can be combined as they are
table(same_ea = bisc$ea_key == inma$ea_key, useNA = "ifany")   # expected TRUE 1,575

# same_ea
# FALSE  TRUE 
# 94  1481 


#==============================================================================#----
# 3. Sample size and missing results                                           #----
#==============================================================================#----
summary(bisc$n)                                    # 427 pairs
summary(inma$n)                                    # 337 pairs
colSums(is.na(bisc[, c("coef_m", "se_m", "coef_c", "se_c")]))   # expected 0
# coef_m   se_m coef_c   se_c 
# 0      0      0      0 

colSums(is.na(inma[, c("coef_m", "se_m", "coef_c", "se_c")]))   # expected 0
# coef_m   se_m coef_c   se_c 
# 94     94     94     94

# Are the 94 allele mismatches the 94 mQTLs without INMA results?
table(ea_diff = bisc$ea_key != inma$ea_key, inma_missing = is.na(inma$coef_m), useNA = "ifany")
#         inma_missing
# ea_diff FALSE TRUE
# FALSE  1481    0
# TRUE      0   94

# Same SNP key in both?
table(same_snp_key = bisc$snp_key == inma$snp_key, useNA = "ifany")
# same_snp_key
# FALSE  TRUE 
# 94  1481 

# Look at a few of them
diff_ea <- which(bisc$ea_key != inma$ea_key)
head(data.frame(mqtl     = bisc$mQTL[diff_ea],
                snp_bisc = bisc$snp_key[diff_ea], ea_bisc = bisc$ea_key[diff_ea],
                snp_inma = inma$snp_key[diff_ea], ea_inma = inma$ea_key[diff_ea],
                coef_m_inma = inma$coef_m[diff_ea]))

# mqtl        snp_bisc ea_bisc      snp_inma ea_inma coef_m_inma
# 1 cg00123548_19:57046007:C_T 19:57046007:C_T       C 19:57046007:_                  NA
# 2 cg00123548_19:57048240:C_T 19:57048240:C_T       C 19:57048240:_                  NA
# 3 cg00884093_18:53428905:G_T 18:53428905:G_T       G 18:53428905:_                  NA
# 4 cg00922073_13:28550668:A_G 13:28550668:A_G       A 13:28550668:_                  NA
# 5 cg00922073_13:28557205:A_C 13:28557205:A_C       A 13:28557205:_                  NA
# 6 cg01213563_11:10294571:C_T 11:10294571:C_T       T 11:10294571:_                  NA

miss_inma <- data.frame(mQTL    = bisc$mQTL[diff_ea],
                        snp_key = bisc$snp_key[diff_ea],
                        ea_key  = bisc$ea_key[diff_ea])
write.csv(miss_inma, "results/8_Maternal_mQTLs/INMA_94_mqtls_without_alleles.csv", row.names = FALSE)

#==============================================================================#----
# 4. Classification in each cohort                                             #----
#==============================================================================#----
classify <- function(pval_m, pval_c, p_thr = 1e-5) {
  sig_m <- !is.na(pval_m) & pval_m < p_thr
  sig_c <- !is.na(pval_c) & pval_c < p_thr
  ifelse(sig_m & !sig_c, "maternal",
         ifelse(sig_m & sig_c, "both",
                ifelse(!sig_m & sig_c, "fetal", "none")))
}
bisc$origin_adj <- classify(bisc$pval_m, bisc$pval_c)
inma$origin_adj <- classify(inma$pval_m, inma$pval_c)

table(bisc$origin_adj)                             # both 95, fetal 149, maternal 264, none 1,067
table(inma$origin_adj)                             # both 37, fetal 228, maternal 197, none 1,113 (Itziar)

#==============================================================================#----
# 5. Agreement between cohorts                                                 #----
#==============================================================================#----
# 5.1 Classification in BiSC (rows) vs INMA (columns)
table(BiSC = bisc$origin_adj, INMA = inma$origin_adj)
#            INMA
# BiSC       both fetal maternal none
# both       12     0        2   81
# fetal       3    21       39   86
# maternal    0     1        2  261
# none       22   206      154  685

# 5.2 Direction of the maternal and fetal effects (all candidates)
table(same_direction_m = sign(bisc$coef_m) == sign(inma$coef_m))   # FALSE: 1478 TRUE:3
table(same_direction_c = sign(bisc$coef_c) == sign(inma$coef_c))   # FALSE: 1397 TRUE: 84

# NOTE! The maternal effect has the opposite sign in INMA for 1,478 of the 1,481 mQTLs (only 3 agree)
# INMA's genotypes are almost certainly counting the other allele than the one in ea_key

ok <- !is.na(inma$coef_m)                          # the 1,481 tested in INMA

# 5.3 Correlation of the effects (complete cases)
cor(bisc$coef_m[ok], inma$coef_m[ok])              # strongly negative -> allele flip
#  -0.9173643 
cor(bisc$coef_c[ok], inma$coef_c[ok])
# -0.7388122 

# 5.4 Strength of association, regardless of sign: |z| in both cohorts
cor(abs(bisc$coef_m / bisc$se_m)[ok], abs(inma$coef_m / inma$se_m)[ok]) # 0.1782284 
cor(abs(bisc$coef_c / bisc$se_c)[ok], abs(inma$coef_c / inma$se_c)[ok]) #  0.02982876
cor(abs(bisc$coef_m[ok]), abs(inma$coef_m[ok])) # 0.4293553 

# 5.5 Same CpGs behind each cohort's maternal mQTLs?
cpg_mat_bisc <- unique(bisc$CpG[bisc$origin_adj == "maternal"])
cpg_mat_inma <- unique(inma$CpG[inma$origin_adj == "maternal"])
length(intersect(cpg_mat_bisc, cpg_mat_inma))      # of 20 (BiSC) and 22 (INMA)
# 6 

# Quick picture: maternal effects BiSC vs INMA
plot(bisc$coef_m[ok], inma$coef_m[ok], xlab = "BiSC coef_m", ylab = "INMA coef_m", pch = 16, cex = 0.5)
abline(h = 0, v = 0, lty = 2)

cand_keys <- readRDS("results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds")[, c("mQTL", "CpG", "snp_key", "ea_key")]
nrow(cand_keys)                                    # 1,575
write.csv(cand_keys, "results/8_Maternal_mQTLs/candidates_1575_keys_for_INMA.csv", row.names = FALSE)


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----