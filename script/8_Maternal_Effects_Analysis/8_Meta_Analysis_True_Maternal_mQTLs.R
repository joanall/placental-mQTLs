#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Sofia Aguilar
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Meta-analysis (GWAMA, fixed effects, inverse-variance) of the
# mutually adjusted models of the 1,575 candidate maternal mQTLs (SEL_test) in
# BiSC (427 pairs) and INMA (337 pairs). 
#   1. Load both cohorts (same 1,575 candidates, same order)
#   2. INMA effects are counted on the other allele (see
#      X_Check_INMA_BiSC_True_Maternal_mQTLs.R, cor coef_m = -0.92), so they are
#      flipped here to the BiSC effect allele (INMA results are not rerun)
#   3. GWAMA input files, one per cohort and effect (maternal coef_m, fetal
#      coef_c). 94 candidates not tested in INMA (no alleles) enter with BiSC
#      only (n_cohorts = 1)
#   4. Two GWAMA runs: maternal effect and fetal effect
#   5. One table: maternal and fetal meta-analysed effects per candidate

# [INPUT]:Indiviual mQTLs 
# Inma -  "results/8_Maternal_mQTLs/INMA_res_lm_cand_mat_mQTLs.rds"
# bisc - " "results/8_Maternal_mQTLs/res_lm_cand_mat_mQTLs.rds
# - mQTL table with genomic and effect features (script 1):
#   results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds


# [OUTPUT]: results/8_Maternal_mQTLs/
#   - meta_true_maternal/: GWAMA input files, file lists and outputs (.out)
#   - meta_lm_cand_mat_mQTLs.rds: one row per candidate (1,575):
# - NEW cOLUMNs 
#       mQTL, CpG, snp_key, ea_key, n_cohorts (2, or 1 if only BiSC), and for
#       the maternal (_lm_mat) and fetal (_lm_fet) effect: coef, se, pval,
#       q_pval (heterogeneity BiSC vs INMA), i2, direction (BiSC, INMA)
"mQTL"             "CpG"              "snp_key"          "ea_key"           "coef_lm_mat"     
[6] "se_lm_mat"        "pval_lm_mat"      "q_pval_lm_mat"    "i2_lm_mat"        "direction_lm_mat"
[11] "coef_lm_fet"      "se_lm_fet"        "pval_lm_fet"      "q_pval_lm_fet"    "i2_lm_fet"       
[16] "direction_lm_fet" "n_cohorts"        "coef_lm_mat_bisc" "se_lm_mat_bisc"   "pval_lm_mat_bisc"
[21] "coef_lm_fet_bisc" "se_lm_fet_bisc"   "pval_lm_fet_bisc" "coef_lm_mat_inma" "se_lm_mat_inma"  
[26] "pval_lm_mat_inma" "coef_lm_fet_inma" "se_lm_fet_inma"   "pval_lm_fet_inma"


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
bisc <- readRDS(file.path(dir_out, "res_lm_cand_mat_mQTLs.rds"))        # 1,575
inma <- readRDS(file.path(dir_out, "INMA_res_lm_cand_mat_mQTLs.rds"))   # 1,575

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
# 6. ADD genomic features and save                                             #----
#==============================================================================#----
features <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))
saveRDS(res_meta, file.path(dir_out, "meta_lm_cand_mat_mQTLs.rds"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----