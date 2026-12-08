#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Exploratory, BiSC only. For each subset (mp, cp, m, c), keeps
# the TensorQTL trans mQTLs passing the suggestive (P <= 5e-8) and Bonferroni
# (P <= 1.2e-14) thresholds, and counts mQTLs, unique SNPs and unique CpGs at
# each threshold. The TensorQTL output already excludes cis pairs (SNP within
# 0.5 Mb of the CpG) and only contains associations with P <= 1e-5 (Step 2).
# Not used downstream: Step 4 starts again from the full TensorQTL output.
# Adapted from "05_mother_bonferroni" and "05_children_bonferroni" by Itziar & Nora.

# [INPUT]:
# - results/2_BiSC_mQTLs/{mp,cp,m,c}/trans_mqtls_nocis_{mp,cp,m,c}.tsv.gz
#   TensorQTL trans mQTLs, columns:
#   - variant_id   (e.g. 1:752721:A_G)
#   - phenotype_id (e.g. cg22261987)
#   - pval         (e.g. 2.496742e-15)
#   - b            (e.g. -0.5733591)
#   - b_se         (e.g. 0.06964336)
#   - af           (e.g. 0.8302107)

# [OUTPUT]:
# - results/3_Analyse_cohort_mQTLs/{mp,cp,m,c}/trans_mqtls_nocis_sugg_{mp,cp,m,c}.tsv.gz
#   suggestive mQTLs (same columns as the input)
# - results/3_Analyse_cohort_mQTLs/{mp,cp,m,c}/trans_mqtls_nocis_bn_{mp,cp,m,c}.tsv.gz
#   Bonferroni mQTLs (same columns as the input)
# - results/3_Analyse_cohort_mQTLs/summary_counts_bisc.csv
#   N mQTLs, unique SNPs and unique CpGs per subset and threshold (all, sugg, bn)

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(data.table)
source("script/00_functions.R")   # p_sugg, p_bonf, count_mqtls()

subsets <- c("mp", "cp", "m", "c")
dir_in  <- "results/2_BiSC_mQTLs"
dir_out <- "results/3_Analyse_cohort_mQTLs"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

cat("Suggestive threshold:", p_sugg, "\n")
cat("Bonferroni threshold:", p_bonf, "\n")

#==============================================================================#----
# SUGGESTIVE AND BONFERRONI mQTLs PER SUBSET                                   #----
#==============================================================================#----
summary_counts <- data.frame()

for (s in subsets) {
  cat("\n==== Subset:", s, "====\n")
  dir_out_s <- file.path(dir_out, s)
  dir.create(dir_out_s, recursive = TRUE, showWarnings = FALSE)

  # Load TensorQTL trans mQTLs
  mqtls <- fread(file.path(dir_in, s, paste0("trans_mqtls_nocis_", s, ".tsv.gz")))

  # Check: only autosomal SNPs (chromosome = text before the first ":" of variant_id)
  snp_chr <- sub(":.*", "", mqtls$variant_id)
  print(table(autosome = snp_chr %in% as.character(1:22)))   # expected: all TRUE

  # Suggestive and Bonferroni mQTLs
  sugg_df <- mqtls[mqtls$pval <= p_sugg, ]
  bn_df   <- mqtls[mqtls$pval <= p_bonf, ]

  fwrite(sugg_df, file.path(dir_out_s, paste0("trans_mqtls_nocis_sugg_", s, ".tsv.gz")), sep = "\t")
  fwrite(bn_df,   file.path(dir_out_s, paste0("trans_mqtls_nocis_bn_",   s, ".tsv.gz")), sep = "\t")

  # N mQTLs, unique SNPs (variant_id) and unique CpGs (phenotype_id) per threshold
  n_all  <- count_mqtls(mqtls,   paste0(s, " - all (P <= 1e-5)"))
  n_sugg <- count_mqtls(sugg_df, paste0(s, " - suggestive"))
  n_bn   <- count_mqtls(bn_df,   paste0(s, " - Bonferroni"))

  summary_counts <- rbind(summary_counts,
                          data.frame(subset = s, pval_set = "all",  t(n_all)),
                          data.frame(subset = s, pval_set = "sugg", t(n_sugg)),
                          data.frame(subset = s, pval_set = "bn",   t(n_bn)))
}

#==============================================================================#----
# SUMMARY TABLE                                                                #----
#==============================================================================#----
print(summary_counts)
write.csv(summary_counts, file.path(dir_out, "summary_counts_bisc.csv"), row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
