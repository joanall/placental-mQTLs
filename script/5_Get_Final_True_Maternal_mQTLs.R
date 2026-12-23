



# [INPUT]:
# - Meta-analysed mutually adjusted models (script 8):
#   results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs.rds


# [OUTPUT]:


#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
library(ggplot2)
library(ggrepel)

dir_out   <- "results/8_Maternal_mQTLs"
dir_plots <- file.path(dir_out, "plots_scenarios_meta")
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)

# Colours (col_mat, col_fet, col_class) come from 00_template_plot.R
cls_levels <- names(col_class)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
res      <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs.rds"))       # 1,575
features <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))
stopifnot(all(c("coef_lm_mat_bisc", "coef_lm_mat_inma") %in% colnames(res)))   # cohort columns (script 8)


#==============================================================================#----
# 3. Summary per scenario                                                      #----
#==============================================================================#----

#==============================================================================#----
# 3. Summary per scenario                                                      #----
#==============================================================================#----
cpg_s0 <- unique(res$CpG[res$origin_S0_mat1e5_fet1e5 == "maternal"])
scen_summary <- do.call(rbind, lapply(scen_names, function(s) {
  cl <- res[[paste0("origin_", s)]]
  tm <- res[cl == "maternal", ]
  data.frame(scenario         = s,
             maternal         = nrow(tm),
             both             = sum(cl == "both"),
             fetal            = sum(cl == "fetal"),
             none             = sum(cl == "none"),
             mat_inconsistent = sum(cl == "maternal_inconsistent"),
             mat_small_effect = sum(cl == "maternal_small_effect"),
             n_cpg            = length(unique(tm$CpG)),
             n_snp            = length(unique(tm$snp_key)),
             n_locus          = length(unique(tm$snp_locus_mat)),
             n_lead           = length(unique(na.omit(tm$snp_lead_mat))),
             cpg_from_S0      = sum(unique(tm$CpG) %in% cpg_s0))
}))
scen_summary


#==============================================================================#----
# 2. Save                                                                      #----
#==============================================================================#----
true_mat_meta <- res[is_mat, ]
saveRDS(res,           file.path(dir_final, "meta_lm_cand_mat_mQTLs_class.rds"))
saveRDS(true_mat_meta, file.path(dir_final, "true_mat_mqtls_meta.rds"))
# Main definition: also in results/8_Maternal_mQTLs/, read by step 9
if (scenario_final == scenario_main) {
  saveRDS(res,           file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))
  saveRDS(true_mat_meta, file.path(dir_out, "true_mat_mqtls_meta.rds"))
}

c(n_mqtl  = nrow(true_mat_meta),
  n_cpg   = length(unique(true_mat_meta$CpG)),
  n_snp   = length(unique(true_mat_meta$snp_key)),
  n_locus = length(unique(true_mat_meta$snp_locus_mat)),
  n_lead  = length(unique(na.omit(true_mat_meta$snp_lead_mat))))
# S4: n_mqtl 84, n_cpg 15, n_snp 66, n_locus 13, n_lead 14 

# 2.1 Table of mQTLs (all SNPs), sorted by CpG and maternal P
final_cols <- c("mQTL", "CpG", "cpg_gene", "snp_key", "snp_rs_mat", "ea_key",
                "snp_locus_mat", "snp_lead_mat", "snp_gene_mat", "mqtl_type",
                "coef_lm_mat", "se_lm_mat", "pval_lm_mat",
                "coef_lm_fet", "se_lm_fet", "pval_lm_fet",
                "direction_lm_mat", "q_pval_lm_mat", "i2_lm_mat", "n_cohorts")
tab_mqtl <- true_mat_meta[, intersect(final_cols, colnames(true_mat_meta))]
tab_mqtl <- tab_mqtl[order(tab_mqtl$CpG, tab_mqtl$pval_lm_mat), ]

# 2.2 Table of CpGs: one row per CpG, with its strongest SNP
tab_cpg <- tab_mqtl[!duplicated(tab_mqtl$CpG), ]
tab_cpg$n_mqtl  <- as.vector(table(tab_mqtl$CpG)[tab_cpg$CpG])
tab_cpg$n_locus <- as.vector(tapply(tab_mqtl$snp_locus_mat, tab_mqtl$CpG,
                                    function(x) length(unique(x)))[tab_cpg$CpG])
tab_cpg <- tab_cpg[order(tab_cpg$pval_lm_mat), ]
colnames(tab_cpg)[colnames(tab_cpg) == "snp_key"] <- "snp_key_top"

writexl::write_xlsx(list(mqtls = tab_mqtl, cpgs = tab_cpg),
                    file.path(dir_final, "true_maternal_final_meta.xlsx"))
