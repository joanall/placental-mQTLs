#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Compares definitions of true maternal on the meta-analysed
# mutually adjusted models (BiSC + INMA, script 8) of the 1,575 candidates.
#   1. Adds the characterisation of each candidate (script 1): genomic
#      features, SNP and CpG annotation, and its maternal mQTL meta-analysis
#      statistics (step 5; m when available, otherwise mp), prefix "meta_"
#   2. Classifies the candidates as maternal / both / fetal / none under five
#      definitions (scenarios), from the least to the most strict:
#        S0_mat1e5_fet1e5         maternal P < 1e-5, fetal P >= 1e-5
#        S1_fet005                maternal P < 1e-5, fetal P >= 0.05
#        S2_mat1e8_fet005         maternal P < 1e-8, fetal P >= 0.05
#        S3_fet005_consist        S1 + same direction in BiSC and INMA, Q P >= 0.05
#        S4_mat1e8_fet005_consist S2 + same direction in BiSC and INMA, Q P >= 0.05
#        S5_S4_ratio2             S4 + maternal effect >= 2 x fetal effect
#                                 (|coef_lm_mat| >= 2 |coef_lm_fet|, adjusted, meta)
#        S6_S4_beta02             S4 + maternal effect >= 0.2 SD of RNT DNAm per
#                                 effect allele (|coef_lm_mat| >= 0.2)
#        S7_S3_ratio2             S3 + maternal effect >= 2 x fetal effect
#        S8_S3_beta02             S3 + |coef_lm_mat| >= 0.2
#      maternal: maternal P < thr_mat and fetal P >= thr_fet (+ consistency
#                if required; failing it = "maternal_inconsistent"; + effect
#                size if required; failing it = "maternal_small_effect")
#      both:     maternal P < thr_mat and fetal P < thr_fet
#      fetal:    maternal P >= thr_mat and fetal P < 1e-5 (same in every
#                scenario, so the fetal class is comparable across S0-S4)
#      none:     otherwise
#   3. Summary per scenario and the S0 CpGs kept in each; table of all
#      candidates with one TRUE/FALSE column per scenario (maternal or not)
#   4. Plots to compare the scenarios: counts (A), CpGs kept (B), effect
#      scatter (C overview, D labelled), -log10 P scatter (E overview,
#      F labelled)
# Script 10 describes the true maternal CpGs of every scenario; the final
# definition is applied in script 11.
#
# INMA effects are flipped to the BiSC effect allele in script 8.

# [INPUT]:
# - Meta-analysed mutually adjusted models (script 8):
#   results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs.rds
# - mQTL table with genomic and effect features (script 1):
#   results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds

# [OUTPUT]:
# - Characterised candidates with one classification per scenario (origin_S*):
#   results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds
# - results/8_Maternal_mQTLs/true_maternal_scenarios_meta.xlsx
#   (sheets: scenarios, summary, cpg_kept)
# - results/8_Maternal_mQTLs/true_maternal_scenarios_mqtls_meta.xlsx
#   one row per mQTL: IDs (mQTL, CpG, SNP, rsID), annotation, meta-analysed
#   mutually adjusted statistics, one TRUE/FALSE column per scenario (TRUE =
#   classified as maternal) and n_scenarios (number of TRUE)
#   (sheets: all_candidates, maternal_any = maternal in at least one scenario)
# - in results/8_Maternal_mQTLs/plots_scenarios_meta/:
#   scenarios_counts_meta.png, scenarios_cpg_kept_meta.png,
#   scenarios_scatter_meta.png, scenarios_scatter_labelled_meta.pdf,
#   scenarios_pval_meta.png, scenarios_pval_labelled_meta.pdf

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
# 1. Add characterisation (as in script 5)                                     #----
#==============================================================================#----
# 1.1 mQTL meta-analysis statistics (step 5) get the prefix "meta_"
meta_stats <- paste0(rep(c("ea", "nea", "eaf", "coef", "se", "pval", "i2", "direction"), each = 3),
                     c("_m", "_mp", "_cp"))
colnames(features)[colnames(features) %in% meta_stats] <-
  paste0("meta_", colnames(features)[colnames(features) %in% meta_stats])

n_res <- nrow(res)
res   <- merge(res, features, by.x = "mQTL", by.y = "mqtl", all.x = TRUE)
stopifnot(nrow(res) == n_res, !anyNA(res$cpg))    # every candidate found in the features file

# 1.2 One effect allele and one other allele per mQTL (identical in m, mp, cp)
res$nea_key <- ifelse(!is.na(res$meta_nea_m),  res$meta_nea_m,
                      ifelse(!is.na(res$meta_nea_mp), res$meta_nea_mp, res$meta_nea_cp))
meta_ea <- ifelse(!is.na(res$meta_ea_m),  res$meta_ea_m,
                  ifelse(!is.na(res$meta_ea_mp), res$meta_ea_mp, res$meta_ea_cp))
stopifnot(all(meta_ea == res$ea_key))             # model allele = meta-analysis effect allele

# 1.3 Maternal mQTL meta-analysis statistics: m when available, otherwise mp
mat_from_m <- !is.na(res$meta_coef_m)
res$meta_mat_source    <- ifelse(mat_from_m, "m", "mp")
res$meta_coef_mat      <- ifelse(mat_from_m, res$meta_coef_m,      res$meta_coef_mp)
res$meta_se_mat        <- ifelse(mat_from_m, res$meta_se_m,        res$meta_se_mp)
res$meta_pval_mat      <- ifelse(mat_from_m, res$meta_pval_m,      res$meta_pval_mp)
res$meta_eaf_mat       <- ifelse(mat_from_m, res$meta_eaf_m,       res$meta_eaf_mp)
res$meta_i2_mat        <- ifelse(mat_from_m, res$meta_i2_m,        res$meta_i2_mp)
res$meta_direction_mat <- ifelse(mat_from_m, res$meta_direction_m, res$meta_direction_mp)
stopifnot(!anyNA(res$meta_coef_mat))
table(res$meta_mat_source)                         # m 1,481, mp 94

# 1.4 Remove the per-subset mQTL meta-analysis columns, except coef and P of
#     m, mp and cp (kept for the per-mQTL table, section 3.1)
meta_keep <- paste0("meta_", c("coef_m", "pval_m", "coef_mp", "pval_mp", "coef_cp", "pval_cp"))
res <- res[, !(colnames(res) %in% setdiff(paste0("meta_", meta_stats), meta_keep))]
stopifnot(all(c(meta_keep, "log2r_mp_cp", "SEL_test", "SEL_fin") %in% colnames(res)))
table(SEL_test = res$SEL_test, SEL_fin = res$SEL_fin)   # all candidates are SEL_test

res$mlogp_mat <- -log10(res$pval_lm_mat)
res$mlogp_fet <- -log10(res$pval_lm_fet)

#==============================================================================#----
# 2. Classification under each scenario                                        #----
#==============================================================================#----
scenarios <- data.frame(
  name       = c("S0_mat1e5_fet1e5", "S1_fet005", "S2_mat1e8_fet005",
                 "S3_fet005_consist", "S4_mat1e8_fet005_consist",
                 "S5_S4_ratio2", "S6_S4_beta02", "S7_S3_ratio2", "S8_S3_beta02"),
  thr_mat    = c(1e-5, 1e-5, 1e-8, 1e-5, 1e-8, 1e-8, 1e-8, 1e-5, 1e-5),
  thr_fet    = c(1e-5, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05),
  consistent = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
  ratio_min  = c(NA, NA, NA, NA, NA, 2, NA, 2, NA),     # |coef_lm_mat| >= ratio_min x |coef_lm_fet|
  beta_min   = c(NA, NA, NA, NA, NA, NA, 0.2, NA, 0.2)  # |coef_lm_mat| >= beta_min (SD per allele)
)

thr_fet_class <- 1e-5                                           # fetal class, all scenarios

# Single-cohort candidates (BiSC only, n_cohorts = 1; direction "+?" / "-?"):
# FALSE = they cannot be "consistent" (no replication), so they are
# maternal_inconsistent in S3/S4. They cannot reach S2/S4 anyway (maternal
# P >= 1e-8); with TRUE, those maternal in S1 would also be maternal in S3.
single_cohort_consistent <- FALSE
single_cohort <- res$n_cohorts == 1
table(single_cohort)                                            # TRUE 94
min(res$pval_lm_mat[single_cohort])                             # best BiSC maternal P (4.2e-07)
concordant <- res$direction_lm_mat %in% c("++", "--") |         # same direction, both cohorts
              (single_cohort_consistent & single_cohort)
homog      <- !is.na(res$q_pval_lm_mat) & res$q_pval_lm_mat >= 0.05

classify_scen <- function(thr_mat, thr_fet, consistent, ratio_min, beta_min) {
  p_m <- res$pval_lm_mat; p_f <- res$pval_lm_fet
  cl <- ifelse(p_m < thr_mat & p_f >= thr_fet, "maternal",
               ifelse(p_m < thr_mat & p_f <  thr_fet, "both",
                      ifelse(p_m >= thr_mat & p_f < thr_fet_class, "fetal", "none")))
  if (consistent) cl[cl == "maternal" & !(concordant & homog)] <- "maternal_inconsistent"
  # Effect size (adjusted, meta), applied after the P-value and consistency rules
  effect_ok <- rep(TRUE, nrow(res))
  if (!is.na(ratio_min)) effect_ok <- effect_ok & abs(res$coef_lm_mat) >= ratio_min * abs(res$coef_lm_fet)
  if (!is.na(beta_min))  effect_ok <- effect_ok & abs(res$coef_lm_mat) >= beta_min
  cl[cl == "maternal" & !effect_ok] <- "maternal_small_effect"
  cl
}

scen_names <- scenarios$name
scen_cols  <- paste0("origin_", scen_names)
for (i in seq_along(scen_names)) {
  res[[scen_cols[i]]] <- classify_scen(scenarios$thr_mat[i], scenarios$thr_fet[i], scenarios$consistent[i],
                                       scenarios$ratio_min[i], scenarios$beta_min[i])
}
# Checks: S5 and S6 are subsets of S4; S7 and S8 are subsets of S3
stopifnot(all(res$origin_S4_mat1e8_fet005_consist[res$origin_S5_S4_ratio2 == "maternal"] == "maternal"),
          all(res$origin_S4_mat1e8_fet005_consist[res$origin_S6_S4_beta02 == "maternal"] == "maternal"),
          all(res$origin_S3_fet005_consist[res$origin_S7_S3_ratio2 == "maternal"] == "maternal"),
          all(res$origin_S3_fet005_consist[res$origin_S8_S3_beta02 == "maternal"] == "maternal"))
# Effect sizes of the S4 true maternal mQTLs, to judge the effect rules
s4_mat <- res$origin_S4_mat1e8_fet005_consist == "maternal"
summary(abs(res$coef_lm_mat[s4_mat]))                           # |maternal effect|, SD per allele
summary(abs(res$coef_lm_mat[s4_mat]) / abs(res$coef_lm_fet[s4_mat]))   # maternal / fetal ratio
s3_mat <- res$origin_S3_fet005_consist == "maternal"
summary(abs(res$coef_lm_mat[s3_mat]))
summary(abs(res$coef_lm_mat[s3_mat]) / abs(res$coef_lm_fet[s3_mat]))
table(res$origin_S0_mat1e5_fet1e5)                 # both 410, fetal 168, maternal 785, none 212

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
# Before the fixed fetal threshold (fetal / none of S2 and S4 change; maternal,
# both and the CpG counts do not):
#                   scenario maternal both fetal none mat_inconsistent n_cpg n_snp n_locus n_lead cpg_from_S0
# 1         S0_mat1e5_fet1e5      785  410   168  212                0    76   672      64     68          76
# 2                S1_fet005      182 1013   168  212                0    51   158      48     50          51
# 3         S2_mat1e8_fet005       85  509    57  924                0    15    67      13     14          15
# 4        S3_fet005_consist      176 1013   168  212                6    48   153      45     47          48
# 5 S4_mat1e8_fet005_consist       84  509    57  924                1    15    66      13     14          15

# S0 true maternal CpGs kept in each scenario
cpg_keep <- data.frame(CpG = sort(cpg_s0))
for (s in scen_names) {
  cpg_keep[[s]] <- cpg_keep$CpG %in% res$CpG[res[[paste0("origin_", s)]] == "maternal"]
}
cpg_keep$cpg_gene <- res$cpg_gene[match(cpg_keep$CpG, res$CpG)]
colSums(cpg_keep[, scen_names])

writexl::write_xlsx(list(scenarios = scenarios, summary = scen_summary, cpg_kept = cpg_keep),
                    file.path(dir_out, "true_maternal_scenarios_meta.xlsx"))
saveRDS(res, file.path(dir_out, "meta_lm_cand_mat_mQTLs_scenarios.rds"))

#------------------------------------------------------------------------------#
# 3.1 Table of mQTLs with one TRUE/FALSE column per scenario                   #----
#------------------------------------------------------------------------------#
# One row per candidate mQTL; TRUE = classified as maternal in that scenario
# ("maternal_inconsistent" counts as FALSE)
tab_cols <- c("mQTL", "CpG", "cpg_chr", "cpg_pos", "cpg_gene",
              "snp_key", "snp_rs_mat", "snp_chr", "snp_pos", "snp_locus_mat", "snp_gene_mat",
              "mqtl_type", "ea_key", "nea_key", "n_cohorts",
              "coef_lm_mat", "se_lm_mat", "pval_lm_mat", "direction_lm_mat", "q_pval_lm_mat", "i2_lm_mat",
              "coef_lm_fet", "se_lm_fet", "pval_lm_fet", "direction_lm_fet", "q_pval_lm_fet", "i2_lm_fet",
              "meta_mat_source", "meta_coef_mat", "meta_pval_mat",
              # cohort-specific mutually adjusted models (allele ea_key; INMA flipped)
              "coef_lm_mat_bisc", "se_lm_mat_bisc", "pval_lm_mat_bisc",
              "coef_lm_fet_bisc", "se_lm_fet_bisc", "pval_lm_fet_bisc",
              "coef_lm_mat_inma", "se_lm_mat_inma", "pval_lm_mat_inma",
              "coef_lm_fet_inma", "se_lm_fet_inma", "pval_lm_fet_inma",
              # mQTL meta-analyses (GWAMA, step 5) and selection flags (script 1)
              "meta_coef_m", "meta_pval_m", "meta_coef_mp", "meta_pval_mp",
              "meta_coef_cp", "meta_pval_cp", "log2r_mp_cp", "SEL_test", "SEL_fin")
print(setdiff(tab_cols, colnames(res)))            # expected: character(0); missing columns are skipped
tab_mqtl <- res[, intersect(tab_cols, colnames(res))]
colnames(tab_mqtl) <- sub("^meta_(coef|pval)_(m|mp|cp)$", "\\1_\\2", colnames(tab_mqtl))   # coef_mp, pval_mp, ...
tab_mqtl$single_cohort <- res$n_cohorts == 1

for (s in scen_names) {
  tab_mqtl[[s]] <- res[[paste0("origin_", s)]] == "maternal"
}
tab_mqtl$n_scenarios <- rowSums(tab_mqtl[, scen_names])

# Most robust first: maternal in more scenarios, then smaller maternal P
tab_mqtl <- tab_mqtl[order(-tab_mqtl$n_scenarios, tab_mqtl$pval_lm_mat), ]
rownames(tab_mqtl) <- NULL

# Checks: TRUE counts match the summary table; one row per candidate
stopifnot(nrow(tab_mqtl) == nrow(res),
          all(colSums(tab_mqtl[, scen_names]) == scen_summary$maternal))
colSums(tab_mqtl[, scen_names])
table(tab_mqtl$n_scenarios)

# Single-cohort candidates per scenario (maternal in S0/S1, never in S2-S4 with
# single_cohort_consistent = FALSE)
colSums(tab_mqtl[tab_mqtl$single_cohort, scen_names])

writexl::write_xlsx(list(all_candidates = tab_mqtl,
                         maternal_any   = tab_mqtl[tab_mqtl$n_scenarios > 0, ]),
                    file.path(dir_out, "true_maternal_scenarios_mqtls_meta.xlsx"))

#==============================================================================#----
# 4. Plots to compare the scenarios                                            #----
#==============================================================================#----
# 4.1 A. Counts per scenario: mQTLs, CpGs and loci classified as maternal
scen_counts <- do.call(rbind, lapply(seq_along(scen_cols), function(i) {
  tm <- res[res[[scen_cols[i]]] == "maternal", ]
  data.frame(scenario = scen_names[i],
             measure  = c("mQTLs", "CpGs", "Loci"),
             n        = c(nrow(tm), length(unique(tm$CpG)), length(unique(tm$snp_locus_mat))))
}))
scen_counts$scenario <- factor(scen_counts$scenario, levels = rev(scen_names))
scen_counts$measure  <- factor(scen_counts$measure, levels = c("mQTLs", "CpGs", "Loci"))

p_scen <- ggplot(scen_counts, aes(x = n, y = scenario)) +
  geom_col(fill = col_mat, width = 0.7) +
  geom_text(aes(label = n), hjust = -0.2, size = 3) +
  facet_wrap(~ measure, scales = "free_x") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Number classified as true maternal", y = NULL,
       title = "True maternal mQTLs under stricter definitions",
       subtitle = "S0: maternal P < 1e-5, fetal P >= 1e-5 · S1: fetal P >= 0.05 · S2: + maternal P < 1e-8 ·\nS3 / S4: S1 / S2 + same direction in BiSC and INMA and Q P >= 0.05") +
  theme_classic() +
  theme(plot.subtitle = element_text(size = 8))
save_plot(p_scen, file.path(dir_plots, "scenarios_counts_meta.png"), width = 9, height = 4.5)

# 4.2 B. Which of the S0 true maternal CpGs survive each scenario
keep_long <- do.call(rbind, lapply(seq_along(scen_cols), function(i) {
  data.frame(CpG = cpg_s0, scenario = scen_names[i],
             kept = cpg_s0 %in% res$CpG[res[[scen_cols[i]]] == "maternal"])
}))
n_kept  <- tapply(keep_long$kept, keep_long$CpG, sum)         # scenarios survived per CpG
gene_s0 <- sub("[;:].*", "", res$cpg_gene[match(cpg_s0, res$CpG)])
cpg_lab <- setNames(paste0(cpg_s0, ifelse(is.na(gene_s0) | gene_s0 == "", "", paste0(" (", gene_s0, ")"))), cpg_s0)

keep_long$cpg_lab  <- factor(cpg_lab[keep_long$CpG], levels = cpg_lab[names(sort(n_kept))])   # most robust on top
keep_long$scenario <- factor(keep_long$scenario, levels = scen_names)
keep_long$kept     <- factor(ifelse(keep_long$kept, "Maternal", "Not maternal"),
                             levels = c("Maternal", "Not maternal"))

p_keep <- ggplot(keep_long, aes(x = scenario, y = cpg_lab, fill = kept)) +
  geom_tile(colour = "white") +
  scale_fill_manual(values = c(Maternal = col_mat, `Not maternal` = "#E5E5E5"), name = NULL) +
  labs(x = NULL, y = NULL,
       title = sprintf("S0 true maternal CpGs (%d) under each definition", length(cpg_s0))) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6), axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid = element_blank(), legend.position = "top")
save_plot(p_keep, file.path(dir_plots, "scenarios_cpg_kept_meta.png"),
          width = 6, height = max(6, 0.13 * length(cpg_s0) + 2))
table(n_kept)                                      # CpGs by number of scenarios they survive

# 4.3 Long format for the scatter plots: one row per candidate x scenario
scen_long <- do.call(rbind, lapply(seq_along(scen_cols), function(i) {
  data.frame(mQTL = res$mQTL, CpG = res$CpG,
             coef_lm_mat = res$coef_lm_mat, coef_lm_fet = res$coef_lm_fet,
             pval_lm_mat = res$pval_lm_mat,
             mlogp_mat = res$mlogp_mat, mlogp_fet = res$mlogp_fet,
             scenario = scen_names[i], class = res[[scen_cols[i]]])
}))
scen_long$scenario <- factor(scen_long$scenario, levels = scen_names)
scen_long$class    <- factor(scen_long$class, levels = cls_levels)
scen_long <- scen_long[order(scen_long$class != "none"), ]          # "none" drawn first, behind

n_lab <- sapply(scen_names, function(s) {
  d <- scen_long[scen_long$scenario == s & scen_long$class == "maternal", ]
  sprintf("%s\n%d mQTLs, %d CpGs", s, nrow(d), length(unique(d$CpG)))
})
scen_long$panel <- factor(n_lab[as.character(scen_long$scenario)], levels = n_lab)
scen_thr <- scenarios
scen_thr$panel <- factor(n_lab[scen_thr$name], levels = n_lab)

# Labels: one per true maternal CpG of a scenario (its strongest SNP), gene of the CpG
get_labels <- function(d) {
  tm  <- d[d$class == "maternal", ]
  tm  <- tm[order(tm$CpG, tm$pval_lm_mat), ]
  lab <- tm[!duplicated(tm$CpG), ]
  g   <- sub("[;:].*", "", res$cpg_gene[match(lab$CpG, res$CpG)])
  lab$label <- ifelse(is.na(g) | g == "", lab$CpG, g)
  lab
}

# 4.4 C. Effect scatter, one panel per scenario
p_scen_scatter <- ggplot(scen_long, aes(x = coef_lm_mat, y = coef_lm_fet, colour = class)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 0.7, alpha = 0.7) +
  # Effect-size rules of S5 (|maternal| = 2 x |fetal|) and S6 (|maternal| = 0.2)
  geom_abline(data = scen_thr[!is.na(scen_thr$ratio_min), ], aes(slope = 1 / ratio_min, intercept = 0),
              linetype = "dotted", colour = "grey30") +
  geom_abline(data = scen_thr[!is.na(scen_thr$ratio_min), ], aes(slope = -1 / ratio_min, intercept = 0),
              linetype = "dotted", colour = "grey30") +
  geom_vline(data = scen_thr[!is.na(scen_thr$beta_min), ], aes(xintercept = beta_min),
             linetype = "dotted", colour = "grey30") +
  geom_vline(data = scen_thr[!is.na(scen_thr$beta_min), ], aes(xintercept = -beta_min),
             linetype = "dotted", colour = "grey30") +
  facet_wrap(~ panel, ncol = 3) +
  scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
  labs(x = "Maternal effect, adjusted for fetal genotype (meta)",
       y = "Fetal effect, adjusted for maternal genotype (meta)",
       title = "Classification of the 1,575 candidates under each definition") +
  theme_classic() +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))
save_plot(p_scen_scatter, file.path(dir_plots, "scenarios_scatter_meta.png"), width = 10, height = 10)

# 4.5 D. Labelled effect scatter, one page per scenario
plot_scen_labelled <- function(s) {
  d   <- scen_long[scen_long$scenario == s, ]
  lab <- get_labels(d)
  ggplot(d, aes(x = coef_lm_mat, y = coef_lm_fet, colour = class)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(size = 1, alpha = 0.6) +
    geom_point(data = lab, size = 2, shape = 21, fill = col_mat, colour = "black", stroke = 0.3) +
    geom_text_repel(data = lab, aes(label = label), colour = "black", size = 2.5,
                    max.overlaps = 30, min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
    labs(x = "Maternal effect, adjusted for fetal genotype (meta)",
         y = "Fetal effect, adjusted for maternal genotype (meta)",
         title = sub("\n", ": ", n_lab[s]),
         subtitle = "Labels: one per true maternal CpG (its strongest SNP), gene of the CpG") +
    theme_classic() +
    theme(legend.position = "bottom")
}
pdf(file.path(dir_plots, "scenarios_scatter_labelled_meta.pdf"), width = 9, height = 7.5)
for (s in scen_names) print(plot_scen_labelled(s))
dev.off()

# 4.6 E. -log10 P scatter, one panel per scenario, with its thresholds
p_scen_pval <- ggplot(scen_long, aes(x = mlogp_mat, y = mlogp_fet, colour = class)) +
  geom_vline(data = scen_thr, aes(xintercept = -log10(thr_mat)), linetype = "dashed", colour = "grey40") +
  geom_hline(data = scen_thr, aes(yintercept = -log10(thr_fet)), linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.7, alpha = 0.7) +
  facet_wrap(~ panel, ncol = 3) +
  scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
  labs(x = expression(-log[10]~P~"maternal (adjusted, meta)"),
       y = expression(-log[10]~P~"fetal (adjusted, meta)"),
       title = "Maternal vs fetal adjusted P-values under each definition",
       subtitle = "Dashed: maternal P threshold (vertical) and fetal P threshold (horizontal) of each scenario") +
  theme_classic() +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))
save_plot(p_scen_pval, file.path(dir_plots, "scenarios_pval_meta.png"), width = 10, height = 10)

# 4.7 F. Labelled -log10 P scatter, one page per scenario
plot_scen_pval_labelled <- function(s) {
  d   <- scen_long[scen_long$scenario == s, ]
  thr <- scen_thr[scen_thr$name == s, ]
  lab <- get_labels(d)
  ggplot(d, aes(x = mlogp_mat, y = mlogp_fet, colour = class)) +
    geom_vline(xintercept = -log10(thr$thr_mat), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(thr$thr_fet), linetype = "dashed", colour = "grey40") +
    geom_point(size = 1, alpha = 0.6) +
    geom_point(data = lab, size = 2, shape = 21, fill = col_mat, colour = "black", stroke = 0.3) +
    geom_text_repel(data = lab, aes(label = label), colour = "black", size = 2.5,
                    max.overlaps = 30, min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = col_class, drop = FALSE, name = NULL) +
    labs(x = expression(-log[10]~P~"maternal (adjusted, meta)"),
         y = expression(-log[10]~P~"fetal (adjusted, meta)"),
         title = sub("\n", ": ", n_lab[s]),
         subtitle = sprintf("Maternal P < %g; fetal P >= %g%s", thr$thr_mat, thr$thr_fet,
                            paste0(ifelse(thr$consistent, "; same direction in both cohorts, Q P >= 0.05", ""),
                                   ifelse(!is.na(thr$ratio_min), sprintf("; |maternal| >= %g x |fetal|", thr$ratio_min), ""),
                                   ifelse(!is.na(thr$beta_min),  sprintf("; |maternal| >= %g", thr$beta_min), "")))) +
    theme_classic() +
    theme(legend.position = "bottom")
}
pdf(file.path(dir_plots, "scenarios_pval_labelled_meta.pdf"), width = 9, height = 7.5)
for (s in scen_names) print(plot_scen_pval_labelled(s))
dev.off()

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----