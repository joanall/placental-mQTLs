#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Characterisation of the CpGs of the true maternal mQTLs under
# every definition compared in script 9 (S0-S4), at the CpG level (one row per
# CpG), to support the choice of the final definition (applied in script 11):
#   1. CpG features from the EPIC annotation: gene region (Promoter = TSS1500,
#      TSS200, 5'UTR or 1stExon; Body; 3'UTR; Intergenic) and relation to CpG
#      island (Island, Shore, Shelf, OpenSea)
#   2. Per scenario, enrichment (Fisher's exact test, OR with 95% CI, BH within
#      feature and background) of the true maternal CpGs against three
#      backgrounds:
#        - EPIC   : all cg probes on the array
#        - mat    : CpGs of all maternal mQTLs (m or mp, suggestive)
#        - cand   : CpGs of the 1,575 candidates that are not true maternal
#                   in that scenario
#      In each test the true maternal CpGs are removed from the background.
#   3. Per scenario, hypo- or hypermethylation: direction of the maternal
#      adjusted effect (meta) of the minor allele, using one representative SNP
#      per CpG (lowest maternal meta P); tested against 50/50 (binomial) and
#      against promoter and island (Fisher). Consistency of direction across
#      the SNPs of a CpG.
# Strict scenarios have few CpGs (S2/S4: 15): report ORs with CIs, not only
# P-values; tests that cannot be computed (an empty level) are NA.
#
# INMA effects are flipped to the BiSC effect allele in script 8.

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds (script 9)
#   - results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds (script 1)
#   - IlluminaHumanMethylationEPICanno.ilm10b4.hg19

# [OUTPUT]: in results/8_Maternal_mQTLs/descr_scenarios_meta/:
#   - enrichment_scenarios_meta.csv      : OR, 95% CI, P, BH per scenario,
#                                          background and feature level
#   - direction_scenarios_meta.csv       : hypo/hyper CpGs by region and island,
#                                          per scenario
#   - direction_tests_scenarios_meta.csv : per scenario, N CpGs hyper/hypo,
#                                          binomial P, Fisher P (promoter,
#                                          island), CpGs with mixed directions
#   - cpg_features_scenarios_meta.xlsx   : CpG-level table, one sheet per scenario
#   - barplot_region_island_scenarios_meta.png, forest_enrichment_scenarios_meta.png,
#     barplot_direction_scenarios_meta.png

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

dir_out   <- "results/8_Maternal_mQTLs"
dir_descr <- file.path(dir_out, "descr_scenarios_meta")
dir.create(dir_descr, recursive = TRUE, showWarnings = FALSE)

# Colours (col_dnam_dir, col_scenario) come from 00_template_plot.R

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
res      <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs_scenarios.rds"))   # 1,575 candidates
features <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))          # all maternal mQTLs

# Scenarios: one classification column per scenario (origin_S*), from script 9
scen_cols  <- grep("^origin_S[0-9]", colnames(res), value = TRUE)
scen_names <- sub("^origin_", "", scen_cols)
scen_names
stopifnot(length(scen_names) > 0, all(substr(scen_names, 1, 2) %in% names(col_scenario)))
sapply(scen_cols, function(cl) sum(res[[cl]] == "maternal"))       # true maternal mQTLs per scenario

cpg_all <- unique(res$CpG)                                         # all candidate CpGs
cpg_mat <- unique(features$cpg)                                    # all maternal mQTL CpGs
stopifnot(all(cpg_all %in% cpg_mat))

#==============================================================================#----
# 1. CpG features from the EPIC annotation                                     #----
#==============================================================================#----
epic <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
epic <- epic[grepl("^cg", epic$Name), ]            # CpG probes only
# Non-CpG probes (ch.) among the maternal mQTL CpGs: removed from the background
sum(!cpg_mat %in% epic$Name)                       # 4 ch. probes
cpg_mat <- intersect(cpg_mat, epic$Name)
stopifnot(all(cpg_all %in% epic$Name))

# Gene region, one per CpG, priority Promoter > Body > 3'UTR > Intergenic
grp <- epic$UCSC_RefGene_Group
epic$cpg_region <- "Intergenic"
epic$cpg_region[grepl("3'UTR", grp)]                         <- "3'UTR"
epic$cpg_region[grepl("Body|ExonBnd", grp)]                  <- "Body"
epic$cpg_region[grepl("TSS1500|TSS200|5'UTR|1stExon", grp)]  <- "Promoter"
epic$cpg_region <- factor(epic$cpg_region, levels = c("Promoter", "Body", "3'UTR", "Intergenic"))

isl <- epic$Relation_to_Island
epic$cpg_island <- ifelse(isl %in% c("N_Shore", "S_Shore"), "Shore",
                          ifelse(isl %in% c("N_Shelf", "S_Shelf"), "Shelf", isl))
epic$cpg_island <- factor(epic$cpg_island, levels = c("Island", "Shore", "Shelf", "OpenSea"))
table(epic$cpg_region, useNA = "ifany"); table(epic$cpg_island, useNA = "ifany")

annot <- epic[, c("Name", "cpg_region", "cpg_island")]
rownames(annot) <- annot$Name

#==============================================================================#----
# 2. Functions used for every scenario                                         #----
#==============================================================================#----
# Fisher's exact test per level: set vs background (set removed from background)
enrich_feature <- function(cpg_set, cpg_bg, var, bg_name) {
  cpg_bg <- setdiff(cpg_bg, cpg_set)
  x_set  <- annot[cpg_set, var]
  x_bg   <- annot[cpg_bg, var]
  out <- do.call(rbind, lapply(levels(annot[[var]]), function(lev) {
    tab <- matrix(c(sum(x_set == lev), sum(x_set != lev),
                    sum(x_bg  == lev), sum(x_bg  != lev)), nrow = 2, byrow = TRUE)
    ft <- fisher.test(tab)
    data.frame(background = bg_name, feature = var, level = lev,
               n_set = tab[1, 1], pct_set = 100 * tab[1, 1] / length(x_set),
               n_bg  = tab[2, 1], pct_bg  = 100 * tab[2, 1] / length(x_bg),
               or = unname(ft$estimate), or_low = ft$conf.int[1], or_up = ft$conf.int[2],
               pval = ft$p.value)
  }))
  out$pval_bh <- p.adjust(out$pval, method = "BH")
  out
}

# Fisher's P for a 2 x 2 table, NA when a row or column is empty
fisher_p <- function(x, y) {
  tab <- table(x, y)
  if (nrow(tab) < 2 || ncol(tab) < 2) return(NA_real_)
  fisher.test(tab)$p.value
}

#==============================================================================#----
# 3. Enrichment and direction per scenario                                     #----
#==============================================================================#----
enr_list      <- list()
dir_tab_list  <- list()
dir_test_list <- list()
cpg_tab_list  <- list()

for (s in scen_names) {
  cat("\n==== Scenario:", s, "====\n")
  true_mat <- res[res[[paste0("origin_", s)]] == "maternal", ]
  cpg_true <- unique(true_mat$CpG)
  cpg_cand <- setdiff(cpg_all, cpg_true)           # candidate CpGs not true maternal in s
  cat("True maternal mQTLs:", nrow(true_mat), "| CpGs:", length(cpg_true), "\n")
  
  # 3.1 Enrichment against the three backgrounds
  backgrounds <- list(EPIC = epic$Name, mat = cpg_mat, cand = cpg_cand)
  enr_s <- do.call(rbind, lapply(names(backgrounds), function(bg) {
    rbind(enrich_feature(cpg_true, backgrounds[[bg]], "cpg_region", bg),
          enrich_feature(cpg_true, backgrounds[[bg]], "cpg_island", bg))
  }))
  enr_list[[s]] <- data.frame(scenario = s, enr_s)
  
  # 3.2 Direction of the minor allele. The maternal meta effect (meta_coef_mat)
  #     and the adjusted effect should mostly share the sign (meta_eaf_mat refers
  #     to ea_key)
  print(table(same_sign = sign(true_mat$meta_coef_mat) == sign(true_mat$coef_lm_mat), useNA = "ifany"))
  stopifnot(!anyNA(true_mat$meta_eaf_mat))
  true_mat$minor_sign <- ifelse(true_mat$meta_eaf_mat <= 0.5, 1, -1)
  true_mat$coef_minor <- true_mat$coef_lm_mat * true_mat$minor_sign
  true_mat$dir_minor  <- factor(ifelse(true_mat$coef_minor > 0, "Hyper", "Hypo"), levels = c("Hypo", "Hyper"))
  
  # Consistency within CpG: share of SNPs of each CpG with the majority direction
  cons <- tapply(as.character(true_mat$dir_minor), true_mat$CpG, function(x) max(table(x)) / length(x))
  
  # One representative SNP per CpG (lowest maternal meta P, as in script 11)
  rep_mat <- true_mat[order(true_mat$CpG, true_mat$pval_lm_mat), ]
  rep_mat <- rep_mat[!duplicated(rep_mat$CpG), ]
  stopifnot(nrow(rep_mat) == length(cpg_true))
  rep_mat$cpg_region      <- annot[rep_mat$CpG, "cpg_region"]
  rep_mat$cpg_island      <- annot[rep_mat$CpG, "cpg_island"]
  rep_mat$dir_consistency <- as.numeric(cons[rep_mat$CpG])
  print(table(rep_mat$dir_minor))
  
  # Tests: 50/50 (binomial), promoter vs rest and island vs rest (Fisher)
  n_hyper <- sum(rep_mat$dir_minor == "Hyper")
  dir_test_list[[s]] <- data.frame(
    scenario         = s,
    n_cpg            = nrow(rep_mat),
    n_hyper          = n_hyper,
    n_hypo           = nrow(rep_mat) - n_hyper,
    pval_binom       = binom.test(n_hyper, nrow(rep_mat), p = 0.5)$p.value,
    pval_promoter    = fisher_p(rep_mat$cpg_region == "Promoter", rep_mat$dir_minor),
    pval_island      = fisher_p(rep_mat$cpg_island == "Island",   rep_mat$dir_minor),
    n_cpg_mixed_dir  = sum(cons < 1))
  
  # Hypo / hyper by gene region and island (all levels, including empty ones)
  tab_region <- table(rep_mat$cpg_region, rep_mat$dir_minor)
  tab_island <- table(rep_mat$cpg_island, rep_mat$dir_minor)
  dir_tab_list[[s]] <- rbind(
    data.frame(scenario = s, feature = "cpg_region", level = rownames(tab_region),
               hypo = tab_region[, "Hypo"], hyper = tab_region[, "Hyper"]),
    data.frame(scenario = s, feature = "cpg_island", level = rownames(tab_island),
               hypo = tab_island[, "Hypo"], hyper = tab_island[, "Hyper"]))
  
  # CpG-level table
  cpg_tab_list[[s]] <- rep_mat[, intersect(c("CpG", "cpg_gene", "cpg_region", "cpg_island", "mQTL", "snp_key",
                                             "ea_key", "meta_eaf_mat", "coef_lm_mat", "coef_minor", "dir_minor",
                                             "dir_consistency", "pval_lm_mat", "coef_lm_fet", "pval_lm_fet",
                                             "snp_locus_mat", "snp_gene_mat"), colnames(rep_mat))]
}

enr      <- do.call(rbind, enr_list);      rownames(enr)      <- NULL
dir_tab  <- do.call(rbind, dir_tab_list);  rownames(dir_tab)  <- NULL
dir_test <- do.call(rbind, dir_test_list); rownames(dir_test) <- NULL
dir_test

write.csv(enr,      file.path(dir_descr, "enrichment_scenarios_meta.csv"),      row.names = FALSE)
write.csv(dir_tab,  file.path(dir_descr, "direction_scenarios_meta.csv"),       row.names = FALSE)
write.csv(dir_test, file.path(dir_descr, "direction_tests_scenarios_meta.csv"), row.names = FALSE)
writexl::write_xlsx(lapply(cpg_tab_list, function(d) { d$dir_minor <- as.character(d$dir_minor); d }),
                    file.path(dir_descr, "cpg_features_scenarios_meta.xlsx"))

#==============================================================================#----
# 4. Plots                                                                     #----
#==============================================================================#----
scen_short <- substr(scen_names, 1, 2)             # S0, S1, ... (colours, compact labels)
names(scen_short) <- scen_names

# 4.1 Barplot: proportion of CpGs per region / island, each scenario vs backgrounds
sets <- c(lapply(scen_names, function(s) unique(res$CpG[res[[paste0("origin_", s)]] == "maternal"])),
          list(cpg_mat, epic$Name))
names(sets) <- c(scen_names, "Maternal mQTL CpGs", "EPIC array")
prop_long <- do.call(rbind, lapply(c("cpg_region", "cpg_island"), function(var) {
  do.call(rbind, lapply(names(sets), function(nm) {
    tb <- table(annot[sets[[nm]], var])
    data.frame(feature = ifelse(var == "cpg_region", "Gene region", "Relation to CpG island"),
               set = nm, level = names(tb), pct = 100 * as.numeric(tb) / sum(tb),
               n = sum(tb))
  }))
}))
prop_long$set_lab <- paste0(prop_long$set, " (", prop_long$n, ")")
prop_long$set_lab <- factor(prop_long$set_lab, levels = rev(unique(prop_long$set_lab)))

plot_prop <- function(feat) {
  d <- prop_long[prop_long$feature == feat, ]
  d$level <- factor(d$level, levels = if (feat == "Gene region") levels(annot$cpg_region) else levels(annot$cpg_island))
  ggplot(d, aes(x = pct, y = set_lab, fill = level)) +
    geom_col(width = 0.7) +
    scale_fill_brewer(palette = "Set2", name = NULL) +
    labs(x = "% of CpGs", y = NULL, title = feat) +
    theme_classic() + theme(legend.position = "bottom")
}
p_prop <- plot_prop("Gene region") / plot_prop("Relation to CpG island")
save_plot(p_prop, file.path(dir_descr, "barplot_region_island_scenarios_meta.png"), width = 8, height = 8)

# 4.2 Forest plot of the enrichment ORs (log scale), scenarios side by side
enr$level_lab <- factor(enr$level, levels = rev(c(levels(annot$cpg_region), levels(annot$cpg_island))))
enr$background <- factor(enr$background, levels = c("EPIC", "mat", "cand"),
                         labels = c("vs EPIC array", "vs maternal mQTL CpGs", "vs other candidates"))
enr$scen_short <- factor(scen_short[enr$scenario], levels = scen_short)
enr_plot <- enr[is.finite(enr$or) & enr$or > 0, ]   # OR 0 or Inf when a cell is empty

n_cpg_lab <- paste0(dir_test$scenario, " (", dir_test$n_cpg, " CpGs)")
p_enr <- ggplot(enr_plot, aes(x = or, y = level_lab, colour = scen_short)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = pmax(or_low, 1e-2), xmax = pmin(or_up, 1e2)), height = 0,
                 position = position_dodge(width = 0.7)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.7)) +
  scale_x_log10() +
  scale_colour_manual(values = col_scenario, labels = setNames(n_cpg_lab, scen_short), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  facet_wrap(~ background, nrow = 1) +
  labs(x = "Odds ratio (95% CI, log scale)", y = NULL,
       title = "Enrichment of true maternal CpGs under each definition") +
  theme_classic() +
  theme(legend.position = "bottom")
save_plot(p_enr, file.path(dir_descr, "forest_enrichment_scenarios_meta.png"), width = 10, height = 5)

# 4.3 Barplot: hypo / hyper by gene region and island, one row per scenario
dir_long <- do.call(rbind, lapply(scen_names, function(s) {
  d <- cpg_tab_list[[s]]
  rbind(data.frame(scenario = s, feature = "Gene region",            level = as.character(d$cpg_region), dir = d$dir_minor),
        data.frame(scenario = s, feature = "Relation to CpG island", level = as.character(d$cpg_island), dir = d$dir_minor))
}))
dir_long$level    <- factor(dir_long$level, levels = c(levels(annot$cpg_region), levels(annot$cpg_island)))
dir_long$scenario <- factor(dir_long$scenario, levels = scen_names)
p_dir <- ggplot(dir_long, aes(x = level, fill = dir)) +
  geom_bar(width = 0.7) +
  facet_grid(scenario ~ feature, scales = "free", space = "free_x") +
  scale_fill_manual(values = c(Hypo = col_dnam_dir[["hypo"]], Hyper = col_dnam_dir[["hyper"]]), name = "Minor allele") +
  labs(x = NULL, y = "Number of CpGs",
       title = "Direction of the maternal effect (minor allele), one SNP per CpG") +
  theme_classic() +
  theme(strip.text.y = element_text(size = 7))
save_plot(p_dir, file.path(dir_descr, "barplot_direction_scenarios_meta.png"), width = 9, height = 9)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
