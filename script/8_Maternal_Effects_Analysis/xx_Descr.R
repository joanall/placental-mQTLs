#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Characterisation of the CpGs of the meta-analysed true maternal
# mQTLs (script 10), at the CpG level (one row per CpG):
#   1. CpG features from the EPIC annotation: gene region (Promoter = TSS1500,
#      TSS200, 5'UTR or 1stExon; Body; 3'UTR; Intergenic) and relation to CpG
#      island (Island, Shore, Shelf, OpenSea)
#   2. Enrichment (Fisher's exact test, OR with 95% CI, BH within comparison)
#      of the true maternal CpGs against three backgrounds:
#        - EPIC   : all cg probes on the array
#        - mat    : CpGs of all maternal mQTLs (m or mp, suggestive)
#        - cand   : CpGs of the 1,575 candidates that were not true maternal
#      In each test the true maternal CpGs are removed from the background.
#   3. Hypo- or hypermethylation: direction of the maternal adjusted effect
#      (meta) of the minor allele, using one representative SNP per CpG (lowest
#      maternal meta P); tested against 50/50 (binomial) and against region
#      and island (Fisher). Consistency of direction across the SNPs of a CpG.
# With 76 CpGs power is limited: report ORs with CIs, not only P-values.
#
# PROVISIONAL until Itziar sends corrected INMA results (see script 9).

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_class.rds (script 10)
#   - results/8_Maternal_mQTLs/mqtl_meta_effect_features.rds (script 1)
#   - IlluminaHumanMethylationEPICanno.ilm10b4.hg19

# [OUTPUT]: in results/8_Maternal_mQTLs/descr_true_maternal_meta/:
#   - cpg_features_true_maternal_meta.csv : CpG-level table (features, direction)
#   - enrichment_true_maternal_meta.csv   : OR, 95% CI, P, BH per feature level
#   - direction_true_maternal_meta.csv    : hypo/hyper by region and island
#   - barplot_region_island_meta.png, forest_enrichment_meta.png,
#     barplot_direction_meta.png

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
dir_descr <- file.path(dir_out, "descr_true_maternal_meta")
dir.create(dir_descr, recursive = TRUE, showWarnings = FALSE)

col_mat <- unname(col_mqtl_type_mp)[length(col_mqtl_type_mp)]
col_fet <- unname(col_mqtl_type_cp)[length(col_mqtl_type_cp)]

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
res      <- readRDS(file.path(dir_out, "meta_lm_cand_mat_mQTLs_class.rds"))   # 1,575 candidates
features <- readRDS(file.path(dir_out, "mqtl_meta_effect_features.rds"))      # all maternal mQTLs
table(res$origin_meta)                             # maternal 785

true_mat <- res[res$origin_meta == "maternal", ]

cpg_true <- unique(true_mat$CpG)                                   # 76
cpg_cand <- setdiff(unique(res$CpG), cpg_true)                     # other candidate CpGs
cpg_mat  <- unique(features$cpg)                                   # all maternal mQTL CpGs
length(cpg_true); length(cpg_cand); length(cpg_mat)
stopifnot(all(cpg_true %in% cpg_mat))

#==============================================================================#----
# 1. CpG features from the EPIC annotation                                     #----
#==============================================================================#----
epic <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
epic <- epic[grepl("^cg", epic$Name), ]            # CpG probes only
# Non-CpG probes (ch.) among the maternal mQTL CpGs: removed from the background
sum(!cpg_mat %in% epic$Name)                       # 4 ch. probes
cpg_mat <- intersect(cpg_mat, epic$Name)
stopifnot(all(cpg_true %in% epic$Name), all(cpg_cand %in% epic$Name))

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
# 2. Enrichment of the true maternal CpGs                                      #----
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

backgrounds <- list(EPIC = epic$Name, mat = cpg_mat, cand = cpg_cand)
enr <- do.call(rbind, lapply(names(backgrounds), function(bg) {
  rbind(enrich_feature(cpg_true, backgrounds[[bg]], "cpg_region", bg),
        enrich_feature(cpg_true, backgrounds[[bg]], "cpg_island", bg))
}))
enr[, c("background", "level", "n_set", "pct_set", "pct_bg", "or", "or_low", "or_up", "pval", "pval_bh")]
write.csv(enr, file.path(dir_descr, "enrichment_true_maternal_meta.csv"), row.names = FALSE)

# 2.1 Barplot: proportion of CpGs per region / island, true maternal vs backgrounds
sets <- list(`True maternal` = cpg_true, `Other candidates` = cpg_cand,
             `Maternal mQTL CpGs` = cpg_mat, `EPIC array` = epic$Name)
prop_long <- do.call(rbind, lapply(c("cpg_region", "cpg_island"), function(var) {
  do.call(rbind, lapply(names(sets), function(nm) {
    tb <- table(annot[sets[[nm]], var])
    data.frame(feature = ifelse(var == "cpg_region", "Gene region", "Relation to CpG island"),
               set = nm, level = names(tb), pct = 100 * as.numeric(tb) / sum(tb),
               n = sum(tb))
  }))
}))
prop_long$set <- factor(prop_long$set, levels = rev(names(sets)))
prop_long$set_lab <- paste0(prop_long$set, " (", prop_long$n, ")")
prop_long$set_lab <- factor(prop_long$set_lab, levels = unique(prop_long$set_lab[order(prop_long$set)]))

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
save_plot(p_prop, file.path(dir_descr, "barplot_region_island_meta.png"), width = 7, height = 6)

# 2.2 Forest plot of the enrichment ORs (log scale)
enr$level_lab <- factor(paste0(enr$level, ifelse(enr$feature == "cpg_region", "", " ")),
                        levels = rev(unique(paste0(enr$level, ifelse(enr$feature == "cpg_region", "", " ")))))
enr$background <- factor(enr$background, levels = c("EPIC", "mat", "cand"),
                         labels = c("vs EPIC array", "vs maternal mQTL CpGs", "vs other candidates"))
enr_plot <- enr[is.finite(enr$or) & enr$or > 0, ]   # OR 0 or Inf when a cell is empty

p_enr <- ggplot(enr_plot, aes(x = or, y = level_lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = pmax(or_low, 1e-2), xmax = pmin(or_up, 1e2)), height = 0, colour = col_mat) +
  geom_point(size = 2, colour = col_mat) +
  scale_x_log10() +
  facet_wrap(~ background, nrow = 1) +
  labs(x = "Odds ratio (95% CI, log scale)", y = NULL,
       title = "Enrichment of true maternal CpGs (n = 76)") +
  theme_classic()
save_plot(p_enr, file.path(dir_descr, "forest_enrichment_meta.png"), width = 9, height = 3.5)

#==============================================================================#----
# 3. Hypo- or hypermethylation                                                 #----
#==============================================================================#----
# 3.1 Effect allele frequency: meta_eaf_mat must refer to ea_key
#     (check: maternal meta effect and adjusted effect have the same sign)
sum(is.na(true_mat$meta_eaf_mat))
table(same_sign = sign(true_mat$meta_coef_mat) == sign(true_mat$coef_lm_mat), useNA = "ifany")   # mostly TRUE

# Effect of the minor allele: change the sign where the effect allele is the major allele
true_mat$minor_sign <- ifelse(true_mat$meta_eaf_mat <= 0.5, 1, -1)
true_mat$coef_minor <- true_mat$coef_lm_mat * true_mat$minor_sign
true_mat$dir_minor  <- ifelse(true_mat$coef_minor > 0, "Hyper", "Hypo")
table(true_mat$dir_minor, useNA = "ifany")         # mQTL level (SNPs in LD, descriptive only)
# Hyper  Hypo 
# 153   632 

# 3.2 Consistency within CpG: share of SNPs of each CpG with the majority direction
cons <- tapply(true_mat$dir_minor, true_mat$CpG, function(x) max(table(x)) / length(x))
summary(cons)
sum(cons < 1)                                      # CpGs with SNPs of opposite direction

# 3.3 One representative per CpG (lowest maternal meta P, as script 11)
rep_mat <- true_mat[order(true_mat$CpG, true_mat$pval_lm_mat), ]
rep_mat <- rep_mat[!duplicated(rep_mat$CpG), ]
stopifnot(nrow(rep_mat) == length(cpg_true))
rep_mat$cpg_region <- annot[rep_mat$CpG, "cpg_region"]
rep_mat$cpg_island <- annot[rep_mat$CpG, "cpg_island"]
rep_mat$dir_consistency <- as.numeric(cons[rep_mat$CpG])

table(rep_mat$dir_minor)

binom.test(sum(rep_mat$dir_minor == "Hyper"), nrow(rep_mat), p = 0.5)   # skew from 50/50?

# Direction by gene region and island
tab_region <- table(rep_mat$cpg_region, rep_mat$dir_minor); tab_region
tab_island <- table(rep_mat$cpg_island, rep_mat$dir_minor); tab_island
fisher.test(table(rep_mat$cpg_region == "Promoter", rep_mat$dir_minor))  # promoter vs rest
fisher.test(table(rep_mat$cpg_island == "Island",   rep_mat$dir_minor))  # island vs rest

dir_tab <- rbind(data.frame(feature = "cpg_region", level = rownames(tab_region),
                            hypo = tab_region[, "Hypo"], hyper = tab_region[, "Hyper"]),
                 data.frame(feature = "cpg_island", level = rownames(tab_island),
                            hypo = tab_island[, "Hypo"], hyper = tab_island[, "Hyper"]))
write.csv(dir_tab, file.path(dir_descr, "direction_true_maternal_meta.csv"), row.names = FALSE)

# 3.4 Barplot: hypo / hyper by gene region and island
dir_long <- rbind(data.frame(feature = "Gene region", level = as.character(rep_mat$cpg_region), dir = rep_mat$dir_minor),
                  data.frame(feature = "Relation to CpG island", level = as.character(rep_mat$cpg_island), dir = rep_mat$dir_minor))
dir_long$level <- factor(dir_long$level, levels = c(levels(annot$cpg_region), levels(annot$cpg_island)))
p_dir <- ggplot(dir_long, aes(x = level, fill = dir)) +
  geom_bar(width = 0.7) +
  facet_wrap(~ feature, scales = "free_x") +
  scale_fill_manual(values = c(Hypo = col_fet, Hyper = col_mat), name = "Minor allele") +
  labs(x = NULL, y = "Number of CpGs",
       title = "Direction of the maternal effect (minor allele), one SNP per CpG") +
  theme_classic()
save_plot(p_dir, file.path(dir_descr, "barplot_direction_meta.png"), width = 8, height = 3.8)

# CpG-level table
write.csv(rep_mat[, c("CpG", "cpg_gene", "cpg_region", "cpg_island", "mQTL", "snp_key", "ea_key",
                      "meta_eaf_mat", "coef_lm_mat", "coef_minor", "dir_minor", "dir_consistency",
                      "pval_lm_mat", "coef_lm_fet", "pval_lm_fet", "snp_locus_mat", "snp_gene_mat")],
          file.path(dir_descr, "cpg_features_true_maternal_meta.csv"), row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----