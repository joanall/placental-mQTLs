#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Itziar Gonzalez (original plots)
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Descriptive plots of the CpG annotation of the suggestive
# fetal mQTLs (script 5), one count per unique CpG, by set:
#   - Suggestive (all), Bonferroni, and suggestive by mQTL type
#     (cis_long, trans_s, trans_d)
#   - EPIC array background (all probes), as in Itziar's plots
#   1. Relation to CpG island (Island, Shore, Shelf, OpenSea), % of CpGs
#   2. UCSC RefGene group, % of CpG-group memberships (a CpG in several groups,
#      e.g. "TSS200;Body", counts in each; Intergenic = no gene), as Itziar
#   3. Chromatin state in fetal placenta (E091), % of CpGs; background =
#      all EPIC probes overlapped with the same states
#   4. Summary table per set: CpGs, % in island, % in PMD, CpGs in gDMR

# [INPUT]:
#   - results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds (script 5)
#   - IlluminaHumanMethylationEPICanno.ilm10b4.hg19
#   - db/cpg_anno/FP_15_E091.RData

# [OUTPUT]: results/7_Fetal_Annotation/6_descr_anno_fetal/
#   - barplot_island_fetal.png, barplot_genegroup_fetal.png,
#     barplot_chrstate_fetal.png
#   - summary_cpg_annot_fetal.csv

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(GenomicRanges)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

annot_dir <- "db/cpg_anno"
dir_out   <- "results/7_Fetal_Annotation/6_descr_anno_fetal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
mqtl_annot <- readRDS("results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds")
nrow(mqtl_annot)                                   # 482,895

# One row per CpG with its annotation
cpg_cols <- c("cpg", "cpg_chr", "cpg_pos", "cpg_gene", "cpg_gene_group", "cpg_island_grp",
              "cpg_chr_state", "cpg_pmd", "cpg_gdmr")
cpg_annot <- mqtl_annot[!duplicated(mqtl_annot$cpg), cpg_cols]

# CpG sets (unique CpGs)
sets <- list(`Suggestive`  = unique(mqtl_annot$cpg),
             `Bonferroni`  = unique(mqtl_annot$cpg[mqtl_annot$pval_bn_cp]),
             `cis_long`    = unique(mqtl_annot$cpg[mqtl_annot$mqtl_type == "cis_long"]),
             `trans_s`     = unique(mqtl_annot$cpg[mqtl_annot$mqtl_type == "trans_s"]),
             `trans_d`     = unique(mqtl_annot$cpg[mqtl_annot$mqtl_type == "trans_d"]))
sapply(sets, length)
stopifnot(all(sapply(sets, length) > 0))           # check mqtl_type labels if one is 0

#==============================================================================#----
# EPIC background                                                              #----
#==============================================================================#----
epic <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
epic$island_grp <- epic$Relation_to_Island
epic$island_grp[epic$island_grp %in% c("N_Shore", "S_Shore")] <- "Shore"
epic$island_grp[epic$island_grp %in% c("N_Shelf", "S_Shelf")] <- "Shelf"

# Chromatin state of every EPIC probe (for the background of plot 3)
load(file.path(annot_dir, "FP_15_E091.RData"))
epic_gr <- GRanges(seqnames = epic$chr, ranges = IRanges(start = epic$pos, width = 1))
seqlevelsStyle(epic_gr) <- seqlevelsStyle(FP_15_E091)[1]
hits <- findOverlaps(epic_gr, FP_15_E091, select = "first")
epic$chr_state <- names(FP_15_E091)[hits]
mean(!is.na(epic$chr_state))                       # ~1

set_levels <- c(names(sets), "EPIC array")

#==============================================================================#----
# 1. Relation to CpG island                                                    #----
#==============================================================================#----
pct_tab <- function(x, set_name) {
  tb <- table(x)
  data.frame(set = set_name, level = names(tb), pct = 100 * as.numeric(tb) / sum(tb), n = sum(tb))
}
isl <- do.call(rbind, c(lapply(names(sets), function(nm)
  pct_tab(cpg_annot$cpg_island_grp[cpg_annot$cpg %in% sets[[nm]]], nm)),
  list(pct_tab(epic$island_grp, "EPIC array"))))
isl$set   <- factor(isl$set, levels = rev(set_levels))
isl$level <- factor(isl$level, levels = c("Island", "Shore", "Shelf", "OpenSea"))

p_isl <- ggplot(isl, aes(x = pct, y = set, fill = level)) +
  geom_col(width = 0.7) +
  scale_fill_brewer(palette = "Set2", name = "Relation to island") +
  labs(x = "% of CpGs", y = NULL, title = "Fetal mQTL CpGs: relation to CpG island") +
  theme_classic()
save_plot(p_isl, file.path(dir_out, "barplot_island_fetal.png"), width = 7, height = 4)

#==============================================================================#----
# 2. UCSC RefGene group                                                        #----
#==============================================================================#----
gene_categories <- c("TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "ExonBnd", "3'UTR")

group_counts <- function(groups, set_name) {
  n <- sapply(gene_categories, function(cat) sum(grepl(cat, groups, fixed = TRUE)))
  n <- c(n, Intergenic = sum(is.na(groups) | groups == ""))
  data.frame(set = set_name, level = names(n), pct = 100 * n / sum(n))
}
grp <- do.call(rbind, c(lapply(names(sets), function(nm)
  group_counts(cpg_annot$cpg_gene_group[cpg_annot$cpg %in% sets[[nm]]], nm)),
  list(group_counts(epic$UCSC_RefGene_Group, "EPIC array"))))
grp$set   <- factor(grp$set, levels = rev(set_levels))
grp$level <- factor(grp$level, levels = c(gene_categories, "Intergenic"))

p_grp <- ggplot(grp, aes(x = pct, y = set, fill = level)) +
  geom_col(width = 0.7) +
  scale_fill_brewer(palette = "Set2", name = "UCSC RefGene group") +
  labs(x = "% of CpG-group memberships", y = NULL,
       title = "Fetal mQTL CpGs: gene region") +
  theme_classic()
save_plot(p_grp, file.path(dir_out, "barplot_genegroup_fetal.png"), width = 7.5, height = 4)

#==============================================================================#----
# 3. Chromatin states (E091)                                                   #----
#==============================================================================#----
state_first <- function(x) sub(";.*", "", x)       # CpG on a state boundary: first state
st <- do.call(rbind, c(lapply(names(sets), function(nm)
  pct_tab(state_first(cpg_annot$cpg_chr_state[cpg_annot$cpg %in% sets[[nm]]]), nm)),
  list(pct_tab(epic$chr_state, "EPIC array"))))
st$set   <- factor(st$set, levels = rev(set_levels))
st$level <- factor(st$level, levels = unique(st$level[order(as.numeric(sub("_.*", "", st$level)))]))

p_st <- ggplot(st, aes(x = pct, y = set, fill = level)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = colorRampPalette(RColorBrewer::brewer.pal(11, "Spectral"))(nlevels(st$level)),
                    name = "Chromatin state (E091)") +
  labs(x = "% of CpGs", y = NULL, title = "Fetal mQTL CpGs: chromatin state in fetal placenta") +
  theme_classic()
save_plot(p_st, file.path(dir_out, "barplot_chrstate_fetal.png"), width = 8, height = 4.5)

#==============================================================================#----
# 4. Summary table                                                             #----
#==============================================================================#----
summ <- do.call(rbind, lapply(names(sets), function(nm) {
  d <- cpg_annot[cpg_annot$cpg %in% sets[[nm]], ]
  data.frame(set = nm, n_cpg = nrow(d),
             pct_island     = round(100 * mean(d$cpg_island_grp == "Island"), 1),
             pct_intergenic = round(100 * mean(d$cpg_gene == ""), 1),
             pct_pmd        = round(100 * mean(!is.na(d$cpg_pmd)), 1),
             n_gdmr         = sum(!is.na(d$cpg_gdmr)))
}))
summ <- rbind(summ, data.frame(set = "EPIC array", n_cpg = nrow(epic),
                               pct_island = round(100 * mean(epic$island_grp == "Island"), 1),
                               pct_intergenic = round(100 * mean(epic$UCSC_RefGene_Name == ""), 1),
                               pct_pmd = NA, n_gdmr = NA))
summ
#          set  n_cpg pct_island pct_intergenic pct_pmd n_gdmr
# 1 Suggestive   7476       21.3           26.5    22.1      9
# 2 Bonferroni   5577       23.1           26.1    21.7      6
# 3   cis_long   3499        8.1           31.6    25.9      3
# 4    trans_s    582       18.4           38.3    20.4      2
# 5    trans_d   3609       33.9           20.9    18.8      4
# 6 EPIC array 865859       18.6           28.8      NA     NA

write.csv(summ, file.path(dir_out, "summary_cpg_annot_fetal.csv"), row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----