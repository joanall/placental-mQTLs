#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: TF enrichment of the genes of the trans target CpGs of each
# selected hotspot (script 1), with Enrichr (enrichR package):
#   - Library: ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X (TF targets from
#     ENCODE and ChEA ChIP-seq / ChIP-chip)
#   - Genes: genes annotated to the target CpGs (EPIC annotation, step 7),
#     trans targets only (include_cis_long <- TRUE to add cis_long CpGs)
#   - Background: genes of all CpGs tested in the mQTL models, when the
#     installed enrichR supports a background (else Enrichr's default)
#   - Flag: enriched TFs that are genes at the same hotspot (SNP side, script 1):
#     a TF at the hotspot whose targets are enriched among the CpG genes would
#     be a candidate trans regulator
# Enrichr does not correct for the number of CpGs per gene (unlike missMethyl):
# genes with many CpGs are more likely to be in the list; read as exploratory.

# [INPUT]:
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/selected_hotspots.csv (script 1)
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/selected_hotspots_targets.csv (script 1)
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/genes_top_loci.csv (script 1)
#   - results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds (cis_long, if included)
#   - db/cp/rnt_pladnam_cp.bed (CpGs tested), IlluminaHumanMethylationEPICanno.ilm10b4.hg19
#   - Enrichr (https://maayanlab.cloud/Enrichr/), needs internet access

# [OUTPUT]: in results/10_Trans_Fetal_mQTLs/4_enrichr/:
#   - enrichr_input_genes.csv : genes per hotspot (and their N target CpGs)
#   - enrichr_hotspots.csv    : one row per hotspot x TF term
#   - enrichr_summary.csv     : per hotspot, N genes, N terms with adjusted P < 0.05, top TFs
#   - enrichr_top.png         : top 10 TFs per hotspot

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_hotspot, save_plot()
suppressPackageStartupMessages({
  library(enrichR)
  library(data.table)
  library(ggplot2)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

dir_cand <- "results/10_Trans_Fetal_mQTLs/1_candidate_regions"
dir_out  <- "results/10_Trans_Fetal_mQTLs/4_enrichr"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

enrichr_db       <- "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X"
include_cis_long <- FALSE
padj_thr         <- 0.05

setEnrichrSite("Enrichr")
dbs <- listEnrichrDbs()
if (is.null(dbs) || !enrichr_db %in% dbs$libraryName) {
  stop("Enrichr library not found or Enrichr not reachable; similar libraries: ",
       paste(grep("ChEA|ENCODE", dbs$libraryName, value = TRUE), collapse = ", "))
}

#==============================================================================#----
# Load data: genes of the target CpGs                                          #----
#==============================================================================#----
hotspots  <- read.csv(file.path(dir_cand, "selected_hotspots.csv"))
targets   <- read.csv(file.path(dir_cand, "selected_hotspots_targets.csv"))
genes_top <- read.csv(file.path(dir_cand, "genes_top_loci.csv"))
hotspots$snp_locus <- as.character(hotspots$snp_locus)
hot_levels <- hotspots$hotspot

if (include_cis_long) {
  mqtl_fet <- readRDS("results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds")
  cis <- mqtl_fet[mqtl_fet$pval_bn_cp & mqtl_fet$mqtl_type == "cis_long" &
                  as.character(mqtl_fet$snp_locus) %in% hotspots$snp_locus, ]
  cis <- cis[!duplicated(paste(cis$snp_locus, cis$cpg)), ]
  cis$hotspot <- hotspots$hotspot[match(as.character(cis$snp_locus), hotspots$snp_locus)]
  targets <- rbind(targets[, c("hotspot", "cpg", "cpg_gene")], cis[, c("hotspot", "cpg", "cpg_gene")])
}

split_genes <- function(x) {
  g <- trimws(unlist(strsplit(as.character(x), "[;:,]")))
  unique(g[!is.na(g) & g != "" & g != "NA"])
}
genes_list <- lapply(hot_levels, function(h) split_genes(targets$cpg_gene[targets$hotspot == h]))
names(genes_list) <- hot_levels
sapply(genes_list, length)                         # genes per hotspot
in_genes <- do.call(rbind, lapply(hot_levels, function(h) {
  data.frame(hotspot = h, gene = genes_list[[h]],
             n_cpg = sapply(genes_list[[h]], function(g)
               sum(grepl(paste0("(^|;)", g, "(;|$)"), targets$cpg_gene[targets$hotspot == h]))))
}))
write.csv(in_genes, file.path(dir_out, "enrichr_input_genes.csv"), row.names = FALSE)

# Background: genes of all CpGs tested (EPIC annotation)
all_cpg <- fread("db/cp/rnt_pladnam_cp.bed", select = 4)[[1]]
anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
bg_genes <- split_genes(anno[intersect(all_cpg, rownames(anno)), "UCSC_RefGene_Name"])
length(bg_genes)                                   # background genes
use_bg <- "background" %in% names(formals(enrichr))
cat("Background used:", use_bg, "\n")

#==============================================================================#----
# 1. Enrichr per hotspot                                                       #----
#==============================================================================#----
enr_list <- list()
for (h in hot_levels) {
  cat("\n====", h, ":", length(genes_list[[h]]), "genes ====\n")
  r <- if (use_bg && "include_overlap" %in% names(formals(enrichr))) {
    enrichr(genes_list[[h]], databases = enrichr_db, background = bg_genes, include_overlap = TRUE)
  } else if (use_bg) {
    enrichr(genes_list[[h]], databases = enrichr_db, background = bg_genes)
  } else {
    enrichr(genes_list[[h]], databases = enrichr_db)
  }
  r <- r[[enrichr_db]]
  if (is.null(r) || nrow(r) == 0) next
  enr_list[[h]] <- data.frame(hotspot = h, r, check.names = FALSE)
  Sys.sleep(1)                                     # be gentle with the server
}
enr <- do.call(rbind, enr_list); rownames(enr) <- NULL
stopifnot(!is.null(enr))

# TF gene from the term (text before the first space or "_", in capitals)
enr$tf_gene <- toupper(sub("[ _].*$", "", enr$Term))
genes_top$hotspot <- hotspots$hotspot[match(as.character(genes_top$snp_locus), hotspots$snp_locus)]
enr$tf_at_hotspot <- paste(enr$hotspot, enr$tf_gene) %in% paste(genes_top$hotspot, toupper(genes_top$gene))
enr <- enr[order(match(enr$hotspot, hot_levels), enr$P.value), ]
stopifnot(all(c("Term", "P.value", "Adjusted.P.value") %in% colnames(enr)))
enr[enr$tf_at_hotspot, intersect(c("hotspot", "Term", "Overlap", "P.value", "Adjusted.P.value"), colnames(enr))]
write.csv(enr, file.path(dir_out, "enrichr_hotspots.csv"), row.names = FALSE)

enr_sum <- do.call(rbind, lapply(split(enr, enr$hotspot), function(d) {
  d <- d[order(d$P.value), ]
  data.frame(hotspot = d$hotspot[1], n_genes = length(genes_list[[d$hotspot[1]]]),
             n_terms_padj = sum(d$Adjusted.P.value < padj_thr),
             top_tfs = paste(head(d$tf_gene, 5), collapse = ";"),
             top_padj = d$Adjusted.P.value[1],
             tf_at_hotspot = paste(unique(d$tf_gene[d$tf_at_hotspot & d$Adjusted.P.value < padj_thr]), collapse = ";"))
}))
enr_sum <- enr_sum[match(hot_levels, enr_sum$hotspot), ]
rownames(enr_sum) <- NULL
enr_sum
write.csv(enr_sum, file.path(dir_out, "enrichr_summary.csv"), row.names = FALSE)

#==============================================================================#----
# 2. Plot: top 10 TFs per hotspot                                              #----
#==============================================================================#----
top <- do.call(rbind, lapply(split(enr, enr$hotspot), function(d) d[order(d$P.value), ][seq_len(min(10, nrow(d))), ]))
top$hotspot <- factor(top$hotspot, levels = hot_levels)
top$term_order <- factor(paste(top$hotspot, top$Term, sep = "__"),
                         levels = rev(paste(top$hotspot, top$Term, sep = "__")[order(top$hotspot, top$P.value)]))
col_hot <- setNames(col_hotspot[seq_along(hot_levels)], hot_levels)
p <- ggplot(top, aes(x = -log10(P.value), y = term_order, colour = hotspot, shape = Adjusted.P.value < padj_thr)) +
  geom_point(size = 2) +
  scale_y_discrete(labels = function(x) sub(".*__", "", x)) +
  scale_colour_manual(values = col_hot, guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "Adjusted P < 0.05") +
  facet_wrap(~ hotspot, scales = "free_y", ncol = 2) +
  labs(x = "-log10(P)", y = NULL, title = paste0("Enrichr (", enrichr_db, "): top 10 TFs per hotspot")) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 6))
save_plot(p, file.path(dir_out, "enrichr_top.png"), width = 10, height = 8)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
