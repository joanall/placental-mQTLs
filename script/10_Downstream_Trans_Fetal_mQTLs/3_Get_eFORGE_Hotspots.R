#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Regulatory context of the trans target CpGs of each selected
# hotspot (script 1), with the eFORGE v2.0 web tools:
#   - eFORGE   : cell type-specific enrichment of the CpGs in DNase I hotspots,
#                histone marks and chromatin states (binomial test against
#                EPIC background probes matched for gene region and CpG island
#                position; Benjamini-Yekutieli corrected q-values)
#   - eFORGE-TF: TF motifs enriched at the CpGs (which TFs could bind the
#                target CpGs, i.e. a shared trans regulator)
# The web tools have no R package, so this script has two parts:
#   PART 1 (run first): writes one probe list per hotspot
#   PART 2 (run after eFORGE): reads the downloaded tables and summarises them
#
# HOW TO RUN, for each input file input/eforge_input_<hotspot>.txt:
#   eFORGE (https://eforge.altiusinstitute.org):
#     1. Array: Illumina EPIC; input: probe IDs (paste or upload the list)
#     2. Data: Consolidated Roadmap Epigenomics; one run per data type: DNase I
#        hotspots, H3K4me1, H3K4me3, H3K27ac, H3K36me3, H3K27me3, 15 chromatin states
#     3. Defaults: 1 kb proximity filter, 1,000 background repetitions
#     4. Download the results table and save it as
#        output/<hotspot>__<data type>.tsv, e.g. H1_locus401__DHS.tsv
#   eFORGE-TF (https://eforge-tf.altiusinstitute.org):
#     5. Same probe list and array; keep the default motif set and settings
#     6. Download the motif enrichment table and save it as
#        output_tf/<hotspot>__TF.tsv, e.g. H1_locus401__TF.tsv
#   7. Run PART 2
# Use the same settings for every hotspot so the results are comparable.

# [INPUT]:
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/selected_hotspots.csv (script 1)
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/selected_hotspots_targets.csv (script 1)
#   - PART 2: tables downloaded from eFORGE / eFORGE-TF

# [OUTPUT]: in results/10_Trans_Fetal_mQTLs/3_eforge/:
#   - input/eforge_input_<hotspot>.txt : probe IDs, one per line (PART 1)
#   - eforge_results_all.csv, eforge_summary_tissue.csv, eforge_tissue_<data type>.png
#   - eforge_tf_results_all.csv, eforge_tf_top.csv (top 15 motifs per hotspot),
#     eforge_tf_top.png; TF motifs matching a gene of the same hotspot (SNP side) are flagged

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_hotspot, save_plot()
suppressPackageStartupMessages(library(ggplot2))

dir_cand   <- "results/10_Trans_Fetal_mQTLs/1_candidate_regions"
dir_eforge <- "results/10_Trans_Fetal_mQTLs/3_eforge"
dir_in     <- file.path(dir_eforge, "input")
dir_res    <- file.path(dir_eforge, "output")
dir_res_tf <- file.path(dir_eforge, "output_tf")
for (d in c(dir_in, dir_res, dir_res_tf)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

q_marginal <- 0.05
q_strong   <- 0.01

#==============================================================================#----
# PART 1. eFORGE input: probe list per hotspot                                 #----
#==============================================================================#----
hotspots <- read.csv(file.path(dir_cand, "selected_hotspots.csv"))
targets  <- read.csv(file.path(dir_cand, "selected_hotspots_targets.csv"))
for (h in hotspots$hotspot) {
  cpg_h <- sort(unique(targets$cpg[targets$hotspot == h]))
  stopifnot(length(cpg_h) > 0, all(grepl("^cg", cpg_h)))
  writeLines(cpg_h, file.path(dir_in, paste0("eforge_input_", h, ".txt")))
  cat(h, ":", length(cpg_h), "probes\n")
}

# Find a column by name pattern (case-insensitive); stops listing the columns if absent
find_col <- function(df, pattern, what) {
  hit <- grep(pattern, colnames(df), ignore.case = TRUE, value = TRUE)
  if (length(hit) == 0) stop("No ", what, " column; columns: ", paste(colnames(df), collapse = ", "))
  hit[1]
}
file_parts <- function(f) strsplit(sub("\\.(tsv|txt)$", "", basename(f)), "__")[[1]]
hot_levels <- hotspots$hotspot
col_hot    <- setNames(col_hotspot[seq_along(hot_levels)], hot_levels)

#==============================================================================#----
# PART 2a. eFORGE results: cell types and tissues                              #----
#==============================================================================#----
res_files <- list.files(dir_res, pattern = "__.*\\.(tsv|txt)$", full.names = TRUE)
if (length(res_files) == 0) {
  message("No eFORGE results yet in ", dir_res, ": run eFORGE (see header) and rerun")
} else {
  eforge <- do.call(rbind, lapply(res_files, function(f) {
    d <- read.delim(f, check.names = FALSE)
    out <- data.frame(hotspot   = file_parts(f)[1], data_type = file_parts(f)[2],
                      cell      = d[[find_col(d, "^cell", "cell")]],
                      tissue    = d[[find_col(d, "^tissue", "tissue")]],
                      pval      = d[[find_col(d, "^p.?val", "P-value")]],
                      qval      = d[[find_col(d, "^q.?val", "q-value")]])
    state_col <- grep("state", colnames(d), ignore.case = TRUE, value = TRUE)
    out$state <- if (length(state_col) > 0) d[[state_col[1]]] else NA
    out
  }))
  stopifnot(all(eforge$hotspot %in% hot_levels))     # file names start with a hotspot name
  table(eforge$hotspot, eforge$data_type)
  write.csv(eforge, file.path(dir_eforge, "eforge_results_all.csv"), row.names = FALSE)

  key <- paste(eforge$hotspot, eforge$data_type, eforge$tissue, sep = "||")
  tissue_sum <- do.call(rbind, lapply(split(eforge, key), function(d) {
    data.frame(hotspot = d$hotspot[1], data_type = d$data_type[1], tissue = d$tissue[1],
               n_cells = length(unique(d$cell)),
               n_q005  = length(unique(d$cell[d$qval < q_marginal])),
               n_q001  = length(unique(d$cell[d$qval < q_strong])),
               min_q   = min(d$qval))
  }))
  rownames(tissue_sum) <- NULL
  tissue_sum <- tissue_sum[order(tissue_sum$hotspot, tissue_sum$data_type, tissue_sum$min_q), ]
  tissue_sum[tissue_sum$n_q005 > 0, ]
  write.csv(tissue_sum, file.path(dir_eforge, "eforge_summary_tissue.csv"), row.names = FALSE)

  for (dt in unique(eforge$data_type)) {
    d <- tissue_sum[tissue_sum$data_type == dt, ]
    d$hotspot <- factor(d$hotspot, levels = hot_levels)
    p <- ggplot(d, aes(x = n_q005, y = reorder(tissue, n_q005), fill = hotspot)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.7) +
      scale_fill_manual(values = col_hot, name = NULL) +
      labs(x = "Cell types with q < 0.05", y = NULL,
           title = paste0("eFORGE (", dt, "): significant cell types per tissue")) +
      theme_classic()
    save_plot(p, file.path(dir_eforge, paste0("eforge_tissue_", dt, ".png")), width = 8, height = 7)
  }
}

#==============================================================================#----
# PART 2b. eFORGE-TF results: TF motifs                                        #----
#==============================================================================#----
tf_files <- list.files(dir_res_tf, pattern = "__.*\\.(tsv|txt)$", full.names = TRUE)
if (length(tf_files) == 0) {
  message("No eFORGE-TF results yet in ", dir_res_tf, ": run eFORGE-TF (see header) and rerun")
} else {
  eforge_tf <- do.call(rbind, lapply(tf_files, function(f) {
    d <- read.delim(f, check.names = FALSE)
    data.frame(hotspot = file_parts(f)[1],
               motif   = d[[find_col(d, "motif|^tf|factor|^name", "motif / TF")]],
               pval    = d[[find_col(d, "^p.?val", "P-value")]],
               qval    = d[[find_col(d, "^q.?val|adj", "q-value")]])
  }))
  stopifnot(all(eforge_tf$hotspot %in% hot_levels))
  # TF gene name from the motif ID (text before "_", "." or "(", in capitals)
  eforge_tf$tf_gene <- toupper(sub("[_.(].*$", "", eforge_tf$motif))

  # Flag motifs whose TF is a gene at the same hotspot (SNP side, script 1)
  genes_top <- read.csv(file.path(dir_cand, "genes_top_loci.csv"))
  genes_top$hotspot <- hotspots$hotspot[match(as.character(genes_top$snp_locus), as.character(hotspots$snp_locus))]
  eforge_tf$tf_at_hotspot <- paste(eforge_tf$hotspot, eforge_tf$tf_gene) %in%
                             paste(genes_top$hotspot, toupper(genes_top$gene))
  eforge_tf$sig <- ifelse(eforge_tf$qval < q_strong, "strong", ifelse(eforge_tf$qval < q_marginal, "marginal", "ns"))
  table(eforge_tf$hotspot, eforge_tf$sig)
  eforge_tf[eforge_tf$tf_at_hotspot, ]               # a TF at the hotspot whose motif is enriched at its targets
  write.csv(eforge_tf, file.path(dir_eforge, "eforge_tf_results_all.csv"), row.names = FALSE)

  tf_top <- do.call(rbind, lapply(split(eforge_tf, eforge_tf$hotspot), function(d) {
    d[order(d$pval), ][seq_len(min(15, nrow(d))), ]
  }))
  rownames(tf_top) <- NULL
  write.csv(tf_top, file.path(dir_eforge, "eforge_tf_top.csv"), row.names = FALSE)

  tf_top$hotspot <- factor(tf_top$hotspot, levels = hot_levels)
  tf_top$motif_order <- factor(paste(tf_top$hotspot, tf_top$motif, sep = "__"),
                               levels = rev(paste(tf_top$hotspot, tf_top$motif, sep = "__")[order(tf_top$hotspot, tf_top$pval)]))
  p_tf <- ggplot(tf_top, aes(x = -log10(pval), y = motif_order, colour = hotspot, shape = qval < q_marginal)) +
    geom_point(size = 2) +
    scale_y_discrete(labels = function(x) sub(".*__", "", x)) +
    scale_colour_manual(values = col_hot, guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "q < 0.05") +
    facet_wrap(~ hotspot, scales = "free_y", ncol = 2) +
    labs(x = "-log10(P)", y = NULL, title = "eFORGE-TF: top 15 motifs at the target CpGs of each hotspot") +
    theme_classic() +
    theme(axis.text.y = element_text(size = 6))
  save_plot(p_tf, file.path(dir_eforge, "eforge_tf_top.png"), width = 10, height = 9)
}

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
