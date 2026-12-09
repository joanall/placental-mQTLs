#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Cell type-specific regulatory signal at the CpGs of the true
# maternal mQTLs with eFORGE v2.0 (web tool), for every definition of true
# maternal compared in step 8 (S0-S4; final = S4). eFORGE tests whether the
# CpGs overlap DNase I hotspots, histone marks or chromatin states of a cell
# type more than expected, against background EPIC probes matched for gene
# region and CpG island position (binomial test, Benjamini-Yekutieli q-values).
# eFORGE has no R package, so this script has two parts:
#   PART 1 (run first): writes one probe list per scenario for the web tool
#   PART 2 (run after eFORGE): reads the tables downloaded from eFORGE and
#           summarises the significant cell types and tissues
# Strict scenarios have very few CpGs (S2/S4: 15), and CpGs within 1 kb are
# merged by the proximity filter: read the results as descriptive.
#
# HOW TO RUN eFORGE (https://eforge.altiusinstitute.org), for each input file:
#   1. Array: Illumina EPIC (850k); input: probe IDs; paste or upload the
#      list results/9_Downstream_True_Maternal/4_eforge/input/eforge_input_<scenario>.txt
#   2. Data: Consolidated Roadmap Epigenomics (and ENCODE if wanted), one run
#      per data type: DNase I hotspots, H3K4me1, H3K4me3, H3K27ac, H3K36me3,
#      H3K27me3, chromatin states (15-state model)
#   3. Keep the defaults: 1 kb proximity filter on, 1,000 background
#      repetitions, significance thresholds q < 0.05 (marginal) and q < 0.01 (strong)
#   4. Download the results table (tab-separated) and save it as
#      results/9_Downstream_True_Maternal/4_eforge/output/<scenario>__<data type>.tsv
#      e.g. S4_mat1e8_fet005_consist__DHS.tsv (two underscores between the two parts)
#   5. Run PART 2 of this script
# Use the same settings for every scenario so the results are comparable.

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds (step 8, script 9)
#   - PART 2: eFORGE tables in results/9_Downstream_True_Maternal/4_eforge/output/

# [OUTPUT]: in results/9_Downstream_True_Maternal/4_eforge/:
#   - input/eforge_input_<scenario>.txt : probe IDs, one per line (PART 1)
#   - eforge_results_all.csv            : all eFORGE tables combined (PART 2)
#   - eforge_summary_tissue.csv         : N cell types with q < 0.05 / q < 0.01
#                                         per scenario, data type and tissue (PART 2)
#   - eforge_tissue_<data type>.png     : significant cell types per tissue (PART 2)

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_scenario, save_plot()
suppressPackageStartupMessages(library(ggplot2))

dir_eforge <- "results/9_Downstream_True_Maternal/4_eforge"
dir_in     <- file.path(dir_eforge, "input")
dir_res    <- file.path(dir_eforge, "output")
dir.create(dir_in,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_res, recursive = TRUE, showWarnings = FALSE)

q_marginal <- 0.05
q_strong   <- 0.01

#==============================================================================#----
# PART 1. eFORGE input: probe list per scenario                                #----
#==============================================================================#----
res <- readRDS("results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds")
scen_cols  <- grep("^origin_S[0-9]", colnames(res), value = TRUE)
scen_names <- sub("^origin_", "", scen_cols)

for (i in seq_along(scen_cols)) {
  cpg_s <- sort(unique(res$CpG[res[[scen_cols[i]]] == "maternal"]))
  stopifnot(all(grepl("^cg", cpg_s)))              # eFORGE takes cg probe IDs
  writeLines(cpg_s, file.path(dir_in, paste0("eforge_input_", scen_names[i], ".txt")))
  cat(scen_names[i], ":", length(cpg_s), "probes\n")
}

#==============================================================================#----
# PART 2. Read and summarise the eFORGE results                                #----
#==============================================================================#----
res_files <- list.files(dir_res, pattern = "__.*\\.(tsv|txt)$", full.names = TRUE)
if (length(res_files) == 0) {
  message("No eFORGE results yet in ", dir_res, ": run eFORGE (see header) and rerun PART 2")
} else {
  # Find a column by name pattern (case-insensitive); stops listing the columns if absent
  find_col <- function(df, pattern, what) {
    hit <- grep(pattern, colnames(df), ignore.case = TRUE, value = TRUE)
    if (length(hit) == 0) stop("No ", what, " column in eFORGE table; columns: ",
                               paste(colnames(df), collapse = ", "))
    hit[1]
  }

  eforge <- do.call(rbind, lapply(res_files, function(f) {
    d <- read.delim(f, check.names = FALSE)
    parts <- strsplit(sub("\\.(tsv|txt)$", "", basename(f)), "__")[[1]]
    out <- data.frame(scenario  = parts[1],
                      data_type = parts[2],
                      cell      = d[[find_col(d, "^cell", "cell")]],
                      tissue    = d[[find_col(d, "^tissue", "tissue")]],
                      pval      = d[[find_col(d, "^p.?val", "P-value")]],
                      qval      = d[[find_col(d, "^q.?val", "q-value")]])
    # Chromatin state analyses report one row per cell type and state
    state_col <- grep("state", colnames(d), ignore.case = TRUE, value = TRUE)
    out$state <- if (length(state_col) > 0) d[[state_col[1]]] else NA
    out
  }))
  stopifnot(all(eforge$scenario %in% scen_names))   # file names start with a scenario name
  eforge$sig <- ifelse(eforge$qval < q_strong, "strong", ifelse(eforge$qval < q_marginal, "marginal", "ns"))
  table(eforge$scenario, eforge$data_type)
  table(eforge$data_type, eforge$sig)
  write.csv(eforge, file.path(dir_eforge, "eforge_results_all.csv"), row.names = FALSE)

  # N significant cell types per scenario, data type and tissue
  key <- paste(eforge$scenario, eforge$data_type, eforge$tissue, sep = "||")
  tissue_sum <- do.call(rbind, lapply(split(eforge, key), function(d) {
    data.frame(scenario = d$scenario[1], data_type = d$data_type[1], tissue = d$tissue[1],
               n_cells = length(unique(d$cell)),
               n_q005  = length(unique(d$cell[d$qval < q_marginal])),
               n_q001  = length(unique(d$cell[d$qval < q_strong])),
               min_q   = min(d$qval))
  }))
  rownames(tissue_sum) <- NULL
  tissue_sum <- tissue_sum[order(tissue_sum$scenario, tissue_sum$data_type, tissue_sum$min_q), ]
  tissue_sum[tissue_sum$n_q005 > 0, ]              # tissues with significant signal
  write.csv(tissue_sum, file.path(dir_eforge, "eforge_summary_tissue.csv"), row.names = FALSE)

  # Plot per data type: significant cell types (q < 0.05) per tissue and scenario
  for (dt in unique(eforge$data_type)) {
    d <- tissue_sum[tissue_sum$data_type == dt, ]
    d$scenario   <- factor(d$scenario, levels = scen_names)
    d$scen_short <- substr(as.character(d$scenario), 1, 2)
    p <- ggplot(d, aes(x = n_q005, y = reorder(tissue, n_q005), fill = scen_short)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.7) +
      scale_fill_manual(values = col_scenario, name = "Scenario") +
      labs(x = "Cell types with q < 0.05", y = NULL,
           title = paste0("eFORGE (", dt, "): significant cell types per tissue")) +
      theme_classic()
    save_plot(p, file.path(dir_eforge, paste0("eforge_tissue_", dt, ".png")), width = 8, height = 7)
  }
}

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
