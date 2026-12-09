#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Transcription factor (TF) target enrichment of the CpGs of the
# true maternal mQTLs (CpG side), with missMethyl::gsameth, for every
# definition of true maternal compared in step 8 (S0-S4; final = S4).
#   - Question: are the target CpGs of the maternal loci in genes regulated by
#     the same TFs (shared trans regulator)?
#   - Gene sets: MSigDB C3 TF targets (msigdbr): TFT:GTRD (ChIP-seq based) and
#     TFT:TFT_Legacy (motif based)
#   - Test: gsameth maps CpGs to genes with the EPIC annotation and corrects
#     for the number of CpGs per gene (prior.prob) and CpGs mapping to several
#     genes (equiv.cpg); one-sided test for over-representation; FDR (BH)
#     within each scenario and database
#   - Background: all CpGs tested in the mQTL models (autosomal CpGs of the
#     paired mothers subset, from the RNT BED file)
# Strict scenarios have very few CpGs (S2/S4: 15): low power; read the
# results of S0 (76 CpGs) as the main exploratory set and S4 for consistency.

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds (step 8, script 9)
#   - db/mp/rnt_pladnam_mp.bed (CpGs tested; step 1)
#   - MSigDB C3 TFT gene sets (msigdbr), EPIC annotation (missMethyl default)

# [OUTPUT]: in results/9_Downstream_True_Maternal/3_tf_enrichment/:
#   - tf_enrichment_scenarios.csv : one row per scenario x database x gene set
#     (N genes in set, DE = genes with a true maternal CpG, P.DE, FDR, genes)
#   - tf_enrichment_summary.csv   : N CpGs and N gene sets with FDR < 0.05 per
#     scenario and database
#   - tf_enrichment_top_{GTRD,TFT_Legacy}.png : top 10 gene sets per scenario

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_scenario, save_plot()
suppressPackageStartupMessages({
  library(missMethyl)
  library(msigdbr)
  library(data.table)
  library(ggplot2)
})

dir_out <- "results/9_Downstream_True_Maternal/3_tf_enrichment"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

fdr_thr <- 0.05

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
res <- readRDS("results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds")
scen_cols  <- grep("^origin_S[0-9]", colnames(res), value = TRUE)
scen_names <- sub("^origin_", "", scen_cols)
scen_names
cpg_sets <- lapply(scen_cols, function(cl) unique(res$CpG[res[[cl]] == "maternal"]))
names(cpg_sets) <- scen_names
sapply(cpg_sets, length)                           # CpGs per scenario

# Background: CpGs tested in the mQTL models (ID column of the BED file)
all_cpg <- fread("db/mp/rnt_pladnam_mp.bed", select = 4)[[1]]
length(all_cpg)                                    # autosomal CpGs tested
stopifnot(all(unlist(cpg_sets) %in% all_cpg))

#==============================================================================#----
# 1. TF target gene sets (MSigDB C3)                                           #----
#==============================================================================#----
# Subcollection names differ between msigdbr versions (e.g. TFT:TFT_Legacy in
# older versions, TFT:TFT_LEGACY in newer ones), so they are looked up in the
# installed version. msigdbr >= 10 uses collection / subcollection and
# ncbi_gene; older versions use category / subcategory and entrez_gene.
msig_cols <- as.data.frame(msigdbr_collections())
subcol_col <- intersect(c("gs_subcollection", "gs_subcat"), colnames(msig_cols))[1]
msig_tft <- unique(msig_cols[[subcol_col]][grepl("^TFT", msig_cols[[subcol_col]])])
msig_tft                                           # TF subcollections available

get_msig <- function(pattern) {
  subcol <- msig_tft[grepl(pattern, msig_tft, ignore.case = TRUE)][1]
  if (is.na(subcol)) stop("No MSigDB subcollection matching ", pattern, "; available: ",
                          paste(msig_tft, collapse = ", "))
  m <- tryCatch(msigdbr(species = "Homo sapiens", collection = "C3", subcollection = subcol),
                error = function(e) msigdbr(species = "Homo sapiens", category = "C3", subcategory = subcol))
  id_col <- intersect(c("ncbi_gene", "entrez_gene"), colnames(m))[1]
  stopifnot(!is.na(id_col), nrow(m) > 0)
  cat(subcol, ":", length(unique(m$gs_name)), "gene sets\n")
  split(as.character(m[[id_col]]), m$gs_name)
}
tf_sets <- list(GTRD = get_msig("GTRD"), TFT_Legacy = get_msig("LEGACY"))
sapply(tf_sets, length)                            # gene sets per database

#==============================================================================#----
# 2. Enrichment per scenario and database                                      #----
#==============================================================================#----
enr_list <- list()
for (s in scen_names) {
  for (db in names(tf_sets)) {
    cat("\n====", s, "-", db, "====\n")
    gst <- gsameth(sig.cpg = cpg_sets[[s]], all.cpg = all_cpg, collection = tf_sets[[db]],
                   array.type = "EPIC", prior.prob = TRUE, equiv.cpg = TRUE, sig.genes = TRUE)
    top <- topGSA(gst, number = Inf)
    enr_list[[paste(s, db)]] <- data.frame(scenario = s, database = db, gene_set = rownames(top),
                                           top, row.names = NULL)
  }
}
enr <- do.call(rbind, enr_list); rownames(enr) <- NULL
enr <- enr[order(enr$scenario, enr$database, enr$P.DE), ]

# Summary: N CpGs and N gene sets with FDR < 0.05
enr_summary <- do.call(rbind, lapply(split(enr, paste(enr$scenario, enr$database)), function(d) {
  data.frame(scenario = d$scenario[1], database = d$database[1],
             n_cpg = length(cpg_sets[[d$scenario[1]]]),
             n_sets_tested = nrow(d), n_sets_fdr = sum(d$FDR < fdr_thr),
             top_set = d$gene_set[1], top_p = d$P.DE[1], top_fdr = d$FDR[1])
}))
rownames(enr_summary) <- NULL
enr_summary

write.csv(enr,         file.path(dir_out, "tf_enrichment_scenarios.csv"), row.names = FALSE)
write.csv(enr_summary, file.path(dir_out, "tf_enrichment_summary.csv"),   row.names = FALSE)

#==============================================================================#----
# 3. Plot: top 10 gene sets per scenario                                       #----
#==============================================================================#----
for (db in names(tf_sets)) {
  d <- enr[enr$database == db, ]
  d <- do.call(rbind, lapply(split(d, d$scenario), function(x) x[order(x$P.DE), ][seq_len(min(10, nrow(x))), ]))
  d$scenario  <- factor(d$scenario, levels = scen_names)
  d$set_lab   <- sub("_TARGET_GENES$", "", d$gene_set)
  d$set_order <- paste(d$scenario, d$set_lab, sep = "__")
  d$set_order <- factor(d$set_order, levels = rev(d$set_order[order(d$scenario, d$P.DE)]))
  d$fdr_sig   <- ifelse(d$FDR < fdr_thr, "FDR < 0.05", "FDR >= 0.05")
  p <- ggplot(d, aes(x = -log10(P.DE), y = set_order, size = DE, colour = fdr_sig)) +
    geom_point() +
    scale_y_discrete(labels = function(x) sub(".*__", "", x)) +
    scale_colour_manual(values = c("FDR < 0.05" = col_mat, "FDR >= 0.05" = "grey60"), name = NULL) +
    scale_size_continuous(name = "Genes with a\ntrue maternal CpG", range = c(1.5, 4)) +
    facet_wrap(~ scenario, scales = "free_y", ncol = 2) +
    labs(x = "-log10(P)", y = NULL, title = paste0("TF target enrichment (MSigDB C3 ", db, "), top 10 per scenario")) +
    theme_classic() +
    theme(axis.text.y = element_text(size = 6))
  save_plot(p, file.path(dir_out, paste0("tf_enrichment_top_", db, ".png")), width = 10, height = 11)
}

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
