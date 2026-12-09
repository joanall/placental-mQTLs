#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Human Protein Atlas (HPA) information for the genes at the
# selected trans hotspots (SNP side; script 1): candidate trans regulators.
#   - Per gene: Ensembl ID, description, protein class, biological process and
#     molecular function (UniProt keywords), RNA tissue specificity and
#     distribution, tissue-enriched genes, single cell type specificity, and
#     placenta RNA expression (nTPM)
#   - Flags: transcription factor (HPA protein class), expressed in placenta
#     (nTPM >= 1), placenta-enriched (placenta in the tissue-specific genes)
#   - Link to the HPA page of each gene
# Query: HPA search API, one gene at a time (needs internet access).

# [INPUT]:
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/selected_hotspots.csv (script 1)
#   - results/10_Trans_Fetal_mQTLs/1_candidate_regions/genes_top_loci.csv (script 1)
#   - HPA API (https://www.proteinatlas.org/api/search_download.php)

# [OUTPUT]: in results/10_Trans_Fetal_mQTLs/2_hpa/:
#   - hpa_hotspot_genes.csv  : one row per hotspot x gene, with HPA information and flags
#   - hpa_hotspot_summary.csv: per hotspot, N genes, TFs and placenta-expressed genes

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_in  <- "results/10_Trans_Fetal_mQTLs/1_candidate_regions"
dir_out <- "results/10_Trans_Fetal_mQTLs/2_hpa"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

placenta_min_ntpm <- 1   # expressed in placenta

# HPA columns (codes from the HPA API documentation)
hpa_cols <- c(g = "Gene", eg = "Ensembl", gd = "Gene description", pc = "Protein class",
              upbp = "Biological process", up_mf = "Molecular function",
              rnats = "RNA tissue specificity", rnatd = "RNA tissue distribution",
              rnatsm = "RNA tissue specific nTPM", rnascs = "RNA single cell type specificity",
              t_RNA_placenta = "Tissue RNA - placenta [nTPM]")

hpa_url <- function(gene) {
  paste0("https://www.proteinatlas.org/api/search_download.php?search=", URLencode(gene, reserved = TRUE),
         "&format=tsv&compress=no&columns=", paste(names(hpa_cols), collapse = ","))
}

# Needs internet access: test query (LEP); stops here if it fails
test_res <- tryCatch(read.delim(hpa_url("LEP"), check.names = FALSE), error = function(e) NULL)
if (is.null(test_res) || nrow(test_res) == 0) stop("HPA query failed: run this script on a node with internet access")
colnames(test_res)                                 # columns returned by HPA

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
hotspots  <- read.csv(file.path(dir_in, "selected_hotspots.csv"))
genes_top <- read.csv(file.path(dir_in, "genes_top_loci.csv"))
hotspots$snp_locus  <- as.character(hotspots$snp_locus)
genes_top$snp_locus <- as.character(genes_top$snp_locus)

genes_hot <- genes_top[genes_top$snp_locus %in% hotspots$snp_locus, ]
genes_hot$hotspot <- hotspots$hotspot[match(genes_hot$snp_locus, hotspots$snp_locus)]
stopifnot(all(hotspots$snp_locus %in% genes_hot$snp_locus))
table(genes_hot$hotspot)                           # genes per hotspot
genes_u <- sort(unique(genes_hot$gene))

#==============================================================================#----
# 1. Query HPA                                                                 #----
#==============================================================================#----
get_hpa <- function(gene) {
  r <- tryCatch(read.delim(hpa_url(gene), check.names = FALSE, quote = ""), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) return(data.frame(gene = gene, hpa_found = FALSE))
  r <- r[r$Gene == gene, , drop = FALSE]           # exact gene name (the search also matches synonyms)
  if (nrow(r) == 0) return(data.frame(gene = gene, hpa_found = FALSE))
  data.frame(gene = gene, hpa_found = TRUE, r[1, , drop = FALSE], check.names = FALSE)
}
hpa_list <- vector("list", length(genes_u))
for (i in seq_along(genes_u)) {
  hpa_list[[i]] <- get_hpa(genes_u[i])
  Sys.sleep(0.2)                                   # be gentle with the API
}
all_cols <- unique(unlist(lapply(hpa_list, colnames)))
hpa_tab <- do.call(rbind, lapply(hpa_list, function(d) {
  d[setdiff(all_cols, colnames(d))] <- NA
  d[, all_cols]
}))
hpa_tab$Gene <- NULL
sum(!hpa_tab$hpa_found)                            # genes not found in HPA
hpa_tab$gene[!hpa_tab$hpa_found]

#==============================================================================#----
# 2. Flags and link                                                            #----
#==============================================================================#----
pl_col <- grep("placenta", colnames(hpa_tab), ignore.case = TRUE, value = TRUE)[1]
hpa_tab$placenta_ntpm  <- if (!is.na(pl_col)) suppressWarnings(as.numeric(hpa_tab[[pl_col]])) else NA
hpa_tab$flag_tf        <- grepl("Transcription factor", hpa_tab[["Protein class"]], ignore.case = TRUE)
hpa_tab$flag_placenta  <- !is.na(hpa_tab$placenta_ntpm) & hpa_tab$placenta_ntpm >= placenta_min_ntpm
hpa_tab$flag_pl_enrich <- grepl("placenta", hpa_tab[["RNA tissue specific nTPM"]], ignore.case = TRUE)
hpa_tab$hpa_link <- ifelse(!is.na(hpa_tab$Ensembl) & hpa_tab$Ensembl != "",
                           paste0("https://www.proteinatlas.org/", hpa_tab$Ensembl, "-", hpa_tab$gene),
                           paste0("https://www.proteinatlas.org/search/", hpa_tab$gene))
colSums(hpa_tab[, c("flag_tf", "flag_placenta", "flag_pl_enrich")])

#==============================================================================#----
# 3. Hotspot x gene table and summary                                          #----
#==============================================================================#----
hpa_hot <- merge(genes_hot, hpa_tab, by = "gene", all.x = TRUE)
stopifnot(nrow(hpa_hot) == nrow(genes_hot))
hpa_hot <- hpa_hot[order(hpa_hot$rank_trans, is.na(hpa_hot$dist_kb), hpa_hot$dist_kb), ]
rownames(hpa_hot) <- NULL

# TFs and placenta-expressed genes at each hotspot, for a quick look
hpa_hot[hpa_hot$flag_tf | hpa_hot$flag_pl_enrich,
        c("hotspot", "gene", "source", "dist_kb", "Protein class", "placenta_ntpm", "flag_tf", "flag_pl_enrich")]

hpa_sum <- do.call(rbind, lapply(split(hpa_hot, hpa_hot$hotspot), function(d) {
  data.frame(hotspot = d$hotspot[1], snp_locus = d$snp_locus[1],
             n_genes = length(unique(d$gene)),
             n_tf = sum(d$flag_tf, na.rm = TRUE),
             tf_genes = paste(d$gene[d$flag_tf %in% TRUE], collapse = ";"),
             n_placenta = sum(d$flag_placenta, na.rm = TRUE),
             placenta_enriched = paste(d$gene[d$flag_pl_enrich %in% TRUE], collapse = ";"))
}))
hpa_sum <- hpa_sum[match(hotspots$hotspot, hpa_sum$hotspot), ]
rownames(hpa_sum) <- NULL
hpa_sum

write.csv(hpa_hot, file.path(dir_out, "hpa_hotspot_genes.csv"),   row.names = FALSE)
write.csv(hpa_sum, file.path(dir_out, "hpa_hotspot_summary.csv"), row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
