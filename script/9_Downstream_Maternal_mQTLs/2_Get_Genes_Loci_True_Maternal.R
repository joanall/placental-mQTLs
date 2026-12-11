#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Genes at the maternal loci of the candidate maternal mQTLs
# (Table S8), one row per gene x locus:
#   1. Genes mapped by the maternal FUMA run (genes.txt: positional, eQTL and
#      chromatin interaction mapping), all FUMA columns (ensg ... GenomicLocus)
#   2. GenomicLocus can hold several loci separated by ":": one row per
#      gene x locus pair
#   3. Scenario flags of the locus (S0-S8, n_scenarios; script 1), so genes can
#      be filtered by the definition of true maternal
#   4. UniProt (reviewed human entries): accession, protein name, function,
#      GO biological process; keyword flags (TF, appetite / energy balance,
#      metabolism, pregnancy / placenta)
#   5. Human Protein Atlas (by Ensembl ID): protein class, RNA tissue
#      specificity, placenta RNA expression (nTPM), TF flag, link
# Notes: manual loci (e.g. m21) are not in FUMA genes.txt and get no genes;
# trans eQTL datasets were included in the FUMA run, so some genes are far
# from the locus. UniProt and HPA need internet access. Keyword flags only
# help to prioritise reading: they are not evidence of a mechanism.

# [INPUT]:
#   - results/7_Maternal_Annotation/2_fuma_output_maternal/genes.txt (FUMA)
#   - results/9_Downstream_True_Maternal/1_loci/loci_all_candidates_scenarios.csv (script 1)
#   - UniProt REST API (https://rest.uniprot.org), HPA API (https://www.proteinatlas.org)

# [OUTPUT]: in results/9_Downstream_True_Maternal/2_genes/:
#   - uniprot_genes_true_maternal.csv : one row per gene, UniProt fields and flags
#   - hpa_genes_true_maternal.csv     : one row per gene, HPA fields and flags
#   - genes_loci_true_maternal.csv / .xlsx (Table S8): one row per gene x locus

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_fuma <- "results/7_Maternal_Annotation/2_fuma_output_maternal"
dir_loci <- "results/9_Downstream_True_Maternal/1_loci"
dir_out  <- "results/9_Downstream_True_Maternal/2_genes"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

placenta_min_ntpm <- 1   # expressed in placenta

# UniProt query for one gene (TSV); HPA query for one Ensembl ID (TSV)
uniprot_url <- function(gene) {
  q <- paste0("gene_exact:", gene, " AND organism_id:9606 AND reviewed:true")
  paste0("https://rest.uniprot.org/uniprotkb/search?format=tsv",
         "&fields=accession,gene_primary,protein_name,cc_function,go_p",
         "&query=", URLencode(q, reserved = TRUE))
}
hpa_cols <- c("g", "eg", "pc", "rnats", "rnatd", "rnatsm", "rnascs", "t_RNA_placenta")
hpa_url <- function(ensg) {
  paste0("https://www.proteinatlas.org/api/search_download.php?search=", ensg,
         "&format=tsv&compress=no&columns=", paste(hpa_cols, collapse = ","))
}

# Needs internet access: one test query to each service; stops here if either fails
test_up  <- tryCatch(read.delim(uniprot_url("LEP"), quote = ""), error = function(e) NULL)
test_hpa <- tryCatch(read.delim(hpa_url("ENSG00000174697"), check.names = FALSE, quote = ""),
                     error = function(e) NULL)
if (is.null(test_up)  || nrow(test_up)  == 0) stop("UniProt query failed: run on a node with internet access")
if (is.null(test_hpa) || nrow(test_hpa) == 0) stop("HPA query failed: run on a node with internet access")
colnames(test_hpa)                                 # columns returned by HPA

#==============================================================================#----
# 1. FUMA genes, one row per gene x locus                                      #----
#==============================================================================#----
genes_fuma <- read.delim(file.path(dir_fuma, "genes.txt"), stringsAsFactors = FALSE)
loci_scen  <- read.csv(file.path(dir_loci, "loci_all_candidates_scenarios.csv"), stringsAsFactors = FALSE)
nrow(genes_fuma)                                   # FUMA genes
stopifnot(all(c("ensg", "symbol", "GenomicLocus") %in% colnames(genes_fuma)))

loc_list   <- strsplit(as.character(genes_fuma$GenomicLocus), ":")
genes_long <- genes_fuma[rep(seq_len(nrow(genes_fuma)), lengths(loc_list)), ]
genes_long$locus <- unlist(loc_list)
nrow(genes_long)                                   # gene x locus pairs
stopifnot(!anyDuplicated(paste(genes_long$ensg, genes_long$locus)))

# Loci of the candidates without FUMA genes (manual loci, gene deserts)
setdiff(loci_scen$locus, genes_long$locus)

#==============================================================================#----
# 2. Scenario flags of the locus                                               #----
#==============================================================================#----
scen_names <- grep("^S[0-9]+_", colnames(loci_scen), value = TRUE)
scen_names
loci_keep <- loci_scen[, c("locus", "chr", "start", "end", "size_kb", "lead_snps", "n_cpg_cand",
                           "cpg_genes", "min_pval_lm_mat", scen_names, "n_scenarios")]
colnames(loci_keep)[colnames(loci_keep) %in% c("chr", "start", "end")] <-
  c("locus_chr", "locus_start", "locus_end")

genes_loci <- merge(genes_long, loci_keep, by = "locus")   # FUMA loci of the candidates only
stopifnot(all(genes_loci$locus %in% loci_scen$locus))
nrow(genes_loci)                                   # gene x locus pairs at candidate loci
length(unique(genes_loci$ensg))                    # genes
colSums(genes_loci[!duplicated(genes_loci$ensg), scen_names])   # genes at the true maternal loci of each scenario

#==============================================================================#----
# 3. UniProt function (one query per gene)                                     #----
#==============================================================================#----
genes_u <- genes_loci[!duplicated(genes_loci$ensg), c("ensg", "symbol")]
genes_u <- genes_u[order(genes_u$symbol), ]

get_uniprot <- function(gene) {
  r <- tryCatch(read.delim(uniprot_url(gene), quote = "", fill = TRUE, check.names = FALSE),
                error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) {
    return(data.frame(symbol = gene, uniprot = NA, protein_name = NA, function_uniprot = NA, go_bp = NA))
  }
  r <- r[order(r[, 2] != gene), ]                  # entry with this primary gene name first
  data.frame(symbol = gene, uniprot = r[1, 1], protein_name = r[1, 3],
             function_uniprot = r[1, 4], go_bp = r[1, 5])
}
symbols_u <- unique(genes_u$symbol)               # one query per gene name
up_list <- vector("list", length(symbols_u))
for (i in seq_along(symbols_u)) {
  up_list[[i]] <- get_uniprot(symbols_u[i])
  Sys.sleep(0.2)                                   # be gentle with the API
}
up_tab <- do.call(rbind, up_list)
stopifnot(nrow(up_tab) == length(symbols_u), !anyDuplicated(up_tab$symbol))
sum(is.na(up_tab$uniprot))                         # genes without a reviewed UniProt entry

kw_tf        <- "transcription factor|dna-binding transcription"
kw_appetite  <- "appetite|food intake|feeding|satiety|hunger|\\beating|energy homeostasis|energy balance|leptin|melanocortin|obesity|body weight"
kw_metabol   <- "insulin|glucose homeostasis|lipid metabolism|adipo"
kw_pregnancy <- "pregnan|placent|trophoblast|decidua|lactation"
txt <- tolower(paste(up_tab$function_uniprot, up_tab$go_bp))
up_tab$flag_tf_uniprot <- grepl(kw_tf,        txt, perl = TRUE)
up_tab$flag_appetite   <- grepl(kw_appetite,  txt, perl = TRUE)
up_tab$flag_metabol    <- grepl(kw_metabol,   txt, perl = TRUE)
up_tab$flag_pregnancy  <- grepl(kw_pregnancy, txt, perl = TRUE)
colSums(up_tab[, grep("^flag_", colnames(up_tab))])
write.csv(up_tab, file.path(dir_out, "uniprot_genes_true_maternal.csv"), row.names = FALSE)

#==============================================================================#----
# 4. Human Protein Atlas (one query per Ensembl ID)                            #----
#==============================================================================#----
get_hpa <- function(ensg) {
  r <- tryCatch(read.delim(hpa_url(ensg), check.names = FALSE, quote = ""), error = function(e) NULL)
  if (!is.null(r) && "Ensembl" %in% colnames(r)) r <- r[r$Ensembl == ensg, , drop = FALSE]
  if (is.null(r) || nrow(r) == 0) return(data.frame(ensg = ensg, hpa_found = FALSE))
  data.frame(ensg = ensg, hpa_found = TRUE, r[1, , drop = FALSE], check.names = FALSE)
}
hpa_list <- vector("list", nrow(genes_u))
for (i in seq_len(nrow(genes_u))) {
  hpa_list[[i]] <- get_hpa(genes_u$ensg[i])
  Sys.sleep(0.2)
}
hpa_all_cols <- unique(unlist(lapply(hpa_list, colnames)))
hpa_tab <- do.call(rbind, lapply(hpa_list, function(d) {
  d[setdiff(hpa_all_cols, colnames(d))] <- NA
  d[, hpa_all_cols]
}))
hpa_tab <- hpa_tab[, !(colnames(hpa_tab) %in% c("Gene", "Ensembl"))]
sum(!hpa_tab$hpa_found)                            # genes not in HPA

pl_col <- grep("placenta", colnames(hpa_tab), ignore.case = TRUE, value = TRUE)[1]
hpa_tab$placenta_ntpm  <- if (!is.na(pl_col)) suppressWarnings(as.numeric(hpa_tab[[pl_col]])) else NA
hpa_tab$flag_tf_hpa    <- grepl("Transcription factor", hpa_tab[["Protein class"]], ignore.case = TRUE)
hpa_tab$flag_placenta  <- !is.na(hpa_tab$placenta_ntpm) & hpa_tab$placenta_ntpm >= placenta_min_ntpm
hpa_tab$flag_pl_enrich <- grepl("placenta", hpa_tab[["RNA tissue specific nTPM"]], ignore.case = TRUE)
hpa_tab$hpa_link       <- paste0("https://www.proteinatlas.org/", hpa_tab$ensg)
colSums(hpa_tab[, c("flag_tf_hpa", "flag_placenta", "flag_pl_enrich")])
write.csv(hpa_tab, file.path(dir_out, "hpa_genes_true_maternal.csv"), row.names = FALSE)

#==============================================================================#----
# 5. Table S8: gene x locus with scenario flags, UniProt and HPA               #----
#==============================================================================#----
genes_res <- merge(genes_loci, up_tab,  by = "symbol", all.x = TRUE)
genes_res <- merge(genes_res,  hpa_tab, by = "ensg",   all.x = TRUE)
stopifnot(nrow(genes_res) == nrow(genes_loci))
genes_res$flag_tf <- genes_res$flag_tf_uniprot | genes_res$flag_tf_hpa

# Column order: FUMA columns, locus and scenario columns, UniProt, HPA
fuma_cols <- colnames(genes_fuma)
loci_cols <- c("locus", setdiff(colnames(loci_keep), "locus"))
other     <- setdiff(colnames(genes_res), c(fuma_cols, loci_cols))
genes_res <- genes_res[, c(fuma_cols, loci_cols, other)]

# Most robust loci first, then strongest maternal P, then gene
genes_res <- genes_res[order(-genes_res$n_scenarios, genes_res$min_pval_lm_mat, genes_res$symbol), ]
rownames(genes_res) <- NULL

# Genes at the loci of the main definition (S4), with flags, for a quick look
s4 <- grep("^S4_", scen_names, value = TRUE)
genes_res[genes_res[[s4]], c("locus", "symbol", "type", "protein_name", "flag_tf", "flag_appetite",
                              "flag_pregnancy", "placenta_ntpm")]

write.csv(genes_res, file.path(dir_out, "genes_loci_true_maternal.csv"), row.names = FALSE)
writexl::write_xlsx(list(genes_loci = genes_res), file.path(dir_out, "genes_loci_true_maternal.xlsx"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
