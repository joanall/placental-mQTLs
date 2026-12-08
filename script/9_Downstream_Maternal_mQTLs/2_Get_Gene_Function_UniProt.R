#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Function of the genes at the maternal loci of the final true
# maternal mQTLs (genes from script 1), from UniProt (reviewed human entries):
#   1. Per gene: UniProt accession, protein name, function summary and GO
#      biological process (one query per gene; needs internet access)
#   2. Keyword flags in the function and GO text: appetite / energy balance,
#      metabolism, pregnancy / placenta; link to the Human Protein Atlas to
#      read each gene
#   3. One table: gene x locus (from script 1) with function and flags
# Genes without a reviewed UniProt entry (non-coding genes, pseudogenes,
# antisense) get NA. Keyword flags only help to prioritise reading: they are
# not evidence of a mechanism.

# [INPUT]:
#   - results/9_Downstream_True_Maternal/1_loci_genes/genes_loci_true_maternal.csv (script 1)
#   - UniProt REST API (https://rest.uniprot.org)

# [OUTPUT]: in results/9_Downstream_True_Maternal/2_gene_function/:
#   - uniprot_genes_true_maternal.csv  : one row per gene, UniProt function and flags
#   - genes_function_true_maternal.csv : one row per gene x locus, with locus
#                                        information, function, flags and HPA link

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_in  <- "results/9_Downstream_True_Maternal/1_loci_genes"
dir_out <- "results/9_Downstream_True_Maternal/2_gene_function"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# Needs internet access: test query for one gene (LEP); stops here if it fails.
# (The bare address https://rest.uniprot.org can answer 403 even when queries work.)
test_url <- paste0("https://rest.uniprot.org/uniprotkb/search?format=tsv&fields=accession&size=1",
                   "&query=", URLencode("gene_exact:LEP AND organism_id:9606", reserved = TRUE))
test_res <- tryCatch(read.delim(test_url), error = function(e) NULL)
if (is.null(test_res) || nrow(test_res) == 0) {
  stop("UniProt query failed: run this script on a node with internet access")
}

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
genes_loc <- read.csv(file.path(dir_in, "genes_loci_true_maternal.csv"))
genes_u   <- sort(unique(genes_loc$gene))
length(genes_u)                                    # genes to query

#==============================================================================#----
# 1. Function from UniProt                                                     #----
#==============================================================================#----
get_uniprot <- function(gene) {
  q <- paste0("gene_exact:", gene, " AND organism_id:9606 AND reviewed:true")
  u <- paste0("https://rest.uniprot.org/uniprotkb/search?format=tsv",
              "&fields=accession,gene_primary,protein_name,cc_function,go_p",
              "&query=", URLencode(q, reserved = TRUE))
  res <- tryCatch(read.delim(u, quote = "", fill = TRUE, check.names = FALSE),
                  error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) {
    return(data.frame(gene = gene, uniprot = NA, gene_uniprot = NA, protein_name = NA,
                      function_uniprot = NA, go_bp = NA))
  }
  res <- res[order(res[, 2] != gene), ]            # entry with this primary gene name first
  data.frame(gene = gene, uniprot = res[1, 1], gene_uniprot = res[1, 2],
             protein_name = res[1, 3], function_uniprot = res[1, 4], go_bp = res[1, 5])
}

fun_list <- vector("list", length(genes_u))
for (i in seq_along(genes_u)) {
  fun_list[[i]] <- get_uniprot(genes_u[i])
  Sys.sleep(0.2)                                   # be gentle with the API
}
fun_tab <- do.call(rbind, fun_list)
stopifnot(nrow(fun_tab) == length(genes_u))
sum(is.na(fun_tab$uniprot))                        # genes without a reviewed entry
fun_tab$gene[is.na(fun_tab$uniprot)]

#==============================================================================#----
# 2. Keyword flags and HPA link                                                #----
#==============================================================================#----
kw_appetite  <- "appetite|food intake|feeding|satiety|hunger|\\beating|energy homeostasis|energy balance|leptin|melanocortin|obesity|body weight"
kw_metabol   <- "insulin|glucose homeostasis|lipid metabolism|adipo"
kw_pregnancy <- "pregnan|placent|trophoblast|decidua|lactation"
txt <- tolower(paste(fun_tab$function_uniprot, fun_tab$go_bp))
fun_tab$flag_appetite  <- grepl(kw_appetite,  txt, perl = TRUE)
fun_tab$flag_metabol   <- grepl(kw_metabol,   txt, perl = TRUE)
fun_tab$flag_pregnancy <- grepl(kw_pregnancy, txt, perl = TRUE)
fun_tab$hpa_link       <- paste0("https://www.proteinatlas.org/search/", fun_tab$gene)
colSums(fun_tab[, c("flag_appetite", "flag_metabol", "flag_pregnancy")])

write.csv(fun_tab, file.path(dir_out, "uniprot_genes_true_maternal.csv"), row.names = FALSE)

#==============================================================================#----
# 3. Gene x locus table with function                                          #----
#==============================================================================#----
genes_res <- merge(genes_loc, fun_tab, by = "gene", all.x = TRUE)
stopifnot(nrow(genes_res) == nrow(genes_loc))
# Sorted as in script 1: locus (strongest maternal P first), then inside-locus genes first
genes_res <- genes_res[order(genes_res$min_pval_lm_mat, is.na(genes_res$dist_kb), genes_res$dist_kb), ]
rownames(genes_res) <- NULL

# Flagged genes, for a quick look
genes_res[genes_res$flag_appetite | genes_res$flag_metabol | genes_res$flag_pregnancy,
          c("locus", "gene", "source", "dist_kb", "protein_name",
            "flag_appetite", "flag_metabol", "flag_pregnancy")]

write.csv(genes_res, file.path(dir_out, "genes_function_true_maternal.csv"), row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
