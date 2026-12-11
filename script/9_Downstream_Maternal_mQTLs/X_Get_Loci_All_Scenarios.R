#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Exploratory (temporary). Maternal loci (SNP side) of ALL the
# candidate maternal mQTLs (1,575; step 8, script 9), with one TRUE/FALSE
# column per definition of true maternal (S0-S8): TRUE if the locus has at
# least one mQTL classified as maternal in that scenario. Shows which loci are
# kept by each definition and which are robust across them.
# Loci and boundaries are built as in 1_Get_Loci_Genes_True_Maternal.R:
#   - FUMA loci: start / end of the FUMA genomic risk locus (GenomicRiskLoci.txt)
#   - manual loci: first and last position of our suggestive SNPs of the locus
# Genes: FUMA nearest genes of the candidate SNPs (no gene overlap or circos
# here; those are in script 1 for the final definition).

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds (step 8, script 9)
#   - results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds (step 7)
#   - results/7_Maternal_Annotation/2_fuma_output_maternal/GenomicRiskLoci.txt (FUMA)

# [OUTPUT]: in results/9_Downstream_True_Maternal/X_loci_all_scenarios/:
#   - loci_all_candidates_scenarios.csv / .xlsx : one row per maternal locus of
#     the candidates; per scenario: TRUE/FALSE, N maternal mQTLs and CpGs;
#     n_scenarios (number of scenarios in which the locus is maternal)
#   - loci_scenarios_summary.csv : N loci per scenario

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_fuma <- "results/7_Maternal_Annotation/2_fuma_output_maternal"
dir_out  <- "results/9_Downstream_True_Maternal/X_loci_all_scenarios"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
cand      <- readRDS("results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds")
snp_annot <- readRDS("results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds")
fuma_loci <- read.delim(file.path(dir_fuma, "GenomicRiskLoci.txt"))
nrow(cand)                                         # 1,575 candidates

scen_cols  <- grep("^origin_S[0-9]", colnames(cand), value = TRUE)
scen_names <- sub("^origin_", "", scen_cols)
scen_names

cand$snp_locus_mat     <- as.character(cand$snp_locus_mat)
snp_annot$snp_locus    <- as.character(snp_annot$snp_locus)
fuma_loci$GenomicLocus <- as.character(fuma_loci$GenomicLocus)

# Candidates without a maternal locus (not expected): reported and left out
sum(is.na(cand$snp_locus_mat))
cand <- cand[!is.na(cand$snp_locus_mat), ]
loci_ids <- sort(unique(cand$snp_locus_mat))
length(loci_ids)                                   # maternal loci of the candidates
stopifnot(all(loci_ids %in% snp_annot$snp_locus))

#==============================================================================#----
# 1. Locus table                                                               #----
#==============================================================================#----
split_genes <- function(x) {
  g <- trimws(unlist(strsplit(as.character(x), "[;:,]")))
  unique(g[!is.na(g) & g != "" & g != "NA"])
}
collapse <- function(x) paste(sort(unique(x[!is.na(x) & x != ""])), collapse = ";")

loci <- do.call(rbind, lapply(loci_ids, function(l) {
  cd       <- cand[cand$snp_locus_mat == l, ]
  all_snps <- snp_annot[snp_annot$snp_locus == l, ]           # our suggestive SNPs of the locus (step 7)
  data.frame(locus           = l,
             ano_type        = unique(all_snps$ano_type)[1],  # fuma / manual
             chr             = unique(all_snps$snp_chr)[1],
             snp_start       = min(all_snps$snp_pos),
             snp_end         = max(all_snps$snp_pos),
             n_mqtl_cand     = nrow(cd),
             n_snp_cand      = length(unique(cd$snp_key)),
             n_cpg_cand      = length(unique(cd$CpG)),
             lead_snps       = collapse(cd$snp_lead_mat),
             cpgs            = collapse(cd$CpG),
             cpg_genes       = collapse(split_genes(cd$cpg_gene)),
             nearest_genes   = collapse(split_genes(cd$snp_gene_mat)),
             min_pval_lm_mat = min(cd$pval_lm_mat),
             min_pval_lm_fet = min(cd$pval_lm_fet))
}))
stopifnot(nrow(loci) == length(loci_ids), !anyNA(loci$chr))

# Boundaries: FUMA genomic risk locus for FUMA loci, span of our SNPs for manual loci
is_fuma <- loci$ano_type == "fuma"
stopifnot(all(loci$locus[is_fuma] %in% fuma_loci$GenomicLocus))
fuma_match <- match(loci$locus, fuma_loci$GenomicLocus)
loci$start <- ifelse(is_fuma, fuma_loci$start[fuma_match], loci$snp_start)
loci$end   <- ifelse(is_fuma, fuma_loci$end[fuma_match],   loci$snp_end)
loci$boundary_source <- ifelse(is_fuma, "fuma_locus", "snp_span")
stopifnot(all(as.character(fuma_loci$chr[fuma_match[is_fuma]]) == as.character(loci$chr[is_fuma])),
          all(loci$start <= loci$snp_start), all(loci$end >= loci$snp_end))
loci$size_kb <- round((loci$end - loci$start) / 1e3, 1)

#==============================================================================#----
# 2. One TRUE/FALSE column per scenario                                        #----
#==============================================================================#----
# TRUE if at least one mQTL of the locus is "maternal" in the scenario
# (maternal_inconsistent / maternal_small_effect count as FALSE); with the
# N maternal mQTLs and CpGs of the locus in that scenario
for (i in seq_along(scen_cols)) {
  is_mat <- cand[[scen_cols[i]]] == "maternal"
  n_mqtl <- table(factor(cand$snp_locus_mat[is_mat], levels = loci$locus))
  n_cpg  <- tapply(cand$CpG[is_mat], factor(cand$snp_locus_mat[is_mat], levels = loci$locus),
                   function(x) length(unique(x)))
  loci[[scen_names[i]]]                   <- as.vector(n_mqtl) > 0
  loci[[paste0("n_mqtl_", scen_names[i])]] <- as.vector(n_mqtl)
  loci[[paste0("n_cpg_",  scen_names[i])]] <- ifelse(is.na(n_cpg), 0, as.vector(n_cpg))
}
loci$n_scenarios <- rowSums(loci[, scen_names])

# Checks: N maternal loci per scenario equals the loci of its maternal mQTLs
for (i in seq_along(scen_cols)) {
  stopifnot(sum(loci[[scen_names[i]]]) ==
              length(unique(cand$snp_locus_mat[cand[[scen_cols[i]]] == "maternal"])))
}

# Column order: locus information, scenario TRUE/FALSE, n_scenarios, counts per scenario
info_cols <- c("locus", "ano_type", "chr", "start", "end", "boundary_source", "size_kb",
               "snp_start", "snp_end", "n_mqtl_cand", "n_snp_cand", "n_cpg_cand",
               "lead_snps", "nearest_genes", "cpg_genes", "cpgs", "min_pval_lm_mat", "min_pval_lm_fet")
count_cols <- c(paste0("n_mqtl_", scen_names), paste0("n_cpg_", scen_names))
loci <- loci[, c(info_cols, scen_names, "n_scenarios", count_cols)]

# Most robust first: maternal in more scenarios, then smaller maternal P
loci <- loci[order(-loci$n_scenarios, loci$min_pval_lm_mat), ]
rownames(loci) <- NULL
table(loci$n_scenarios)                            # loci by number of scenarios
head(loci[, c("locus", "chr", "size_kb", "nearest_genes", "n_cpg_cand", scen_names, "n_scenarios")], 20)

#==============================================================================#----
# 3. Summary per scenario and save                                             #----
#==============================================================================#----
loci_sum <- data.frame(scenario    = scen_names,
                       n_loci      = colSums(loci[, scen_names]),
                       n_loci_fuma = colSums(loci[loci$ano_type == "fuma", scen_names]),
                       n_mqtl      = colSums(loci[, paste0("n_mqtl_", scen_names)]),
                       row.names   = NULL)
loci_sum

write.csv(loci,     file.path(dir_out, "loci_all_candidates_scenarios.csv"), row.names = FALSE)
write.csv(loci_sum, file.path(dir_out, "loci_scenarios_summary.csv"),        row.names = FALSE)
writexl::write_xlsx(list(loci = loci, summary = loci_sum),
                    file.path(dir_out, "loci_all_candidates_scenarios.xlsx"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
