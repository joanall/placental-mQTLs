#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Maternal loci (SNP side) of all the candidate maternal mQTLs
# (1,575; step 8, script 9), with one TRUE/FALSE column per definition of
# true maternal (S0-S8): TRUE if the locus has at least one mQTL classified as
# maternal in that scenario. These are trans mQTLs, so a maternal mechanism
# would act through genes at the maternal variant, not at the CpG.
#   1. Locus table, one row per maternal locus (FUMA or manual locus, step 7):
#      - FUMA loci: start / end of the FUMA genomic risk locus (GenomicRiskLoci.txt)
#      - manual loci: first and last position of our suggestive SNPs of the locus
#      with candidate SNPs, CpGs, lead SNPs, FUMA nearest genes, CpG genes and
#      the strongest maternal and fetal P
#   2. One TRUE/FALSE column per scenario, N maternal mQTLs and CpGs per
#      scenario, and n_scenarios
#   3. Circos plot of the true maternal mQTLs of one scenario (circos_scenario,
#      default the main definition S4): one link per maternal locus -> CpG,
#      coloured by the direction of the maternal effect on DNAm
# Genes at each locus (FUMA genes.txt), with UniProt and HPA, are in script 2.

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds (step 8, script 9;
#     same data as true_maternal_scenarios_mqtls_meta.xlsx)
#   - results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds (step 7)
#   - results/7_Maternal_Annotation/2_fuma_output_maternal/GenomicRiskLoci.txt (FUMA)

# [OUTPUT]: in results/9_Downstream_True_Maternal/1_loci/:
#   - loci_all_candidates_scenarios.csv / .xlsx : one row per maternal locus of
#     the candidates; per scenario: TRUE/FALSE, N maternal mQTLs and CpGs;
#     n_scenarios (number of scenarios in which the locus is maternal)
#   - loci_scenarios_summary.csv : N loci per scenario
#   - circos_true_maternal_<scenario>.png / .pdf

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_dnam_dir
suppressPackageStartupMessages(library(circlize))

dir_fuma <- "results/7_Maternal_Annotation/2_fuma_output_maternal"
dir_out  <- "results/9_Downstream_True_Maternal/1_loci"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

circos_scenario <- "S4_mat1e8_fet005_consist"     # scenario drawn in the circos plot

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
# 4. Circos plot: maternal loci -> target CpGs (one scenario)                  #----
#==============================================================================#----
# 4.1 True maternal mQTLs of the scenario; one link per locus-CpG pair, drawn
#     from its strongest SNP
stopifnot(paste0("origin_", circos_scenario) %in% colnames(cand))
true_mat_meta <- cand[cand[[paste0("origin_", circos_scenario)]] == "maternal", ]
cat("Circos:", circos_scenario, "-", nrow(true_mat_meta), "mQTLs\n")
pairs <- true_mat_meta[order(true_mat_meta$pval_lm_mat), ]
pairs$pair <- paste(pairs$snp_locus_mat, pairs$CpG, sep = "_")
pairs <- pairs[!duplicated(pairs$pair), ]
nrow(pairs)                                        # locus-CpG pairs (links)
stopifnot(all(c("snp_chr", "snp_pos", "cpg_chr", "cpg_pos") %in% colnames(pairs)))

bed_snp <- data.frame(chr   = paste0("chr", pairs$snp_chr),
                      start = as.numeric(pairs$snp_pos),
                      end   = as.numeric(pairs$snp_pos) + 1)
bed_cpg <- data.frame(chr   = paste0("chr", pairs$cpg_chr),
                      start = as.numeric(pairs$cpg_pos),
                      end   = as.numeric(pairs$cpg_pos) + 1)
stopifnot(!anyNA(bed_snp$start), !anyNA(bed_cpg$start))
# Link colour: direction of the maternal effect (per copy of ea_key);
# colours from col_dnam_dir in 00_template_plot.R
col_up   <- col_dnam_dir[["hyper"]]                # higher DNAm
col_down <- col_dnam_dir[["hypo"]]                 # lower DNAm
link_col <- ifelse(pairs$coef_lm_mat > 0, col_up, col_down)

# 4.2 Labels: SNP-side gene at each locus (FUMA nearest gene, else the locus ID)
#     and CpG gene at each CpG (else the CpG ID)
first_gene <- function(x) sub("[;:,].*", "", x)
loci_scen <- loci[loci$locus %in% pairs$snp_locus_mat, ]
snp_gene_lab <- first_gene(loci_scen$nearest_genes)
snp_gene_lab[is.na(snp_gene_lab) | snp_gene_lab == ""] <- paste0("locus ", loci_scen$locus[is.na(snp_gene_lab) | snp_gene_lab == ""])
lab_snp <- data.frame(chr   = paste0("chr", loci_scen$chr),
                      start = round((loci_scen$start + loci_scen$end) / 2),
                      end   = round((loci_scen$start + loci_scen$end) / 2) + 1,
                      label = snp_gene_lab,
                      col   = "black")

cpg_u   <- pairs[!duplicated(pairs$CpG), ]
cpg_lab <- first_gene(cpg_u$cpg_gene)
cpg_lab[is.na(cpg_lab) | cpg_lab == ""] <- cpg_u$CpG[is.na(cpg_lab) | cpg_lab == ""]
lab_cpg <- data.frame(chr = paste0("chr", cpg_u$cpg_chr), start = cpg_u$cpg_pos, end = cpg_u$cpg_pos + 1,
                      label = cpg_lab, col = "grey40")

lab_all <- rbind(lab_snp, lab_cpg)

# 4.3 Draw
draw_circos <- function() {
  circos.clear()
  circos.par(start.degree = 90, gap.degree = 1.5, track.margin = c(0.005, 0.005))
  circos.initializeWithIdeogram(species = "hg19", chromosome.index = paste0("chr", 1:22),
                                plotType = NULL)
  circos.genomicLabels(lab_all, labels.column = 4, side = "outside",
                       col = lab_all$col, line_col = lab_all$col, cex = 0.6,
                       labels_height = cm_h(1.8), connection_height = mm_h(4))
  circos.genomicIdeogram(species = "hg19", track.height = mm_h(3))
  # Chromosome numbers, written just inside the ideogram (no extra track)
  for (chr in get.all.sector.index()) {
    circos.text(mean(get.cell.meta.data("xlim", sector.index = chr)),
                get.cell.meta.data("ylim", sector.index = chr)[1] - mm_y(2.5),
                sub("chr", "", chr), sector.index = chr,
                track.index = get.current.track.index(),
                cex = 0.5, facing = "inside", niceFacing = TRUE)
  }
  circos.genomicLink(bed_snp, bed_cpg, col = adjustcolor(link_col, alpha.f = 0.7),
                     lwd = 1.5, directional = 1, arr.length = 0.15)
  legend("bottomleft", bty = "n", cex = 0.7,
         legend = c("Maternal SNP -> CpG: higher DNAm", "Maternal SNP -> CpG: lower DNAm",
                    "SNP-side gene (maternal locus)", "CpG gene"),
         col = c(col_up, col_down, "black", "grey40"), lwd = c(2, 2, NA, NA),
         pch = c(NA, NA, 15, 15))
  title(sprintf("True maternal mQTLs (%s): %d loci -> %d CpGs", circos_scenario,
                length(unique(pairs$snp_locus_mat)), length(unique(pairs$CpG))), cex.main = 0.9)
  circos.clear()
}

# Save: the device is always closed, even if drawing fails
save_circos <- function(file) {
  if (grepl("\\.png$", file)) png(file, width = 8, height = 8, units = "in", res = 300)
  if (grepl("\\.pdf$", file)) pdf(file, width = 8, height = 8)
  on.exit({ dev.off(); circos.clear() })
  draw_circos()
}

save_circos(file.path(dir_out, paste0("circos_true_maternal_", circos_scenario, ".png")))
save_circos(file.path(dir_out, paste0("circos_true_maternal_", circos_scenario, ".pdf")))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
