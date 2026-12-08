#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Maternal loci (SNP side) of the final true maternal mQTLs
# (step 8, script 11; definition S4: maternal adjusted P < 1e-8, fetal adjusted
# P >= 0.05, same direction in BiSC and INMA, Q P >= 0.05), the genes at each
# locus, and a circos plot of the maternal loci and their target CpGs. These
# are trans mQTLs, so a maternal mechanism would act through genes at the
# maternal variant, not at the CpG.
#   1. Locus table: one row per maternal locus (FUMA or manual locus, step 7).
#      Boundaries:
#      - FUMA loci: start / end of the genomic risk locus in FUMA
#        (GenomicRiskLoci.txt): all SNPs in LD (r2 >= 0.6) with the
#        independent significant SNPs, including reference panel SNPs
#      - manual loci: first and last position of our suggestive SNPs of the
#        locus (no FUMA boundaries)
#      plus true maternal SNPs, lead SNPs, target CpGs and their genes, and
#      the strongest maternal meta P-value
#   2. Genes per locus:
#      - nearest:  FUMA nearest gene of the true maternal SNPs (snp_gene_mat)
#      - in_locus: genes overlapping the locus +/- flank (hg19 UCSC genes),
#                  with their distance to the locus (0 = inside the locus)
#   3. Circos plot: one link per maternal locus -> target CpG, coloured by the
#      direction of the maternal effect on DNAm
# Gene function (UniProt) is added in script 2.
# Gene position does not show regulation: check genes of interest with eQTL /
# chromatin-interaction mapping (FUMA) or GTEx before concluding.

# [INPUT]:
#   - results/8_Maternal_mQTLs/true_mat_mqtls_meta.rds (step 8, script 11)
#   - results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds (step 7)
#   - results/7_Maternal_Annotation/2_fuma_output_maternal/GenomicRiskLoci.txt (FUMA)
#   - TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db

# [OUTPUT]: in results/9_Downstream_True_Maternal/1_loci_genes/:
#   - loci_true_maternal.csv       : one row per maternal locus
#   - genes_loci_true_maternal.csv : one row per gene x locus (source, distance)
#   - circos_true_maternal.png / .pdf

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_dnam_dir
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(org.Hs.eg.db)
  library(circlize)
})

dir_fuma <- "results/7_Maternal_Annotation/2_fuma_output_maternal"
dir_out  <- "results/9_Downstream_True_Maternal/1_loci_genes"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

flank <- 50e3        # bp added on each side of the locus for in_locus genes

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
true_mat_meta <- readRDS("results/8_Maternal_mQTLs/true_mat_mqtls_meta.rds")
snp_annot     <- readRDS("results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds")
fuma_loci     <- read.delim(file.path(dir_fuma, "GenomicRiskLoci.txt"))
nrow(true_mat_meta)                                # true maternal mQTLs (S4)
length(unique(true_mat_meta$CpG))                  # CpGs
stopifnot(!anyNA(true_mat_meta$snp_locus_mat),
          all(c("GenomicLocus", "chr", "start", "end") %in% colnames(fuma_loci)))

true_mat_meta$snp_locus_mat <- as.character(true_mat_meta$snp_locus_mat)
snp_annot$snp_locus         <- as.character(snp_annot$snp_locus)
fuma_loci$GenomicLocus      <- as.character(fuma_loci$GenomicLocus)
loci_ids <- sort(unique(true_mat_meta$snp_locus_mat))
length(loci_ids)                                   # maternal loci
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
  tm       <- true_mat_meta[true_mat_meta$snp_locus_mat == l, ]
  all_snps <- snp_annot[snp_annot$snp_locus == l, ]          # our suggestive SNPs of the locus (step 7)
  data.frame(locus           = l,
             ano_type        = unique(all_snps$ano_type)[1],  # fuma / manual
             chr             = unique(all_snps$snp_chr)[1],
             snp_start       = min(all_snps$snp_pos),         # span of our SNPs
             snp_end         = max(all_snps$snp_pos),
             n_snp_locus     = nrow(all_snps),
             n_snp_true      = length(unique(tm$snp_key)),
             lead_snps       = collapse(tm$snp_lead_mat),
             n_cpg           = length(unique(tm$CpG)),
             cpgs            = collapse(tm$CpG),
             cpg_genes       = collapse(split_genes(tm$cpg_gene)),
             nearest_genes   = collapse(split_genes(tm$snp_gene_mat)),
             min_pval_lm_mat = min(tm$pval_lm_mat))
}))
stopifnot(nrow(loci) == length(loci_ids), !anyNA(loci$chr))

# 1.1 Boundaries: FUMA genomic risk locus for FUMA loci, span of our SNPs for manual loci
is_fuma <- loci$ano_type == "fuma"
stopifnot(all(loci$locus[is_fuma] %in% fuma_loci$GenomicLocus))
fuma_match <- match(loci$locus, fuma_loci$GenomicLocus)
loci$start <- ifelse(is_fuma, fuma_loci$start[fuma_match], loci$snp_start)
loci$end   <- ifelse(is_fuma, fuma_loci$end[fuma_match],   loci$snp_end)
loci$boundary_source <- ifelse(is_fuma, "fuma_locus", "snp_span")

# Checks: same chromosome as FUMA, and FUMA locus contains all our SNPs of the locus
stopifnot(all(as.character(fuma_loci$chr[fuma_match[is_fuma]]) == as.character(loci$chr[is_fuma])),
          all(loci$start <= loci$snp_start), all(loci$end >= loci$snp_end))

loci$size_kb     <- round((loci$end - loci$start) / 1e3, 1)
loci$snp_size_kb <- round((loci$snp_end - loci$snp_start) / 1e3, 1)
loci <- loci[order(loci$min_pval_lm_mat), ]
table(loci$ano_type)                               # FUMA and manual loci
summary(loci$size_kb)                              # FUMA boundaries
summary(loci$snp_size_kb)                          # span of our SNPs (previous definition)
table(loci$n_cpg)                                  # loci targeting several CpGs (hubs)

#==============================================================================#----
# 2. Genes per locus                                                           #----
#==============================================================================#----
# 2.1 Genes overlapping the locus +/- flank (hg19)
gn <- genes(TxDb.Hsapiens.UCSC.hg19.knownGene, single.strand.genes.only = TRUE)
gn$symbol <- mapIds(org.Hs.eg.db, keys = gn$gene_id, column = "SYMBOL", keytype = "ENTREZID")
gn <- gn[!is.na(gn$symbol)]

loc_gr <- GRanges(seqnames = paste0("chr", loci$chr),
                  ranges   = IRanges(start = pmax(1, loci$start - flank), end = loci$end + flank))
hits <- findOverlaps(loc_gr, gn)

in_locus <- data.frame(locus  = loci$locus[queryHits(hits)],
                       gene   = gn$symbol[subjectHits(hits)],
                       source = "in_locus")
# Distance of the gene to the locus (0 = overlaps the locus itself)
g_start <- start(gn)[subjectHits(hits)]; g_end <- end(gn)[subjectHits(hits)]
l_start <- loci$start[queryHits(hits)];  l_end <- loci$end[queryHits(hits)]
in_locus$dist_kb <- round(pmax(0, g_start - l_end, l_start - g_end) / 1e3, 1)

# 2.2 FUMA nearest genes of the true maternal SNPs (none for manual loci)
nearest <- do.call(rbind, lapply(loci$locus, function(l) {
  g <- split_genes(loci$nearest_genes[loci$locus == l])
  if (length(g) == 0) return(NULL)
  data.frame(locus = l, gene = g, source = "nearest", dist_kb = NA)
}))

# 2.3 One row per gene x locus, with both sources
genes_loc <- rbind(nearest, in_locus)
genes_loc <- do.call(rbind, lapply(split(genes_loc, paste(genes_loc$locus, genes_loc$gene)), function(d) {
  data.frame(locus   = d$locus[1], gene = d$gene[1],
             source  = paste(sort(unique(d$source)), collapse = "+"),
             dist_kb = suppressWarnings(min(d$dist_kb, na.rm = TRUE)))
}))
genes_loc$dist_kb[!is.finite(genes_loc$dist_kb)] <- NA
table(genes_loc$source)                            # nearest only = outside locus +/- flank
length(unique(genes_loc$gene))
setdiff(loci$locus, genes_loc$locus)               # loci without any gene (gene deserts)

# 2.4 Add locus information; sorted by locus (strongest maternal P first), then
#     inside-locus genes first
genes_loc <- merge(genes_loc, loci[, c("locus", "ano_type", "chr", "start", "end", "boundary_source",
                                       "lead_snps", "n_cpg", "cpgs", "cpg_genes", "min_pval_lm_mat")],
                   by = "locus")
genes_loc <- genes_loc[order(genes_loc$min_pval_lm_mat, is.na(genes_loc$dist_kb), genes_loc$dist_kb), ]
rownames(genes_loc) <- NULL

# Genes at each locus, one line per locus
gene_list <- tapply(genes_loc$gene, genes_loc$locus, function(x) paste(unique(x), collapse = ", "))
data.frame(locus = loci$locus, chr = loci$chr, cpg_genes = loci$cpg_genes,
           snp_genes = as.vector(gene_list[loci$locus]), row.names = NULL)

write.csv(loci,      file.path(dir_out, "loci_true_maternal.csv"),       row.names = FALSE)
write.csv(genes_loc, file.path(dir_out, "genes_loci_true_maternal.csv"), row.names = FALSE)

#==============================================================================#----
# 3. Circos plot: maternal loci -> target CpGs                                 #----
#==============================================================================#----
# 3.1 One link per locus-CpG pair, drawn from its strongest SNP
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

# 3.2 Labels: SNP-side gene at each locus (FUMA nearest gene, else the locus ID)
#     and CpG gene at each CpG (else the CpG ID)
first_gene <- function(x) sub("[;:,].*", "", x)
snp_gene_lab <- first_gene(loci$nearest_genes)
snp_gene_lab[is.na(snp_gene_lab) | snp_gene_lab == ""] <- paste0("locus ", loci$locus[is.na(snp_gene_lab) | snp_gene_lab == ""])
lab_snp <- data.frame(chr   = paste0("chr", loci$chr),
                      start = round((loci$start + loci$end) / 2),
                      end   = round((loci$start + loci$end) / 2) + 1,
                      label = snp_gene_lab,
                      col   = "black")

cpg_u   <- pairs[!duplicated(pairs$CpG), ]
cpg_lab <- first_gene(cpg_u$cpg_gene)
cpg_lab[is.na(cpg_lab) | cpg_lab == ""] <- cpg_u$CpG[is.na(cpg_lab) | cpg_lab == ""]
lab_cpg <- data.frame(chr = paste0("chr", cpg_u$cpg_chr), start = cpg_u$cpg_pos, end = cpg_u$cpg_pos + 1,
                      label = cpg_lab, col = "grey40")

lab_all <- rbind(lab_snp, lab_cpg)

# 3.3 Draw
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
  title(sprintf("True maternal mQTLs: %d loci -> %d CpGs", length(unique(pairs$snp_locus_mat)),
                length(unique(pairs$CpG))), cex.main = 0.9)
  circos.clear()
}

# Save: the device is always closed, even if drawing fails
save_circos <- function(file) {
  if (grepl("\\.png$", file)) png(file, width = 8, height = 8, units = "in", res = 300)
  if (grepl("\\.pdf$", file)) pdf(file, width = 8, height = 8)
  on.exit({ dev.off(); circos.clear() })
  draw_circos()
}

save_circos(file.path(dir_out, "circos_true_maternal.png"))
save_circos(file.path(dir_out, "circos_true_maternal.pdf"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
