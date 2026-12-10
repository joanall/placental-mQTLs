#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Candidate trans regulatory regions (hotspots) among the
# Bonferroni fetal mQTLs (paired children meta-analysis, cp, P <= 1.2e-14).
#   1. Locus boundaries: FUMA genomic risk loci (4 FUMA jobs, loci renumbered
#      as in step 7, script 3); manual loci: span of their suggestive SNPs
#   2. SNP-level hotspots: one row per fetal locus (SNP side), ranked by the
#      number of trans CpGs it is associated with (trans_d + trans_s); with
#      cis_long CpGs, N chromosomes targeted, lead / top SNP, nearest genes and
#      the most frequent CpG genes
#   3. CpG-level hotspots: one row per CpG, ranked by the number of fetal loci
#      associated with it in trans
#   4. Genes at the top-ranked loci (SNP side): FUMA nearest genes and genes
#      overlapping the locus +/- flank (hg19)
#   5. Selected hotspots for scripts 2-4: the first n_hotspots of the ranking,
#      or the loci listed in hotspot_manual (look at the ranking table first)
#   6. Circos plots: all trans locus -> CpG links (one per locus-CpG, top SNP),
#      and the same with the selected hotspots highlighted
# The ranking counts CpGs, not mQTLs: SNPs in LD at one locus give many mQTLs
# for the same CpG.

# [INPUT]:
#   - results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds (step 7, script 5)
#   - results/7_Fetal_Annotation/3_snp_annot_fetal/snp_annot_fetal_sug.rds (step 7, script 3)
#   - results/7_Fetal_Annotation/2_fuma_output_fetal/part_{1-4}/GenomicRiskLoci.txt, leadSNPs.txt
#   - TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db

# [OUTPUT]: in results/10_Trans_Fetal_mQTLs/1_candidate_regions/:
#   - hotspots_snp_level.csv   : one row per fetal locus, ranked (rank_trans)
#   - hotspots_cpg_level.csv   : one row per trans CpG, ranked (rank_loci)
#   - genes_top_loci.csv       : genes at the n_top_genes first loci (SNP side)
#   - selected_hotspots.csv    : loci analysed in scripts 2-4
#   - selected_hotspots_targets.csv : trans target CpGs of each selected hotspot
#   - barplot_top_loci.png     : trans / cis_long CpGs of the first 20 loci
#   - circos_trans_fetal_all.png / .pdf, circos_trans_fetal_hotspots.png / .pdf

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_mqtl_type_cp, col_hotspot, save_plot()
source("script/00_functions.R")                    # p_bonf
suppressPackageStartupMessages({
  library(ggplot2)
  library(GenomicRanges)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(org.Hs.eg.db)
  library(circlize)
})

dir_fuma <- "results/7_Fetal_Annotation/2_fuma_output_fetal"
dir_out  <- "results/10_Trans_Fetal_mQTLs/1_candidate_regions"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

n_hotspots     <- 4      # first n loci of the ranking analysed in scripts 2-4
hotspot_manual <- NULL   # or e.g. c("401", "m131", "525", "644") to choose them
n_top_genes    <- 20     # loci with genes listed (SNP side)
flank          <- 50e3   # bp added on each side of the locus for in_locus genes
trans_types    <- c("trans_d", "trans_s")

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
mqtl_fet  <- readRDS("results/7_Fetal_Annotation/5_mqtl_annot_fetal/mqtl_annot_fetal_sug.rds")
snp_annot <- readRDS("results/7_Fetal_Annotation/3_snp_annot_fetal/snp_annot_fetal_sug.rds")
mqtl_fet$snp_locus  <- as.character(mqtl_fet$snp_locus)
snp_annot$snp_locus <- as.character(snp_annot$snp_locus)

# Bonferroni fetal mQTLs
mqtl_bn <- mqtl_fet[mqtl_fet$pval_bn_cp, ]
stopifnot(all(mqtl_bn$pval_cp <= p_bonf))
nrow(mqtl_bn)                                      # Bonferroni fetal mQTLs
table(mqtl_bn$mqtl_type)
mqtl_tr <- mqtl_bn[mqtl_bn$mqtl_type %in% trans_types, ]
cat("Trans: mQTLs", nrow(mqtl_tr), "| loci", length(unique(mqtl_tr$snp_locus)),
    "| CpGs", length(unique(mqtl_tr$cpg)), "\n")
# Trans: mQTLs 194926 | loci 890 | CpGs 3122 

#==============================================================================#----
# 1. Locus boundaries (FUMA, 4 jobs renumbered as in step 7)                   #----
#==============================================================================#----
fuma_parts <- paste0("part_", 1:4)
read_part <- function(file) {
  do.call(rbind, lapply(fuma_parts, function(p) {
    x <- read.table(file.path(dir_fuma, p, file), header = TRUE, sep = "\t")
    x$part <- p
    x
  }))
}
fet_lead <- read_part("leadSNPs.txt")
fet_risk <- read_part("GenomicRiskLoci.txt")

# Same renumbering as step 7, script 3: each (part, locus) gets a new number,
# ordered by chromosome and position of its first lead SNP
locus_key_lead <- paste(fet_lead$part, fet_lead$GenomicLocus, sep = "_")
locus_chr      <- tapply(fet_lead$chr, locus_key_lead, function(x) x[1])
locus_start    <- tapply(fet_lead$pos, locus_key_lead, min)
locus_keys     <- names(locus_chr)[order(as.numeric(locus_chr), locus_start)]
locus_new      <- setNames(seq_along(locus_keys), locus_keys)
fet_risk$snp_locus <- as.character(locus_new[paste(fet_risk$part, fet_risk$GenomicLocus, sep = "_")])
stopifnot(!anyNA(fet_risk$snp_locus), !anyDuplicated(fet_risk$snp_locus))
length(locus_new)                                  # 1,164 loci, as in step 7

#==============================================================================#----
# 2. SNP-level hotspots: one row per fetal locus                               #----
#==============================================================================#----
collapse <- function(x) paste(sort(unique(x[!is.na(x) & x != ""])), collapse = ";")
split_genes <- function(x) {
  g <- trimws(unlist(strsplit(as.character(x), "[;:,]")))
  g[!is.na(g) & g != "" & g != "NA"]
}
top_genes <- function(x, n = 5) {                  # most frequent genes, with counts
  g <- split_genes(x)
  if (length(g) == 0) return("")
  tb <- sort(table(g), decreasing = TRUE)[seq_len(min(n, length(unique(g))))]
  paste0(names(tb), " (", as.integer(tb), ")", collapse = ";")
}

loci_bn <- sort(unique(mqtl_bn$snp_locus))
snp_hot <- do.call(rbind, lapply(loci_bn, function(l) {
  d    <- mqtl_bn[mqtl_bn$snp_locus == l, ]
  d_tr <- d[d$mqtl_type %in% trans_types, ]
  top  <- d[which.min(d$pval_cp), ]
  data.frame(snp_locus       = l,
             ano_type        = d$ano_type[1],
             chr             = d$snp_chr[1],
             n_snp           = length(unique(d$snp)),
             n_lead          = length(unique(na.omit(d$snp_lead))),
             top_snp         = top$snp,
             top_snp_rs      = top$snp_rs,
             min_pval        = top$pval_cp,
             n_cpg_all       = length(unique(d$cpg)),
             n_cpg_trans     = length(unique(d_tr$cpg)),
             n_cpg_trans_d   = length(unique(d_tr$cpg[d_tr$mqtl_type == "trans_d"])),
             n_cpg_trans_s   = length(unique(d_tr$cpg[d_tr$mqtl_type == "trans_s"])),
             n_cpg_cis_long  = length(unique(d$cpg[d$mqtl_type == "cis_long"])),
             n_chr_target    = length(unique(d_tr$cpg_chr)),
             snp_genes       = collapse(split_genes(d$snp_gene)),
             top_cpg_genes   = top_genes(d_tr$cpg_gene[!duplicated(d_tr$cpg)]))
}))

# Boundaries: FUMA risk locus, or span of the suggestive SNPs for manual loci
is_fuma <- snp_hot$ano_type == "fuma"
stopifnot(all(snp_hot$snp_locus[is_fuma] %in% fet_risk$snp_locus))
m_risk <- match(snp_hot$snp_locus, fet_risk$snp_locus)
snp_span_start <- tapply(snp_annot$snp_pos, snp_annot$snp_locus, min)
snp_span_end   <- tapply(snp_annot$snp_pos, snp_annot$snp_locus, max)
snp_hot$start <- ifelse(is_fuma, fet_risk$start[m_risk], snp_span_start[snp_hot$snp_locus])
snp_hot$end   <- ifelse(is_fuma, fet_risk$end[m_risk],   snp_span_end[snp_hot$snp_locus])
snp_hot$boundary_source <- ifelse(is_fuma, "fuma_locus", "snp_span")
snp_hot$size_kb <- round((snp_hot$end - snp_hot$start) / 1e3, 1)
# Checks: same chromosome as FUMA; FUMA locus contains our SNPs of the locus
stopifnot(all(as.character(fet_risk$chr[m_risk[is_fuma]]) == as.character(snp_hot$chr[is_fuma])),
          all(snp_hot$start <= snp_span_start[snp_hot$snp_locus]),
          all(snp_hot$end   >= snp_span_end[snp_hot$snp_locus]))

# Ranking by trans CpGs (ties: more trans_d, then smaller P)
snp_hot <- snp_hot[order(-snp_hot$n_cpg_trans, -snp_hot$n_cpg_trans_d, snp_hot$min_pval), ]
snp_hot$rank_trans <- seq_len(nrow(snp_hot))
rownames(snp_hot) <- NULL
head(snp_hot[, c("rank_trans", "snp_locus", "ano_type", "chr", "size_kb", "n_cpg_trans",
                 "n_cpg_trans_d", "n_cpg_trans_s", "n_cpg_cis_long", "n_chr_target", "snp_genes")], 20)
summary(snp_hot$n_cpg_trans)
write.csv(snp_hot, file.path(dir_out, "hotspots_snp_level.csv"), row.names = FALSE)

#==============================================================================#----
# 3. CpG-level hotspots: one row per trans CpG                                 #----
#==============================================================================#----
cpg_tr <- sort(unique(mqtl_tr$cpg))
cpg_hot <- do.call(rbind, lapply(split(mqtl_tr, mqtl_tr$cpg), function(d) {
  data.frame(cpg            = d$cpg[1],
             cpg_chr        = d$cpg_chr[1],
             cpg_pos        = d$cpg_pos[1],
             cpg_gene       = d$cpg_gene[1],
             cpg_gene_group = if ("cpg_gene_group" %in% colnames(d)) d$cpg_gene_group[1] else NA,
             cpg_island_grp = if ("cpg_island_grp" %in% colnames(d)) d$cpg_island_grp[1] else NA,
             n_loci         = length(unique(d$snp_locus)),
             n_loci_trans_d = length(unique(d$snp_locus[d$mqtl_type == "trans_d"])),
             n_chr_loci     = length(unique(d$snp_chr)),
             loci           = collapse(d$snp_locus),
             min_pval       = min(d$pval_cp))
}))
cpg_hot <- cpg_hot[order(-cpg_hot$n_loci, cpg_hot$min_pval), ]
cpg_hot$rank_loci <- seq_len(nrow(cpg_hot))
rownames(cpg_hot) <- NULL
stopifnot(nrow(cpg_hot) == length(cpg_tr))
head(cpg_hot[, c("rank_loci", "cpg", "cpg_gene", "n_loci", "n_chr_loci", "loci")], 20)
table(cut(cpg_hot$n_loci, c(0, 1, 2, 5, 10, Inf)))
write.csv(cpg_hot, file.path(dir_out, "hotspots_cpg_level.csv"), row.names = FALSE)

#==============================================================================#----
# 4. Genes at the top-ranked loci (SNP side)                                   #----
#==============================================================================#----
top_loci <- snp_hot[seq_len(min(n_top_genes, nrow(snp_hot))), ]
gn <- genes(TxDb.Hsapiens.UCSC.hg19.knownGene, single.strand.genes.only = TRUE)
gn$symbol <- mapIds(org.Hs.eg.db, keys = gn$gene_id, column = "SYMBOL", keytype = "ENTREZID")
gn <- gn[!is.na(gn$symbol)]

loc_gr <- GRanges(seqnames = paste0("chr", top_loci$chr),
                  ranges   = IRanges(start = pmax(1, top_loci$start - flank), end = top_loci$end + flank))
hits <- findOverlaps(loc_gr, gn)
in_locus <- data.frame(snp_locus = top_loci$snp_locus[queryHits(hits)],
                       gene      = gn$symbol[subjectHits(hits)],
                       source    = "in_locus")
g_start <- start(gn)[subjectHits(hits)]; g_end <- end(gn)[subjectHits(hits)]
l_start <- top_loci$start[queryHits(hits)]; l_end <- top_loci$end[queryHits(hits)]
in_locus$dist_kb <- round(pmax(0, g_start - l_end, l_start - g_end) / 1e3, 1)

nearest <- do.call(rbind, lapply(top_loci$snp_locus, function(l) {
  g <- unique(split_genes(top_loci$snp_genes[top_loci$snp_locus == l]))
  if (length(g) == 0) return(NULL)
  data.frame(snp_locus = l, gene = g, source = "nearest", dist_kb = NA)
}))
genes_top <- rbind(nearest, in_locus)
genes_top <- do.call(rbind, lapply(split(genes_top, paste(genes_top$snp_locus, genes_top$gene)), function(d) {
  data.frame(snp_locus = d$snp_locus[1], gene = d$gene[1],
             source    = paste(sort(unique(d$source)), collapse = "+"),
             dist_kb   = suppressWarnings(min(d$dist_kb, na.rm = TRUE)))
}))
genes_top$dist_kb[!is.finite(genes_top$dist_kb)] <- NA
genes_top <- merge(genes_top, top_loci[, c("snp_locus", "rank_trans", "chr", "start", "end", "n_cpg_trans")],
                   by = "snp_locus")
genes_top <- genes_top[order(genes_top$rank_trans, is.na(genes_top$dist_kb), genes_top$dist_kb), ]
rownames(genes_top) <- NULL
table(genes_top$source)
tapply(genes_top$gene, genes_top$rank_trans, function(x) paste(x, collapse = ", "))
write.csv(genes_top, file.path(dir_out, "genes_top_loci.csv"), row.names = FALSE)

#==============================================================================#----
# 5. Selected hotspots (analysed in scripts 2-4)                               #----
#==============================================================================#----
if (is.null(hotspot_manual)) {
  hotspot_ids <- snp_hot$snp_locus[seq_len(n_hotspots)]
} else {
  hotspot_ids <- as.character(hotspot_manual)
  stopifnot(all(hotspot_ids %in% snp_hot$snp_locus))
}
hotspots <- snp_hot[match(hotspot_ids, snp_hot$snp_locus), ]
hotspots$hotspot <- paste0("H", seq_len(nrow(hotspots)), "_locus", hotspots$snp_locus)
hotspots[, c("hotspot", "rank_trans", "chr", "start", "end", "size_kb", "n_cpg_trans", "snp_genes")]
stopifnot(all(hotspots$snp_locus %in% top_loci$snp_locus))   # genes listed for every hotspot

# Trans target CpGs of each hotspot (one row per hotspot x CpG, strongest SNP)
targets <- do.call(rbind, lapply(seq_len(nrow(hotspots)), function(i) {
  d <- mqtl_tr[mqtl_tr$snp_locus == hotspots$snp_locus[i], ]
  d <- d[order(d$pval_cp), ]
  d <- d[!duplicated(d$cpg), ]
  cols <- intersect(c("cpg", "cpg_chr", "cpg_pos", "cpg_gene", "cpg_gene_group", "cpg_island_grp",
                      "mqtl_type", "snp", "snp_rs", "coef_cp", "pval_cp"), colnames(d))
  data.frame(hotspot = hotspots$hotspot[i], snp_locus = hotspots$snp_locus[i], d[, cols])
}))
rownames(targets) <- NULL
stopifnot(all(table(targets$hotspot)[hotspots$hotspot] == hotspots$n_cpg_trans))
table(targets$hotspot)

write.csv(hotspots, file.path(dir_out, "selected_hotspots.csv"),         row.names = FALSE)
write.csv(targets,  file.path(dir_out, "selected_hotspots_targets.csv"), row.names = FALSE)

#==============================================================================#----
# 6. Plots                                                                     #----
#==============================================================================#----
# 6.1 Barplot: trans and cis_long CpGs of the first 20 loci
top20 <- snp_hot[seq_len(min(20, nrow(snp_hot))), ]
lab20 <- paste0(top20$snp_locus, " (chr", top20$chr, ") ", sub(";.*", "", top20$snp_genes))
bar_df <- rbind(data.frame(locus = lab20, type = "trans_d",  n = top20$n_cpg_trans_d),
                data.frame(locus = lab20, type = "trans_s",  n = top20$n_cpg_trans_s),
                data.frame(locus = lab20, type = "cis_long", n = top20$n_cpg_cis_long))
bar_df$locus <- factor(bar_df$locus, levels = rev(lab20))
bar_df$type  <- factor(bar_df$type, levels = c("cis_long", "trans_s", "trans_d"))
p_bar <- ggplot(bar_df, aes(x = n, y = locus, fill = type)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = col_mqtl_type_cp, name = "mQTL type") +
  labs(x = "Number of CpGs (Bonferroni)", y = NULL,
       title = "Fetal loci ranked by number of trans CpGs") +
  theme_classic()
save_plot(p_bar, file.path(dir_out, "barplot_top_loci.png"), width = 8, height = 6)

# 6.2 Circos plots: one link per locus-CpG pair (top SNP of the pair)
links <- mqtl_tr[order(mqtl_tr$pval_cp), ]
links <- links[!duplicated(paste(links$snp_locus, links$cpg)), ]
links <- links[links$snp_chr %in% 1:22 & links$cpg_chr %in% 1:22, ]
links <- links[order(match(links$mqtl_type, c("trans_d", "trans_s"))), ]   # trans_s drawn on top
nrow(links)                                        # locus-CpG links

bed_snp <- data.frame(chr = paste0("chr", links$snp_chr), start = as.numeric(links$snp_pos),
                      end = as.numeric(links$snp_pos) + 1)
bed_cpg <- data.frame(chr = paste0("chr", links$cpg_chr), start = as.numeric(links$cpg_pos),
                      end = as.numeric(links$cpg_pos) + 1)
stopifnot(!anyNA(bed_snp$start), !anyNA(bed_cpg$start))

# Labels of the selected hotspots: first SNP-side gene, else the locus ID
hot_lab <- sub(";.*", "", hotspots$snp_genes)
hot_lab[hot_lab == ""] <- paste0("locus ", hotspots$snp_locus[hot_lab == ""])
lab_hot <- data.frame(chr   = paste0("chr", hotspots$chr),
                      start = round((hotspots$start + hotspots$end) / 2),
                      end   = round((hotspots$start + hotspots$end) / 2) + 1,
                      label = paste0(sub("_locus.*", "", hotspots$hotspot), ": ", hot_lab))
col_hot <- setNames(col_hotspot[seq_len(nrow(hotspots))], hotspots$snp_locus)

draw_circos <- function(highlight) {
  circos.clear()
  circos.par(start.degree = 90, gap.degree = 1.5, track.margin = c(0.005, 0.005))
  circos.initializeWithIdeogram(species = "hg19", chromosome.index = paste0("chr", 1:22),
                                plotType = NULL)
  if (highlight) {
    circos.genomicLabels(lab_hot, labels.column = 4, side = "outside", cex = 0.7,
                         col = col_hot, line_col = col_hot,
                         labels_height = cm_h(1.5), connection_height = mm_h(4))
  }
  circos.genomicIdeogram(species = "hg19", track.height = mm_h(3))
  for (chr in get.all.sector.index()) {
    circos.text(mean(get.cell.meta.data("xlim", sector.index = chr)),
                get.cell.meta.data("ylim", sector.index = chr)[1] - mm_y(2.5),
                sub("chr", "", chr), sector.index = chr, track.index = get.current.track.index(),
                cex = 0.5, facing = "inside", niceFacing = TRUE)
  }
  if (!highlight) {
    link_col <- ifelse(links$mqtl_type == "trans_d",
                       adjustcolor(col_mqtl_type_cp[["trans_d"]], alpha.f = 0.15),
                       adjustcolor(col_mqtl_type_cp[["trans_s"]], alpha.f = 0.5))
    circos.genomicLink(bed_snp, bed_cpg, col = link_col, lwd = 0.4)
    legend("bottomleft", bty = "n", cex = 0.7, legend = c("trans_d (different chr)", "trans_s (same chr, > 2 Mb)"),
           col = col_mqtl_type_cp[c("trans_d", "trans_s")], lwd = 2)
  } else {
    is_hot <- links$snp_locus %in% hotspots$snp_locus
    circos.genomicLink(bed_snp[!is_hot, ], bed_cpg[!is_hot, ], col = adjustcolor("grey70", alpha.f = 0.1), lwd = 0.3)
    circos.genomicLink(bed_snp[is_hot, ], bed_cpg[is_hot, ],
                       col = adjustcolor(col_hot[links$snp_locus[is_hot]], alpha.f = 0.5), lwd = 0.6)
    legend("bottomleft", bty = "n", cex = 0.7,
           legend = paste0(hotspots$hotspot, " (", hotspots$n_cpg_trans, " CpGs)"),
           col = col_hot, lwd = 2)
  }
  title(sprintf("Trans fetal mQTLs (Bonferroni): %d loci -> %d CpGs",
                length(unique(links$snp_locus)), length(unique(links$cpg))), cex.main = 0.9)
  circos.clear()
}

save_circos <- function(file, highlight) {
  if (grepl("\\.png$", file)) png(file, width = 8, height = 8, units = "in", res = 300)
  if (grepl("\\.pdf$", file)) pdf(file, width = 8, height = 8)
  on.exit({ dev.off(); circos.clear() })
  draw_circos(highlight)
}
save_circos(file.path(dir_out, "circos_trans_fetal_all.png"),      highlight = FALSE)
save_circos(file.path(dir_out, "circos_trans_fetal_all.pdf"),      highlight = FALSE)
save_circos(file.path(dir_out, "circos_trans_fetal_hotspots.png"), highlight = TRUE)
save_circos(file.path(dir_out, "circos_trans_fetal_hotspots.pdf"), highlight = TRUE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
