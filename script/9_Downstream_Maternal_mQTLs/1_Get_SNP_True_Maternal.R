#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Genes at the maternal loci (SNP side) of the final true
# maternal mQTLs (step 8, script 11; definition S4: maternal adjusted P < 1e-8,
# fetal adjusted P >= 0.05, same direction in BiSC and INMA, Q P >= 0.05), and
# their function. These are trans mQTLs, so a maternal mechanism would act
# through genes at the maternal variant, not at the CpG.
#   1. Locus table: one row per maternal locus (FUMA or manual locus, step 7),
#      with boundaries from all locus SNPs, true maternal SNPs, lead SNPs,
#      target CpGs and their genes, and the strongest maternal meta P-value
#   2. Genes per locus:
#      - nearest:  FUMA nearest gene of the true maternal SNPs (snp_gene_mat)
#      - in_locus: genes overlapping the locus +/- flank (hg19 UCSC genes),
#                  with their distance to the locus (0 = inside the locus)
#   3. Function of each gene from UniProt (reviewed human entries): protein
#      name, function summary, GO biological process; keyword flags for
#      appetite / energy balance, metabolism and pregnancy / placenta; link to
#      the Human Protein Atlas to read each gene
# Gene position does not show regulation: check genes of interest with eQTL /
# chromatin-interaction mapping (FUMA) or GTEx before concluding.

# [INPUT]:
#   - results/8_Maternal_mQTLs/true_mat_mqtls_meta.rds (step 8, script 11)
#   - results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds
#   - TxDb.Hsapiens.UCSC.hg19.knownGene, org.Hs.eg.db

# [OUTPUT]: in results/9_Downstream_True_Maternal/1_snp_genes/:
#   - loci_true_maternal.csv     : one row per maternal locus
#   - genes_snp_true_maternal.csv : one row per gene x locus, with function,
#                                   flags and HPA link

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(TxDb.Hsapiens.UCSC.hg19.knownGene)
  library(org.Hs.eg.db)
})

dir_out <- "results/9_Downstream_True_Maternal/1_snp_genes"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

flank <- 50e3        # bp added on each side of the locus for in_locus genes

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
true_mat_meta <- readRDS("results/8_Maternal_mQTLs/true_mat_mqtls_meta.rds")
snp_annot     <- readRDS("results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds")
nrow(true_mat_meta)                                # 84 mQTLs (S4)
length(unique(true_mat_meta$CpG))                  # 15 CpGs
stopifnot(!anyNA(true_mat_meta$snp_locus_mat))

true_mat_meta$snp_locus_mat <- as.character(true_mat_meta$snp_locus_mat)
snp_annot$snp_locus         <- as.character(snp_annot$snp_locus)
loci_ids <- sort(unique(true_mat_meta$snp_locus_mat))
length(loci_ids)                                   # 13 loci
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
  all_snps <- snp_annot[snp_annot$snp_locus == l, ]          # all locus SNPs (step 7)
  data.frame(locus           = l,
             ano_type        = unique(all_snps$ano_type)[1],  # fuma / manual
             chr             = unique(all_snps$snp_chr)[1],
             start           = min(all_snps$snp_pos),
             end             = max(all_snps$snp_pos),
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
loci$size_kb <- round((loci$end - loci$start) / 1e3, 1)
loci <- loci[order(loci$min_pval_lm_mat), ]
table(loci$ano_type)                               # FUMA and manual loci
summary(loci$size_kb)
table(loci$n_cpg)                                  # loci targeting several CpGs (hubs)
# 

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

#==============================================================================#----
# 3. Function from UniProt and flags                                           #----
#==============================================================================#----
# Needs internet access (check: should return TRUE)
!is.null(tryCatch(readLines("https://rest.uniprot.org", n = 1), error = function(e) NULL))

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

genes_u  <- sort(unique(genes_loc$gene))
fun_list <- vector("list", length(genes_u))
for (i in seq_along(genes_u)) {
  fun_list[[i]] <- get_uniprot(genes_u[i])
  Sys.sleep(0.2)
}
fun_tab <- do.call(rbind, fun_list)
sum(is.na(fun_tab$uniprot))                        # non-coding genes, pseudogenes, antisense
fun_tab$gene[is.na(fun_tab$uniprot)]

kw_appetite  <- "appetite|food intake|feeding|satiety|hunger|\\beating|energy homeostasis|energy balance|leptin|melanocortin|obesity|body weight"
kw_metabol   <- "insulin|glucose homeostasis|lipid metabolism|adipo"
kw_pregnancy <- "pregnan|placent|trophoblast|decidua|lactation"
txt <- tolower(paste(fun_tab$function_uniprot, fun_tab$go_bp))
fun_tab$flag_appetite  <- grepl(kw_appetite,  txt, perl = TRUE)
fun_tab$flag_metabol   <- grepl(kw_metabol,   txt, perl = TRUE)
fun_tab$flag_pregnancy <- grepl(kw_pregnancy, txt, perl = TRUE)
fun_tab$hpa_link       <- paste0("https://www.proteinatlas.org/search/", fun_tab$gene)
colSums(fun_tab[, c("flag_appetite", "flag_metabol", "flag_pregnancy")])

genes_res <- merge(genes_loc, fun_tab, by = "gene", all.x = TRUE)
genes_res <- merge(genes_res, loci[, c("locus", "chr", "start", "end", "lead_snps", "n_cpg",
                                       "cpgs", "cpg_genes", "min_pval_lm_mat")], by = "locus")
stopifnot(nrow(genes_res) == nrow(genes_loc))
# Sorted by locus (strongest maternal P first), then inside-locus genes first
genes_res <- genes_res[order(genes_res$min_pval_lm_mat, is.na(genes_res$dist_kb), genes_res$dist_kb), ]

# Genes at each locus, one line per locus
gene_list <- tapply(genes_res$gene, genes_res$locus, function(x) paste(unique(x), collapse = ", "))
data.frame(locus = loci$locus, chr = loci$chr, cpg_genes = loci$cpg_genes,
           snp_genes = gene_list[loci$locus], row.names = NULL)

write.csv(loci, file.path(dir_out, "loci_true_maternal.csv"), row.names = FALSE)
write.csv(genes_res, file.path(dir_out, "genes_snp_true_maternal.csv"), row.names = FALSE)

# locus ano_type chr     start       end n_snp_locus n_snp_true           lead_snps n_cpg                             cpgs cpg_genes  nearest_genes min_pval_lm_mat size_kb
# 9    536     fuma  20  44964266  45115610          12         12 rs10154015;rs467245     3 cg01483656;cg06238316;cg09352518    ZNF714 SLC35C2;ZNF840        1.65e-11   151.3
# 8     47     fuma   2  18032792  18032792           1          1          rs12465254     1                       cg21637826      TBCD          KCNS3        2.57e-10     0.0
# 12    80     fuma   2 234991482 234999374           7          6            rs250958     1                       cg00949755  CYB561D1           SPP2        2.63e-10     7.9
# 6    382     fuma  12 129729502 129729502           1          1          rs10847811     1                       cg06531870                 TMEM132D        3.08e-10     0.0
# 10   565     fuma  22  50149159  51064915         277          1           rs6151419     1                       cg15010883   ANKRD11           ARSA        3.32e-10   915.8
# 2    168     fuma   5 168309626 168309626           1          1           rs2938774     1                       cg08106392    CAMK2B          SLIT3        9.54e-10     0.0
# 5    318     fuma  10  44437232  44437232           1          1           rs2863230     1                       cg04727865    HOXC13      LINC00841        1.39e-09     0.0
# 4    220     fuma   7  27612752  27638695          28         28           rs7806605     1                       cg10047458                   HIBADH        1.78e-09    25.9
# 11    78     fuma   2 227880543 227883910           5          5          rs13393894     1                       cg17149422                   COL4A4        2.91e-09     3.4
# 7    441     fuma  16   9771275   9795522           9          3           rs1420048     1                       cg16153549             RP11-297M9.1        3.19e-09    24.2
# 13    87     fuma   3   2677700   2684314           7          2           rs9866315     1                       cg03475216                    CNTN4        3.51e-09     6.6
# 1     13     fuma   1  57663192  57664972           5          4            rs522782     1                       cg14343878 LOC284395           DAB1        4.27e-09     1.8
# 3    192     fuma   6  88571289  88571289           1          1          rs77565838     1                       cg18815657   FAM169A     AL138919.1        5.61e-09     0.0

#==============================================================================#----
# 4. Circos plot: maternal loci -> target CpGs                                 #----
#==============================================================================#----
library(circlize)

# 4.1 One link per locus-CpG pair, drawn from its strongest SNP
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

# 4.3 Draw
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

while (!is.null(dev.list())) dev.off()             # close any device left open by the failed run
save_circos(file.path(dir_out, "circos_true_maternal.png"))
save_circos(file.path(dir_out, "circos_true_maternal.pdf"))


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----