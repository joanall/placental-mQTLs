#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Maternal loci (SNP side) of the 1,575 candidate maternal mQTLs,
# with the true maternal categories of script 6 summarised per locus. These are
# trans mQTLs between two genomes: the SNP is in the maternal genome and the
# CpG in the placenta (fetal genome), so a circos plot (one genome) does not
# apply; the links are drawn between two parallel genomes instead.
#   1. Locus table, one row per maternal locus (FUMA or manual locus, step 7):
#      - boundaries: FUMA genomic risk locus (GenomicRiskLoci.txt) for FUMA
#        loci; first and last position of our suggestive SNPs for manual loci
#      - candidate mQTLs, SNPs, CpGs, lead SNPs, nearest genes, CpG genes
#      - N mQTLs per category and with the P-value flags (P <= 5e-8)
#   2. Two definitions of a true maternal locus:
#      - any  : the locus has at least one true maternal mQTL (true_mat = TRUE).
#               NA if it has none but has discordant_sign mQTLs (manual review)
#      - lead : the category of the lead mQTL of the locus (lowest pval_lm_mat,
#               maternal effect adjusted for the fetal genotype, meta) is a true
#               maternal category. NA if the lead mQTL is discordant_sign
#      "lead" is stricter: every lead-TRUE locus is any-TRUE
#   3. Summary: N loci per definition, lead category, and any vs lead
#   4. Two-genome plots: maternal genome (top, SNPs) -> fetal genome (bottom,
#      CpGs); one link per locus-CpG pair, drawn from its mQTL of lowest
#      pval_lm_mat and coloured by its category:
#      - all candidate pairs
#      - true maternal pairs, labelled with the nearest gene of the locus (top)
#        and the gene of the CpG (bottom)

# [INPUT]:
# - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_class.rds (script 6)
# - results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds (step 7)
# - results/7_Maternal_Annotation/2_fuma_output_maternal/GenomicRiskLoci.txt (FUMA)

# [OUTPUT]: results/8_Maternal_mQTLs/loci_true_maternal/
# - loci_true_maternal.xlsx, sheets:
#     loci         : one row per maternal locus of the candidates; columns:
#                    locus information (locus, ano_type, chr, start, end,
#                    boundary_source, size_kb, snp_start, snp_end), candidates
#                    (n_mqtl_cand, n_snp_cand, n_cpg_cand, lead_snps,
#                    nearest_genes, cpg_genes, cpgs), N mQTLs per category
#                    (n_only_maternal ... n_discordant_sign), n_true_mat,
#                    n_cpg_true_mat, n_mat_sug, n_mat_sug_true_mat,
#                    true_mat_any, the lead mQTL (lead_mqtl, lead_cpg,
#                    lead_snp, lead_category, lead_coef_lm_mat,
#                    lead_pval_lm_mat, lead_coef_lm_fet, lead_pval_lm_fet,
#                    lead_pval_sug_lm_mat, lead_pval_sug_lm_fet) and
#                    true_mat_lead
#     summary      : N loci, FUMA loci, mQTLs and CpGs per definition
#     lead_category: N loci per category of the lead mQTL
#     any_vs_lead  : loci by true_mat_any x true_mat_lead
# - loci_true_maternal.csv : the loci sheet
# - genome_links_candidates.png / .pdf : all candidate locus-CpG pairs
# - genome_links_true_mat.png / .pdf   : true maternal locus-CpG pairs, labelled
#   with N target CpGs per locus (top) and N maternal loci per CpG (bottom);
#   point size = N links
# - locus_cpg_matrix_true_mat.png      : true maternal pairs as a locus x CpG
#   matrix (one point per pair), loci and CpGs ordered by genome position



#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_category, save_plot()
source("script/00_functions.R")
library(ggplot2)
library(ggrepel)
library(writexl)

dir_fuma <- "results/7_Maternal_Annotation/2_fuma_output_maternal"
dir_out  <- "results/8_Maternal_mQTLs/loci_true_maternal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# hg19 autosome lengths (bp), for the genome coordinates of the plots
chr_len <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
             159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
             115169878, 107349540, 102531392,  90354753,  81195210,  78077248,
             59128983,  63025520,  48129895,  51304566)
chr_gap <- 1.5e7                                   # gap between chromosomes in the plots


#==============================================================================#----
# 1. Load data                                                                 #----
#==============================================================================#----
res       <- readRDS("results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_class.rds")
snp_annot <- readRDS("results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds")
fuma_loci <- read.delim(file.path(dir_fuma, "GenomicRiskLoci.txt"))
stopifnot(nrow(res) == 1575, !anyDuplicated(res$mQTL),
          all(c("snp_chr", "snp_pos", "cpg_chr", "cpg_pos") %in% colnames(res)))

# Categories and true maternal categories, as defined in script 6
cat_levels   <- levels(res$category_mat)
cat_true_mat <- cat_levels[cat_levels %in% res$category_mat[res$true_mat %in% TRUE]]
cat_true_mat                                       # only_maternal, both_mat

res$snp_locus_mat      <- as.character(res$snp_locus_mat)
snp_annot$snp_locus    <- as.character(snp_annot$snp_locus)
fuma_loci$GenomicLocus <- as.character(fuma_loci$GenomicLocus)

# Candidates without a maternal locus (not expected): reported and left out
sum(is.na(res$snp_locus_mat))
res <- res[!is.na(res$snp_locus_mat), ]
loci_ids <- sort(unique(res$snp_locus_mat))
length(loci_ids)                                   # maternal loci of the candidates
stopifnot(all(loci_ids %in% snp_annot$snp_locus))


#==============================================================================#----
# 2. Locus table                                                               #----
#==============================================================================#----
split_genes <- function(x) {
  g <- trimws(unlist(strsplit(as.character(x), "[;:,]")))
  unique(g[!is.na(g) & g != "" & g != "NA"])
}
collapse <- function(x) paste(sort(unique(x[!is.na(x) & x != ""])), collapse = ";")

loci <- do.call(rbind, lapply(loci_ids, function(l) {
  cd       <- res[res$snp_locus_mat == l, ]
  all_snps <- snp_annot[snp_annot$snp_locus == l, ]           # our suggestive SNPs of the locus (step 7)
  is_true  <- cd$true_mat %in% TRUE
  n_by_cat <- as.vector(table(factor(cd$category_mat, levels = cat_levels)))
  names(n_by_cat) <- paste0("n_", cat_levels)
  data.frame(locus              = l,
             ano_type           = unique(all_snps$ano_type)[1],  # fuma / manual
             chr                = unique(all_snps$snp_chr)[1],
             snp_start          = min(all_snps$snp_pos),
             snp_end            = max(all_snps$snp_pos),
             n_mqtl_cand        = nrow(cd),
             n_snp_cand         = length(unique(cd$snp_key)),
             n_cpg_cand         = length(unique(cd$CpG)),
             lead_snps          = collapse(cd$snp_lead_mat),
             nearest_genes      = collapse(split_genes(cd$snp_gene_mat)),
             cpg_genes          = collapse(split_genes(cd$cpg_gene)),
             cpgs               = collapse(cd$CpG),
             as.list(n_by_cat),
             n_true_mat         = sum(is_true),
             n_cpg_true_mat     = length(unique(cd$CpG[is_true])),
             n_mat_sug          = sum(cd$pval_sug_lm_mat),
             n_mat_sug_true_mat = sum(cd$pval_sug_lm_mat & is_true))
}))
stopifnot(nrow(loci) == length(loci_ids), !anyNA(loci$chr),
          sum(loci$n_mqtl_cand) == nrow(res),
          all(rowSums(loci[, paste0("n_", cat_levels)]) == loci$n_mqtl_cand))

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
# 3. Definitions of a true maternal locus                                      #----
#==============================================================================#----
# 3.1 any: at least one true maternal mQTL; NA if none but discordant ones
loci$true_mat_any <- loci$n_true_mat > 0
loci$true_mat_any[loci$n_true_mat == 0 & loci$n_discordant_sign > 0] <- NA

# 3.2 lead: category of the mQTL with the lowest pval_lm_mat of the locus
res_lead <- res[order(res$snp_locus_mat, res$pval_lm_mat), ]
res_lead <- res_lead[!duplicated(res_lead$snp_locus_mat), ]
lead     <- res_lead[match(loci$locus, res_lead$snp_locus_mat), ]
stopifnot(all(lead$snp_locus_mat == loci$locus))

loci$lead_mqtl            <- lead$mQTL
loci$lead_cpg             <- lead$CpG
loci$lead_snp             <- ifelse(is.na(lead$snp_rs_mat), lead$snp_key, lead$snp_rs_mat)
loci$lead_category        <- as.character(lead$category_mat)
loci$lead_coef_lm_mat     <- lead$coef_lm_mat
loci$lead_pval_lm_mat     <- lead$pval_lm_mat
loci$lead_coef_lm_fet     <- lead$coef_lm_fet
loci$lead_pval_lm_fet     <- lead$pval_lm_fet
loci$lead_pval_sug_lm_mat <- lead$pval_sug_lm_mat
loci$lead_pval_sug_lm_fet <- lead$pval_sug_lm_fet

loci$true_mat_lead <- loci$lead_category %in% cat_true_mat
loci$true_mat_lead[loci$lead_category == "discordant_sign"] <- NA

# Check: lead is stricter than any (a lead-TRUE locus is always any-TRUE)
stopifnot(all(loci$true_mat_any[loci$true_mat_lead %in% TRUE] %in% TRUE))

table(any = loci$true_mat_any, lead = loci$true_mat_lead, useNA = "ifany")

# Column order and row order (true maternal by lead, then by any, then lead P)
info_cols <- c("locus", "ano_type", "chr", "start", "end", "boundary_source", "size_kb",
               "snp_start", "snp_end", "n_mqtl_cand", "n_snp_cand", "n_cpg_cand",
               "lead_snps", "nearest_genes", "cpg_genes", "cpgs")
cat_cols  <- c(paste0("n_", cat_levels), "n_true_mat", "n_cpg_true_mat",
               "n_mat_sug", "n_mat_sug_true_mat")
lead_cols <- c("lead_mqtl", "lead_cpg", "lead_snp", "lead_category",
               "lead_coef_lm_mat", "lead_pval_lm_mat", "lead_coef_lm_fet", "lead_pval_lm_fet",
               "lead_pval_sug_lm_mat", "lead_pval_sug_lm_fet")
loci <- loci[, c(info_cols, cat_cols, "true_mat_any", lead_cols, "true_mat_lead")]
loci <- loci[order(!(loci$true_mat_lead %in% TRUE), !(loci$true_mat_any %in% TRUE),
                   loci$lead_pval_lm_mat), ]
rownames(loci) <- NULL
head(loci[, c("locus", "chr", "nearest_genes", "n_mqtl_cand", "n_true_mat",
              "true_mat_any", "lead_category", "true_mat_lead")], 20)


#==============================================================================#----
# 4. Summary tables                                                            #----
#==============================================================================#----
# 4.1 Per definition: N loci, FUMA loci, and the true maternal mQTLs and CpGs
#     of those loci
summ_def <- function(def, is_def) {
  in_loci <- res$snp_locus_mat %in% loci$locus[is_def] & res$true_mat %in% TRUE
  data.frame(definition  = def,
             n_loci      = sum(is_def),
             n_loci_fuma = sum(is_def & loci$ano_type == "fuma"),
             n_loci_review = NA,
             n_mqtl_true_mat = sum(in_loci),
             n_cpg_true_mat  = length(unique(res$CpG[in_loci])))
}
summ_loci <- rbind(summ_def("all candidate loci", rep(TRUE, nrow(loci))),
                   summ_def("any",  loci$true_mat_any  %in% TRUE),
                   summ_def("lead", loci$true_mat_lead %in% TRUE))
summ_loci$n_loci_review <- c(NA, sum(is.na(loci$true_mat_any)), sum(is.na(loci$true_mat_lead)))
summ_loci

# 4.2 N loci per category of the lead mQTL
summ_lead <- data.frame(lead_category = cat_levels,
                        n_loci = as.vector(table(factor(loci$lead_category, levels = cat_levels))),
                        n_loci_lead_mat_sug = as.vector(tapply(loci$lead_pval_sug_lm_mat,
                                                               factor(loci$lead_category, levels = cat_levels),
                                                               sum)))
summ_lead$n_loci_lead_mat_sug[is.na(summ_lead$n_loci_lead_mat_sug)] <- 0
stopifnot(sum(summ_lead$n_loci) == nrow(loci))
summ_lead

# 4.3 any vs lead
any_lab  <- ifelse(is.na(loci$true_mat_any),  "review", as.character(loci$true_mat_any))
lead_lab <- ifelse(is.na(loci$true_mat_lead), "review", as.character(loci$true_mat_lead))
tab_any_lead <- as.data.frame.matrix(table(any = any_lab, lead = lead_lab))
tab_any_lead <- data.frame(true_mat_any = rownames(tab_any_lead), tab_any_lead,
                           row.names = NULL, check.names = FALSE)
tab_any_lead

write_xlsx(list(loci = loci, summary = summ_loci, lead_category = summ_lead,
                any_vs_lead = tab_any_lead),
           file.path(dir_out, "loci_true_maternal.xlsx"))
write.csv(loci, file.path(dir_out, "loci_true_maternal.csv"), row.names = FALSE)


#==============================================================================#----
# 5. Two-genome plots: maternal SNP -> fetal CpG                               #----
#==============================================================================#----
# 5.1 Genome coordinates: chromosomes one after the other, with a gap
chr_df <- data.frame(chr = 1:22, len = chr_len)
chr_df$offset <- c(0, cumsum(chr_len + chr_gap)[-22])
chr_df$mid    <- chr_df$offset + chr_df$len / 2
genome_x <- function(chr, pos) chr_df$offset[match(as.integer(chr), chr_df$chr)] + as.numeric(pos)

# 5.2 Links: one per locus-CpG pair, from its mQTL of lowest pval_lm_mat
pairs <- res[order(res$pval_lm_mat), ]
pairs$pair <- paste(pairs$snp_locus_mat, pairs$CpG, sep = "_")
pairs <- pairs[!duplicated(pairs$pair), ]
pairs$x_snp <- genome_x(pairs$snp_chr, pairs$snp_pos)
pairs$x_cpg <- genome_x(pairs$cpg_chr, pairs$cpg_pos)
stopifnot(!anyNA(pairs$x_snp), !anyNA(pairs$x_cpg))
nrow(pairs)                                        # locus-CpG pairs

y_mat <- 1; y_fet <- 0                             # maternal genome on top, fetal below
chr_blocks <- rbind(data.frame(chr_df, y = y_mat), data.frame(chr_df, y = y_fet))
chr_blocks$fill <- ifelse(chr_blocks$chr %% 2 == 0, "grey75", "grey45")

n_cat   <- table(factor(pairs$category_mat, levels = cat_levels))
cat_lab <- setNames(paste0(cat_levels, " (", n_cat, ")"), cat_levels)

plot_genomes <- function(d, title, sub) {
  ggplot() +
    geom_rect(data = chr_blocks, aes(xmin = offset, xmax = offset + len,
                                     ymin = y - 0.03, ymax = y + 0.03),
              fill = chr_blocks$fill, colour = NA) +
    geom_text(data = chr_df, aes(x = mid, y = y_mat + 0.07, label = chr), size = 2.5) +
    geom_text(data = chr_df, aes(x = mid, y = y_fet - 0.07, label = chr), size = 2.5) +
    geom_segment(data = d, aes(x = x_snp, xend = x_cpg, y = y_mat - 0.03, yend = y_fet + 0.03,
                               colour = category_mat), alpha = 0.6, linewidth = 0.4) +
    annotate("text", x = -chr_gap, y = c(y_mat, y_fet), hjust = 1, size = 3.2,
             label = c("Maternal genome\n(SNP)", "Fetal genome\n(CpG, placenta)")) +
    scale_colour_manual(values = col_category, labels = cat_lab, drop = TRUE, name = "Category") +
    scale_x_continuous(expand = expansion(mult = c(0.13, 0.01))) +
    labs(title = title, subtitle = sub, x = NULL, y = NULL) +
    theme_void(base_size = 11) +
    theme(legend.position = "bottom", plot.margin = margin(10, 10, 10, 10))
}

# 5.3 All candidate locus-CpG pairs
d_cand <- pairs[order(pairs$category_mat == "both"), ]   # "both" drawn first, behind
p_cand <- plot_genomes(d_cand,
                       title = "Candidate maternal mQTLs: maternal locus -> placental CpG",
                       sub = sprintf("%d locus-CpG pairs (%d loci, %d CpGs); each pair coloured by its mQTL of lowest maternal adjusted P",
                                     nrow(pairs), length(unique(pairs$snp_locus_mat)),
                                     length(unique(pairs$CpG))))
save_plot(p_cand, file.path(dir_out, "genome_links_candidates.png"), width = 12, height = 5)
save_plot(p_cand, file.path(dir_out, "genome_links_candidates.pdf"), width = 12, height = 5)

# 5.4 True maternal locus-CpG pairs, labelled
pairs_tm <- pairs[pairs$true_mat %in% TRUE, ]
first_gene <- function(x) sub("[;:,].*", "", x)

# N links per end: N CpGs per locus (top) and N loci per CpG (bottom)
n_cpg_locus <- table(pairs_tm$snp_locus_mat)
n_locus_cpg <- table(pairs_tm$CpG)

# Top: one point per locus, at its strongest SNP, sized by N target CpGs
lab_top <- pairs_tm[!duplicated(pairs_tm$snp_locus_mat), c("snp_locus_mat", "x_snp")]
lab_top <- merge(lab_top, loci[, c("locus", "nearest_genes")],
                 by.x = "snp_locus_mat", by.y = "locus", sort = FALSE)
lab_top$n     <- as.vector(n_cpg_locus[lab_top$snp_locus_mat])
lab_top$label <- first_gene(lab_top$nearest_genes)
lab_top$label[is.na(lab_top$label) | lab_top$label == ""] <-
  paste0("locus ", lab_top$snp_locus_mat[is.na(lab_top$label) | lab_top$label == ""])
lab_top$label <- paste0(lab_top$label, " (", lab_top$n, ")")
stopifnot(sum(lab_top$n) == nrow(pairs_tm))

# Bottom: one point per CpG, sized by N maternal loci that target it
lab_bot <- pairs_tm[!duplicated(pairs_tm$CpG), c("CpG", "cpg_gene", "x_cpg")]
lab_bot$n     <- as.vector(n_locus_cpg[lab_bot$CpG])
lab_bot$label <- first_gene(lab_bot$cpg_gene)
lab_bot$label[is.na(lab_bot$label) | lab_bot$label == ""] <-
  lab_bot$CpG[is.na(lab_bot$label) | lab_bot$label == ""]
lab_bot$label <- paste0(lab_bot$label, " (", lab_bot$n, ")")
stopifnot(sum(lab_bot$n) == nrow(pairs_tm))

table(n_cpg_per_locus = lab_top$n)                 # loci by N target CpGs
table(n_locus_per_cpg = lab_bot$n)                 # CpGs by N maternal loci

p_tm <- plot_genomes(pairs_tm,
                     title = "True maternal mQTLs: maternal locus -> placental CpG",
                     sub = sprintf(paste0("%d locus-CpG pairs (%d loci, %d CpGs). Top: nearest gene of the ",
                                          "maternal locus (N target CpGs); bottom: gene of the CpG (N maternal loci)"),
                                   nrow(pairs_tm), length(unique(pairs_tm$snp_locus_mat)),
                                   length(unique(pairs_tm$CpG)))) +
  geom_point(data = lab_top, aes(x = x_snp, y = y_mat, size = n), shape = 21,
             fill = col_mat, colour = "black", stroke = 0.3) +
  geom_point(data = lab_bot, aes(x = x_cpg, y = y_fet, size = n), shape = 21,
             fill = "white", colour = "black", stroke = 0.3) +
  scale_size_area(max_size = 5, name = "N links",
                  breaks = function(l) unique(round(pretty(l)))[unique(round(pretty(l))) >= 1]) +
  geom_text_repel(data = lab_top, aes(x = x_snp, y = y_mat + 0.12, label = label),
                  size = 2.2, direction = "x", nudge_y = 0.15, angle = 90, hjust = 0,
                  segment.size = 0.2, max.overlaps = Inf) +
  geom_text_repel(data = lab_bot, aes(x = x_cpg, y = y_fet - 0.12, label = label),
                  size = 2.2, direction = "x", nudge_y = -0.15, angle = 90, hjust = 1,
                  colour = "grey30", segment.size = 0.2, max.overlaps = Inf) +
  scale_y_continuous(limits = c(y_fet - 0.6, y_mat + 0.6))
save_plot(p_tm, file.path(dir_out, "genome_links_true_mat.png"), width = 12, height = 7)
save_plot(p_tm, file.path(dir_out, "genome_links_true_mat.pdf"), width = 12, height = 7)

# 5.5 Locus x CpG matrix of the true maternal pairs: one row per maternal
#     locus and one column per CpG, both ordered by genome position, so that
#     loci with several target CpGs (and CpGs targeted by several loci) are
#     easy to see. Point: category and -log10 maternal adjusted P of the pair
mat_d <- pairs_tm
mat_d$locus_lab <- lab_top$label[match(mat_d$snp_locus_mat, lab_top$snp_locus_mat)]
mat_d$locus_lab <- paste0(mat_d$locus_lab, " - chr", mat_d$snp_chr)
cpg_lab_bot     <- lab_bot$label[match(mat_d$CpG, lab_bot$CpG)]
mat_d$cpg_lab   <- ifelse(startsWith(cpg_lab_bot, mat_d$CpG), cpg_lab_bot,   # no gene: CpG (n)
                          paste0(mat_d$CpG, " ", cpg_lab_bot))
lev_locus <- unique(mat_d$locus_lab[order(mat_d$x_snp)])
lev_cpg   <- unique(mat_d$cpg_lab[order(mat_d$x_cpg)])
mat_d$locus_lab <- factor(mat_d$locus_lab, levels = rev(lev_locus))
mat_d$cpg_lab   <- factor(mat_d$cpg_lab,   levels = lev_cpg)
mat_d$mlogp_mat <- -log10(mat_d$pval_lm_mat)

p_mat <- ggplot(mat_d, aes(x = cpg_lab, y = locus_lab)) +
  geom_point(aes(fill = category_mat, size = mlogp_mat), shape = 21, colour = "black", stroke = 0.2) +
  scale_fill_manual(values = col_category, drop = TRUE, name = "Category") +
  scale_size_continuous(range = c(1, 4), name = expression(-log[10]~P~"maternal")) +
  labs(x = "Placental CpG (gene of the CpG, N maternal loci), ordered by position",
       y = "Maternal locus (nearest gene, N target CpGs; chromosome), ordered by position",
       title = "True maternal mQTLs: maternal locus x placental CpG",
       subtitle = "One point per locus-CpG pair (its mQTL of lowest maternal adjusted P)") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        axis.text.y = element_text(size = 6), panel.grid.major = element_line(colour = "grey92"))
save_plot(p_mat, file.path(dir_out, "locus_cpg_matrix_true_mat.png"),
          width  = max(7, 0.14 * length(lev_cpg) + 4),
          height = max(5, 0.14 * length(lev_locus) + 3))


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----