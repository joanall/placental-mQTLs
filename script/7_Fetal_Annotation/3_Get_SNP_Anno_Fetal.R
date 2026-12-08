#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Builds the SNP annotation of the 159,047 suggestive fetal SNPs
# (cp): FUMA annotation and lead SNPs for the SNPs that FUMA placed in a locus,
# and manual loci for the rest. FUMA was run in 4 jobs (SNPs split by
# chromosome, script 1), combined here.
#   0. Combine the 4 FUMA jobs: locus numbers restart in each job, so they are
#      renumbered (ordered by chromosome and position, as in a single job)
#   1. Keep our SNPs from snps.txt (match by uniqID; drop reference-panel SNPs):
#      xxxx SNPs, each with one independent significant SNP (max r2)
#   2. Lead SNPs from leadSNPs.txt: one row per (independent SNP, lead SNP) pair
#      (xxxx) -> one row per independent SNP (xxxx): snp_lead = lead SNP with
#      the lowest P, snp_m_lead = all its lead SNPs (xxxx have more than one).
#      Added to each SNP through its independent SNP. xxxx lead SNPs, xxxx loci
#   3. Manual loci for the xxxx SNPs not annotated by FUMA: chr and pos from our
#      SNP ID (CPAID); consecutive SNPs < 2 Mb apart on the same chromosome form
#      one locus (m1, m2, ...): xxxx manual loci. No gene or functional annotation
#   4. Bind FUMA + manual: 159,047 SNPs
#
# Why FUMA does not annotate a SNP:
#   - MHC region excluded from annotation (xxxx of the xxxx SNPs on chr 6, in the MHC)
#   - not in LD (r2 >= 0.6) with any independent significant SNP, e.g. SNPs not
#     in the 1000G reference panel
#   (Mariona also mentions long-LD regions on chr 5, 7, 17: check with
#   table(fet_snp_man$snp_chr) in step 3.1)
#
# Difference with Mariona's run (job 753784, see Check_FUMA_Fetal_MB_JLLP.R):
#   - Same 159,047 SNPs. Her run lost the 409 SNPs with P = 0 and did not cap
#     the other P < 1e-300 (script 1)
#   - She merged FUMA to our SNPs by chr and pos, which duplicated 16 mQTLs at
#     positions with two SNPs; here SNPs are matched by uniqID (chr:pos:alleles)
#   - Counts (Joana / Mariona): annotated SNPs xxxx / 154,003; independent SNPs
#     xxxx / 16,512; lead SNPs xxxx / 3,863; loci xxxx / 1,172; manual SNPs
#     xxxx / 5,044; manual loci xxxx / 166

# FUMA definitions (settings in 2_Run_FUMA_manual.txt, same as the maternal set):
#   - independent significant SNPs: P <= 5e-8 and independent at r2 < 0.6
#   - lead SNPs: independent significant SNPs independent at r2 < 0.1
#   - genomic risk locus: lead SNPs whose LD blocks are less than 250 kb
#     apart, merged into one locus (a locus can have several lead SNPs)

# FUMA snps.txt: one row per candidate SNP, i.e. every SNP in LD (r2 >= 0.6)
# with an independent significant SNP. Includes SNPs from the reference panel
# that were not in the input (their gwasP, beta and se are NA).
#  - uniqID: identifier chr:pos:allele1:allele2 (alleles in alphabetical order)
#  - rsID: dbSNP rsID
#  - chr, pos: chromosome and position (GRCh37/hg19)
#  - non_effect_allele, effect_allele: alleles (from the input)
#  - MAF: minor allele frequency in the reference panel (1000G Phase3, ALL)
#  - gwasP, beta, se: from the input (NA if not in the input)
#  - r2: maximum r2 with an independent significant SNP
#  - IndSigSNP: the independent significant SNP with that maximum r2
#  - GenomicLocus: index of the genomic risk locus (restarts in each FUMA job)
#  - nearestGene: nearest gene(s) (Ensembl v102, protein coding; several separated by ":")
#  - dist: distance to the nearest gene (bp; 0 if inside the gene)
#  - func: functional consequence (ANNOVAR), e.g. intronic, intergenic, exonic, UTR3
#  - CADD: CADD score (higher = more deleterious)
#  - RDB: RegulomeDB score (1a-7; lower = more likely regulatory)
#  - minChrState / commonChrState: most active / most common 15-core chromatin
#    state across the 127 Roadmap tissues and cell types
#  - posMapFilt, eqtlMapFilt, ciMapFilt: 1 if used for positional, eQTL or
#    chromatin interaction gene mapping, 0 otherwise

# FUMA leadSNPs.txt: one row per lead SNP, with its genomic locus, P-value and
# the independent significant SNPs it represents (a locus can have several lead SNPs)
#  - No: index of the lead SNP
#  - GenomicLocus: index of the genomic risk locus (as in snps.txt)
#  - uniqID, rsID, chr, pos: lead SNP identifiers (GRCh37/hg19)
#  - p: P-value of the lead SNP (from the input)
#  - nIndSigSNPs: number of independent significant SNPs in LD with it (r2 >= 0.1)
#  - IndSigSNPs: those independent significant SNPs, separated by ";"

# [INPUT]:
#  - FUMA output, 4 jobs (mqtl_fetal_sug_part1-4, see 2_Run_FUMA_manual.txt):
#      results/7_Fetal_Annotation/2_fuma_output_fetal/part{1-4}/snps.txt
#      results/7_Fetal_Annotation/2_fuma_output_fetal/part{1-4}/leadSNPs.txt
#  - SNP list of the FUMA input (script 1): our SNP ID and FUMA uniqID
#      results/7_Fetal_Annotation/1_fuma_input_fetal/snps_fuma_input_fetal_sug.txt

# [OUTPUT]: results/7_Fetal_Annotation/3_snp_annot_fetal/snp_annot_fetal_sug.rds
#   One row per input SNP (159,047); FUMA columns are NA for manual SNPs:
#   - snp: our SNP ID (CPAID, chr:pos:allele1_allele2)
#   - uniqID: FUMA SNP ID (chr:pos:allele1:allele2)
#   - snp_rs: rsID (FUMA, from the reference panel)
#   - snp_chr, snp_pos: chromosome and position (GRCh37/hg19)
#   - snp_locus: genomic risk locus (renumbered FUMA index), or manual locus (m1, m2, ...)
#   - snp_ind: independent significant SNP with which the SNP has the maximum r2
#   - snp_r2: that maximum r2
#   - snp_lead: lead SNP of snp_ind; if several, the one with the lowest P-value
#   - snp_m_lead: all lead SNPs of snp_ind, separated by ";"
#   - snp_gene: nearest gene (ANNOVAR; Ensembl v102, protein coding; several separated by ":")
#   - snp_gene_pos: functional consequence (ANNOVAR), e.g. intronic, intergenic, exonic, UTR3
#   - snp_gene_dist: distance to the nearest gene (bp; 0 if inside the gene)
#   - snp_cadd: CADD score (higher = more deleterious; NA if not available)
#   - snp_rdb: RegulomeDB score (1a to 7; 1a = strongest evidence of a regulatory element)
#   - snp_m_chr_st: most active 15-core chromatin state across 127 Roadmap tissues and cell types
#   - snp_c_chr_st: most common 15-core chromatin state across 127 Roadmap tissues and cell types
#   - ano_type: "fuma" if the locus comes from FUMA, "manual" otherwise
#
#   Computed later, once SNPs are linked to their CpGs (script 5, mQTL level):
#   - locus_cpg: combination of snp_locus and CpG
#   - snp_top:   most significant SNP for each locus_cpg

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_out <- "results/7_Fetal_Annotation/3_snp_annot_fetal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

snps_input_list <- "results/7_Fetal_Annotation/1_fuma_input_fetal/snps_fuma_input_fetal_sug.txt"

# FUMA output: uncomment ONE of the two blocks

# (a) Our 4 jobs (mqtl_fetal_sug_part1-4, new input, pop ALL) - running now
dir_fuma   <- "results/7_Fetal_Annotation/2_fuma_output_fetal"
fuma_parts <- paste0("part_", 1:4)
file_out   <- "snp_annot_fetal_sug.rds"

#==============================================================================#----
# 0. Combine the 4 FUMA jobs                                                   #----
#==============================================================================#----
# 0.1 Load snps.txt and leadSNPs.txt of each part, with the part number
fet_snps_parts <- lapply(seq_along(fuma_parts), function(p) {
  x <- as.data.frame(data.table::fread(file.path(dir_fuma, fuma_parts[p], "snps.txt")))
  x$part <- p
  x
})
fet_lead_parts <- lapply(seq_along(fuma_parts), function(p) {
  x <- read.table(file.path(dir_fuma, fuma_parts[p], "leadSNPs.txt"), header = TRUE, sep = "\t")
  x$part <- p
  x
})
sapply(fet_snps_parts, nrow)                       # snps.txt rows per part: 85036  95031 106225 109830
sapply(fet_lead_parts, nrow)                       # lead SNPs per part:  844 1102  662  695

fet_snps_anno <- do.call("rbind", fet_snps_parts)  # 396,122 rows (mb, one job: 371,549)
fet_snp_lead  <- do.call("rbind", fet_lead_parts)  # 3,303 lead SNPs (mb: 3,863)

# Check: each chromosome in only one part
stopifnot(all(tapply(fet_snps_anno$part, fet_snps_anno$chr, function(x) length(unique(x))) == 1))

# 0.2 Renumber the loci: GenomicLocus restarts at 1 in each part, so each
# (part, locus) gets a new number, ordered by chromosome and position of its
# first lead SNP, as FUMA numbers loci in a single job
locus_key_lead <- paste(fet_snp_lead$part, fet_snp_lead$GenomicLocus, sep = "_")
locus_chr      <- tapply(fet_snp_lead$chr, locus_key_lead, function(x) x[1])
locus_start    <- tapply(fet_snp_lead$pos, locus_key_lead, min)
locus_keys     <- names(locus_chr)[order(as.numeric(locus_chr), locus_start)]
locus_new      <- setNames(seq_along(locus_keys), locus_keys)

fet_snp_lead$GenomicLocus  <- unname(locus_new[locus_key_lead])
fet_snps_anno$GenomicLocus <- unname(locus_new[paste(fet_snps_anno$part, fet_snps_anno$GenomicLocus, sep = "_")])
stopifnot(!anyNA(fet_snp_lead$GenomicLocus),
          !anyNA(fet_snps_anno$GenomicLocus))
length(locus_new)                                  # 1,164 loci (mb: 1,172)

#==============================================================================#----
# 1. FUMA annotation of the input SNPs                                         #----
#==============================================================================#----
# 1.1 Load our input SNP list
snps_input_fet <- read.table(snps_input_list, header = TRUE, sep = "\t")           # 159,047 input SNPs

# 1.2 Keep our input SNPs (snps.txt also has reference panel SNPs added by FUMA)
fet_snp_anno <- fet_snps_anno[fet_snps_anno$uniqID %in% snps_input_fet$uniqID, ]  # 154,412 (mb: 154,003)

# Checks: no missing IDs, one row per SNP, one independent SNP per SNP
stopifnot(!anyNA(fet_snp_anno$IndSigSNP),
          !anyNA(fet_snp_anno$rsID),
          !anyDuplicated(fet_snp_anno$uniqID),
          !anyDuplicated(fet_snp_anno$rsID))
sum(grepl(";", fet_snp_anno$IndSigSNP))            # expected 0: one IndSigSNP per SNP
length(unique(fet_snp_anno$IndSigSNP))             # 13,005 independent SNPs (mb: 16,512)

#==============================================================================#----
# 2. Lead SNPs for each SNP                                                    #----
#==============================================================================#----
# FUMA groups SNPs in four levels:
#                                                              Joana    Mariona
#   SNP (our input SNPs annotated by FUMA)                   154,412    154,003
#   -> independent significant SNP (SNPs in LD, r2 >= 0.6)    13,005     16,512
#   -> lead SNP (independent SNPs in LD, r2 >= 0.1)            3,303      3,863
#   -> genomic locus (lead SNPs less than 250 kb apart)        1,164      1,172
#
# snps.txt gives each SNP its independent SNP (IndSigSNP), but not its lead SNP.
# leadSNPs.txt has one row per lead SNP, with the independent SNPs it represents
# (e.g. "rs3813194;rs9442372"). So we go backwards:
#   2.2 one row per pair (independent SNP, lead SNP)
#   2.3 an independent SNP can belong to more than one lead SNP of the same
#       locus: sort so its most significant lead SNP comes first, and collapse
#       all its lead SNPs (snp_lead_all, separated by ";")
#   2.4 one row per independent SNP
#   2.5 add to each SNP through its independent SNP (IndSigSNP)
# The mQTLs (SNP-CpG pairs) get this annotation later, through their SNP.

# 2.1 Lead SNPs (1 row = 1 lead SNP), combined and renumbered in step 0
nrow(fet_snp_lead)                                 # 3,303 lead SNPs (mb: 3,863)

# 2.2 One row per pair (independent SNP, lead SNP): for each lead SNP (row i),
# split its list of independent SNPs (IndSigSNPs) into one row each
# (tidyverse alternative: tidyr::separate_rows())
fet_lead_ind_pairs <- do.call("rbind", lapply(seq(nrow(fet_snp_lead)), function(i) {
  data.frame(GenomicLocus = fet_snp_lead$GenomicLocus[i],
             IndSigSNP    = strsplit(fet_snp_lead$IndSigSNPs[i], ";")[[1]],
             lead_rsid    = fet_snp_lead$rsID[i],
             p_lead       = fet_snp_lead$p[i])
}))
nrow(fet_lead_ind_pairs)                           # 18,709 pairs

# Remove pairs listed twice (FUMA can repeat an IndSigSNP within one lead SNP's
# list, e.g. SNPs without rsID, named by uniqID: "1:4573068:G:T;1:4573068:G:T")
fet_lead_ind_pairs <- fet_lead_ind_pairs[!duplicated(fet_lead_ind_pairs), ]
nrow(fet_lead_ind_pairs)                           # 18,705 pairs (mb: n.a.)
length(unique(fet_lead_ind_pairs$IndSigSNP))       # 13,005 independent SNPs (mb: 16,512)
sum(duplicated(fet_lead_ind_pairs$IndSigSNP))      # 5,700 extra rows, from the xxxx independent
# SNPs with >1 lead SNP (mb: n.a.)

# 2.3 Sort by locus, independent SNP and P-value of the lead SNP, so for each
# independent SNP its most significant lead SNP comes first; then join all its
# lead SNPs with ";" (snp_lead_all), written on every row of that independent SNP
fet_lead_ind_pairs <- fet_lead_ind_pairs[order(fet_lead_ind_pairs$GenomicLocus,
                                               fet_lead_ind_pairs$IndSigSNP,
                                               fet_lead_ind_pairs$p_lead), ]
fet_lead_ind_pairs$snp_lead_all <- ave(fet_lead_ind_pairs$lead_rsid,
                                       fet_lead_ind_pairs$GenomicLocus,
                                       fet_lead_ind_pairs$IndSigSNP,
                                       FUN = function(x) paste(unique(x), collapse = ";"))

# 2.4 One row per independent SNP: the first row, i.e. its most significant
# lead SNP (snp_lead); snp_lead_all is already on that row
fet_lead_ind <- fet_lead_ind_pairs[!duplicated(fet_lead_ind_pairs[, c("GenomicLocus", "IndSigSNP")]), ]
colnames(fet_lead_ind)[colnames(fet_lead_ind) == "lead_rsid"] <- "snp_lead"
nrow(fet_lead_ind)                                 # 13,005 independent SNPs (mb: 16,512)
table(grepl(";", fet_lead_ind$snp_lead_all))       # FALSE 8863, TRUE 4142 (mb: n.a.)

# 2.5 Add the lead SNPs to each annotated SNP, through its independent SNP
# (same locus and independent SNP)
n_fet_anno   <- nrow(fet_snp_anno)
fet_snp_anno <- merge(fet_snp_anno,
                      fet_lead_ind[, c("GenomicLocus", "IndSigSNP", "snp_lead", "snp_lead_all")],
                      by = c("GenomicLocus", "IndSigSNP"), all.x = TRUE)
stopifnot(nrow(fet_snp_anno) == n_fet_anno,        # merge kept every SNP
          !anyNA(fet_snp_anno$snp_lead))           # every SNP got a lead SNP
table(grepl(";", fet_snp_anno$snp_lead_all))       # FALSE 104590, TRUE 49822 (mb: n.a.)
length(unique(fet_snp_anno$snp_lead))              # 3303 lead SNPs (mb: 3,863)

fet_snp_anno$ano_type <- "fuma"

#==============================================================================#----
# 3. Manual loci for SNPs not placed in a locus by FUMA                        #----
#==============================================================================#----
# 3.1 Input SNPs not in FUMA's annotation, with chromosome and position taken
# from our SNP ID (chr:pos:allele1_allele2)
fet_snp_man <- snps_input_fet[!(snps_input_fet$uniqID %in% fet_snp_anno$uniqID), ]
snp_parts   <- strsplit(fet_snp_man$snp, ":")
fet_snp_man$snp_chr <- sapply(snp_parts, `[`, 1)
fet_snp_man$snp_pos <- as.numeric(sapply(snp_parts, `[`, 2))
nrow(fet_snp_man)                                  # 4635 (mb: 5,044)
table(fet_snp_man$snp_chr)                         # xxxx
# (mb, at mQTL level, 16,582 rows: mostly chr 6, then 17, 7, 5)
# 1   10   11   12   13   14   15   16   17   18   19    2   20   21   22    3    4    5    6    7    8    9 
# 20   14   16   12    2    3   20   12   10    9   29   17   10    2    6    9   15  162 4214   38   14    2 

sum(fet_snp_man$snp_chr == "6" &
      fet_snp_man$snp_pos >= 25e6 & fet_snp_man$snp_pos <= 34e6)   #  4205 SNPs in the MHC
# (mb, at mQTL level: 10,858 of 10,870 chr 6 rows in the MHC)

# 3.2 Consecutive SNPs less than 2 Mb apart on the same chromosome form one locus.
# Chromosomes sorted as text (1, 10, 11, ...), as in Mariona's script
fet_snp_man <- fet_snp_man[order(fet_snp_man$snp_chr, fet_snp_man$snp_pos), ]
new_locus   <- c(TRUE, diff(fet_snp_man$snp_pos) > 2e6 |
                   fet_snp_man$snp_chr[-1] != fet_snp_man$snp_chr[-nrow(fet_snp_man)])
fet_snp_man$snp_locus <- paste0("m", cumsum(new_locus))
length(unique(fet_snp_man$snp_locus))              # 158 manual loci (mb: 166)

fet_snp_man$ano_type <- "manual"

#==============================================================================#----
# 4. Formatting, merge FUMA + manual & save                                    #----
#==============================================================================#----
# 4.1 FUMA table with the final column names, plus our SNP ID
fuma_cols <- c("uniqID", "rsID", "chr", "pos", "GenomicLocus", "IndSigSNP", "r2",
               "snp_lead", "snp_lead_all", "nearestGene", "func", "dist", "CADD",
               "RDB", "minChrState", "commonChrState", "ano_type")
fet_snp_fuma <- fet_snp_anno[, fuma_cols]
colnames(fet_snp_fuma) <- c("uniqID", "snp_rs", "snp_chr", "snp_pos", "snp_locus",
                            "snp_ind", "snp_r2", "snp_lead", "snp_m_lead", "snp_gene",
                            "snp_gene_pos", "snp_gene_dist", "snp_cadd", "snp_rdb",
                            "snp_m_chr_st", "snp_c_chr_st", "ano_type")
fet_snp_fuma$snp       <- snps_input_fet$snp[match(fet_snp_fuma$uniqID, snps_input_fet$uniqID)]
fet_snp_fuma$snp_chr   <- as.character(fet_snp_fuma$snp_chr)
fet_snp_fuma$snp_locus <- as.character(fet_snp_fuma$snp_locus)
stopifnot(!anyNA(fet_snp_fuma$snp))

# 4.2 Manual table with the same columns (FUMA annotation columns are NA)
for (col in setdiff(colnames(fet_snp_fuma), colnames(fet_snp_man))) fet_snp_man[[col]] <- NA
fet_snp_man <- fet_snp_man[, colnames(fet_snp_fuma)]

# 4.3 Merge FUMA + manual
fet_snp_annot <- rbind(fet_snp_fuma, fet_snp_man)
fet_snp_annot <- fet_snp_annot[, c("snp", setdiff(colnames(fet_snp_annot), "snp"))]
stopifnot(nrow(fet_snp_annot) == nrow(snps_input_fet),
          !anyDuplicated(fet_snp_annot$uniqID),
          !anyNA(fet_snp_annot$snp_locus))
table(fet_snp_annot$ano_type)                      # fuma 154411, manual 4635 (mb: 154,003 / 5,044)

# 4.4 Save
saveRDS(fet_snp_annot, file.path(dir_out, "snp_annot_fetal_sug.rds"))   # 159,047 SNPs

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----