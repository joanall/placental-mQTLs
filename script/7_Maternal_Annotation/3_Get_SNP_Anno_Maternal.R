#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Builds the SNP annotation of the 33,913 suggestive maternal SNPs:
# FUMA annotation and lead SNPs for the SNPs that FUMA placed in a locus, and
# manual loci for the rest.
#   1. Keep our SNPs from snps.txt (match by uniqID; drop reference-panel SNPs):
#      33,077 SNPs, each with one independent significant SNP (max r2)
#   2. Lead SNPs from leadSNPs.txt: one row per (independent SNP, lead SNP) pair
#      (3,591) -> one row per independent SNP (2,930): snp_lead = lead SNP with
#      the lowest P, snp_m_lead = all its lead SNPs (552 have more than one).
#      Added to each SNP through its independent SNP. 899 lead SNPs, 537 loci
#   3. Manual loci for the 836 SNPs not annotated by FUMA: chr and pos from our
#      SNP ID (CPAID); consecutive SNPs < 2 Mb apart on the same chromosome form
#      one locus (m1, m2, ...): 57 manual loci. No gene or functional annotation
#   4. Bind FUMA + manual: 33,913 SNPs
#
# Why FUMA does not annotate a SNP:
#   - MHC region excluded from annotation (737 of the 836 SNPs are on chr 6)
#   - not in LD (r2 >= 0.6) with any independent significant SNP, e.g. SNPs with
#     P > 5e-8 in the FUMA input, or SNPs not in the 1000G reference panel
#
# Difference with Mariona's run (allele fix in script 1, see Check_FUMA_MB_JLLP.R):
#   FUMA 33,077 / manual 836 SNPs (Mariona: 32,014 / 1,899); 2,930 independent
#   SNPs (2,807); 899 lead SNPs (856); 565 loci (537); 57 manual loci (155)

# FUMA definitions (settings in 2_Run_FUMA_manual.txt):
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
#  - GenomicLocus: index of the genomic risk locus (as in GenomicRiskLoci.txt)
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
#  - FUMA output (job mqtl_mat_sug, see 2_Run_FUMA_manual.txt):
#      results/7_Maternal_Annotation/2_fuma_output_maternal/snps.txt
#      results/7_Maternal_Annotation/2_fuma_output_maternal/leadSNPs.txt
#  - SNP list of the FUMA input (script 1): our SNP ID and FUMA uniqID
#      results/7_Maternal_Annotation/1_fuma_input_maternal/snps_fuma_input_maternal_sug.txt

# [OUTPUT]: results/7_Maternal_Annotation/3_snp_annot_maternal/snp_annot_maternal_sug.rds
#   One row per input SNP (33,913); FUMA columns are NA for manual SNPs:
#   - snp: our SNP ID (CPAID, chr:pos:allele1_allele2)
#   - uniqID: FUMA SNP ID (chr:pos:allele1:allele2)
#   - snp_rs: rsID (FUMA, from the reference panel)
#   - snp_chr, snp_pos: chromosome and position (GRCh37/hg19)
#   - snp_locus: genomic risk locus (FUMA index), or manual locus (m1, m2, ...)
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
dir_fuma <- "results/7_Maternal_Annotation/2_fuma_output_maternal"
dir_out  <- "results/7_Maternal_Annotation/3_snp_annot_maternal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

snps_input_list <- "results/7_Maternal_Annotation/1_fuma_input_maternal/snps_fuma_input_maternal_sug.txt"

# Mariona's FUMA job, for comparison only (see Check_FUMA_MB_JLLP.R):
# dir_fuma <- "/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqt_m.sp/fuma/FUMA_job769242"

#==============================================================================#----
# 1. FUMA annotation of the input SNPs                                         #----
#==============================================================================#----
# 1.1 Load FUMA SNP annotation and our input SNP list
mat_snps_anno  <- as.data.frame(data.table::fread(file.path(dir_fuma, "snps.txt")))  # 101,373 (mb: 97,675)
# 1.2 Keep our input SNPs (snps.txt also has reference panel SNPs added by FUMA)
snps_input_mat <- read.table(snps_input_list, header = TRUE, sep = "\t")            # 33,913 input SNPs
mat_snp_anno <- mat_snps_anno[mat_snps_anno$uniqID %in% snps_input_mat$uniqID, ]   # 33,077 (mb: 32,014)

# Checks: no missing IDs, one row per SNP, one independent SNP per SNP
stopifnot(!anyNA(mat_snp_anno$IndSigSNP),
          !anyNA(mat_snp_anno$rsID),
          !anyDuplicated(mat_snp_anno$uniqID),
          !anyDuplicated(mat_snp_anno$rsID))
sum(grepl(";", mat_snp_anno$IndSigSNP))            # expected 0: one IndSigSNP per SNP

#==============================================================================#----
# 2. Lead SNPs for each SNP                                                    #----
#==============================================================================#----
# FUMA groups SNPs in four levels:
#                                                              Joana    Mariona
#   SNP (our input SNPs annotated by FUMA)                     33,077    32,014
#   -> independent significant SNP (SNPs in LD, r2 >= 0.6)      2,930     2,807
#   -> lead SNP (independent SNPs in LD, r2 >= 0.1)               899       856
#   -> genomic locus (lead SNPs less than 250 kb apart)           565       537
# The extra SNPs fall in existing loci: more lead SNPs, same number of loci.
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

# 2.1 Load lead SNPs (1 row = 1 lead SNP): 899 lead SNPs (mb: 856)
mat_snp_lead <- read.table(file.path(dir_fuma, "leadSNPs.txt"), header = TRUE, sep = "\t")

# 2.2 One row per pair (independent SNP, lead SNP): for each lead SNP (row i),
# split its list of independent SNPs (IndSigSNPs) into one row each
# (tidyverse alternative: tidyr::separate_rows())
mat_lead_ind_pairs <- do.call("rbind", lapply(seq(nrow(mat_snp_lead)), function(i) {
  data.frame(GenomicLocus = mat_snp_lead$GenomicLocus[i],
             IndSigSNP    = strsplit(mat_snp_lead$IndSigSNPs[i], ";")[[1]],
             lead_rsid    = mat_snp_lead$rsID[i],
             p_lead       = mat_snp_lead$p[i])
}))
nrow(mat_lead_ind_pairs)                           # 3,596 pairs

# Remove pairs listed twice (FUMA can repeat an IndSigSNP within one lead SNP's
# list, e.g. SNPs without rsID, named by uniqID: "1:4573068:G:T;1:4573068:G:T")
mat_lead_ind_pairs <- mat_lead_ind_pairs[!duplicated(mat_lead_ind_pairs), ]
nrow(mat_lead_ind_pairs)                           # 3,591 pairs (mb: 3,412)
length(unique(mat_lead_ind_pairs$IndSigSNP))       # 2,930 independent SNPs (mb: 2,807)
sum(duplicated(mat_lead_ind_pairs$IndSigSNP))      # 661 extra rows, from the 552 independent
# SNPs with >1 lead SNP (mb: 605 from 516)

# 2.3 Sort by locus, independent SNP and P-value of the lead SNP, so for each
# independent SNP its most significant lead SNP comes first; then join all its
# lead SNPs with ";" (snp_lead_all), written on every row of that independent SNP
mat_lead_ind_pairs <- mat_lead_ind_pairs[order(mat_lead_ind_pairs$GenomicLocus,
                                               mat_lead_ind_pairs$IndSigSNP,
                                               mat_lead_ind_pairs$p_lead), ]
mat_lead_ind_pairs$snp_lead_all <- ave(mat_lead_ind_pairs$lead_rsid,
                                       mat_lead_ind_pairs$GenomicLocus,
                                       mat_lead_ind_pairs$IndSigSNP,
                                       FUN = function(x) paste(unique(x), collapse = ";"))

# 2.4 One row per independent SNP: the first row, i.e. its most significant
# lead SNP (snp_lead); snp_lead_all is already on that row
mat_lead_ind <- mat_lead_ind_pairs[!duplicated(mat_lead_ind_pairs[, c("GenomicLocus", "IndSigSNP")]), ]
colnames(mat_lead_ind)[colnames(mat_lead_ind) == "lead_rsid"] <- "snp_lead"
nrow(mat_lead_ind)                                 # 2,930 independent SNPs (mb: 2,807)
table(grepl(";", mat_lead_ind$snp_lead_all))       # FALSE 2,378, TRUE 552 (mb: 2,291 / 516)

# 2.5 Add the lead SNPs to each annotated SNP, through its independent SNP
# (same locus and independent SNP)
mat_snp_anno <- merge(mat_snp_anno,
                      mat_lead_ind[, c("GenomicLocus", "IndSigSNP", "snp_lead", "snp_lead_all")],
                      by = c("GenomicLocus", "IndSigSNP"), all.x = TRUE)
stopifnot(nrow(mat_snp_anno) == 33077,             # merge kept every SNP
          !anyNA(mat_snp_anno$snp_lead))           # every SNP got a lead SNP
table(grepl(";", mat_snp_anno$snp_lead_all))       # FALSE 27,993, TRUE 5,084 (mb: 27,164 / 4,850)

mat_snp_anno$ano_type <- "fuma"

#==============================================================================#----
# 3. Manual loci for SNPs not placed in a locus by FUMA                        #----
#==============================================================================#----
# 3.1 Input SNPs not in FUMA's annotation, with chromosome and position taken
# from our SNP ID (chr:pos:allele1_allele2)
mat_snp_man <- snps_input_mat[!(snps_input_mat$uniqID %in% mat_snp_anno$uniqID), ]
snp_parts   <- strsplit(mat_snp_man$snp, ":")
mat_snp_man$snp_chr <- sapply(snp_parts, `[`, 1)
mat_snp_man$snp_pos <- as.numeric(sapply(snp_parts, `[`, 2))
nrow(mat_snp_man)                                  # 836 (mb: 1,899)
table(mat_snp_man$snp_chr)                         # mostly chr 6 (MHC): 737
#  1  10  11  12  13  14  15  16  17  18  19   2  20  22   3   4   5   6   7   8
#  3   4   4   3   1   2   8   3   3   1   3   4   3   2   1   9  22 737  20   3

# 3.2 Consecutive SNPs less than 2 Mb apart on the same chromosome form one locus.
# Chromosomes sorted as text (1, 10, 11, ...), as in Mariona's script
mat_snp_man <- mat_snp_man[order(mat_snp_man$snp_chr, mat_snp_man$snp_pos), ]
new_locus   <- c(TRUE, diff(mat_snp_man$snp_pos) > 2e6 |
                   mat_snp_man$snp_chr[-1] != mat_snp_man$snp_chr[-nrow(mat_snp_man)])
mat_snp_man$snp_locus <- paste0("m", cumsum(new_locus))
length(unique(mat_snp_man$snp_locus))              # 57 manual loci (mb: 155)

mat_snp_man$ano_type <- "manual"

#==============================================================================#----
# 4. Formatting, merge FUMA + manual & save                                    #----
#==============================================================================#----
# 4.1 FUMA table with the final column names, plus our SNP ID
fuma_cols <- c("uniqID", "rsID", "chr", "pos", "GenomicLocus", "IndSigSNP", "r2",
               "snp_lead", "snp_lead_all", "nearestGene", "func", "dist", "CADD",
               "RDB", "minChrState", "commonChrState", "ano_type")
mat_snp_fuma <- mat_snp_anno[, fuma_cols]
colnames(mat_snp_fuma) <- c("uniqID", "snp_rs", "snp_chr", "snp_pos", "snp_locus",
                            "snp_ind", "snp_r2", "snp_lead", "snp_m_lead", "snp_gene",
                            "snp_gene_pos", "snp_gene_dist", "snp_cadd", "snp_rdb",
                            "snp_m_chr_st", "snp_c_chr_st", "ano_type")
mat_snp_fuma$snp       <- snps_input_mat$snp[match(mat_snp_fuma$uniqID, snps_input_mat$uniqID)]
mat_snp_fuma$snp_chr   <- as.character(mat_snp_fuma$snp_chr)
mat_snp_fuma$snp_locus <- as.character(mat_snp_fuma$snp_locus)
stopifnot(!anyNA(mat_snp_fuma$snp))

# 4.2 Manual table with the same columns (FUMA annotation columns are NA)
for (col in setdiff(colnames(mat_snp_fuma), colnames(mat_snp_man))) mat_snp_man[[col]] <- NA
mat_snp_man <- mat_snp_man[, colnames(mat_snp_fuma)]

# 4.3 Merge FUMA + manual
mat_snp_annot <- rbind(mat_snp_fuma, mat_snp_man)
mat_snp_annot <- mat_snp_annot[, c("snp", setdiff(colnames(mat_snp_annot), "snp"))]
stopifnot(nrow(mat_snp_annot) == nrow(snps_input_mat),
          !anyDuplicated(mat_snp_annot$uniqID),
          !anyNA(mat_snp_annot$snp_locus))
table(mat_snp_annot$ano_type)                      # fuma 33,077, manual 836 (mb: 32,014 / 1,899)

# 4.4 Save
saveRDS(mat_snp_annot, file.path(dir_out, "snp_annot_maternal_sug.rds"))   # 33,913 SNPs

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----