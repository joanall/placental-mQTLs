#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated November 2026
#==============================================================================#

# [DESCRIPTION]: Compares Joana's FUMA SNP2GENE run of the suggestive maternal
# mQTL SNPs with Mariona's run (job 769242), before 3_Get_SNP_Anno_Maternal.R
# switches from Mariona's files to Joana's.
# Both runs have the same input SNPs (33,913) and the same settings, but they
# do NOT give the same results: Mariona's input had no alleles for the 1,068
# SNPs without all-mothers results, and FUMA dropped them (see NOTE in 2.4).
# Joana's run is the one used from here on.
#
# Compared, in this order:
#   1. Settings (params.config): every line that differs
#   2. Candidate SNPs (snps.txt): number of rows, input SNPs annotated, same
#      SNP IDs, the same values for each annotation column, and which input
#      SNPs are annotated in one run only
#   3. Lead SNPs (leadSNPs.txt): number, same SNPs, same P-value and
#      independent SNPs
#   4. Genomic risk loci (GenomicRiskLoci.txt): number, same boundaries
#      (matched by coordinates, since locus numbers are not comparable)
#
# [INPUT]:
# - SNP list of the FUMA input (script 1): our SNP ID and FUMA uniqID
#     results/7_Maternal_Annotation/1_fuma_input/snps_fuma_input_maternal_sug.txt
# - FUMA input (script 1), to identify the mp-only SNPs (N = 764)
#     results/7_Maternal_Annotation/1_fuma_input/fuma_input_maternal_sug.txt.gz
# - FUMA output, Mariona (job 769242): params.config, snps.txt, leadSNPs.txt,
#   GenomicRiskLoci.txt
#     /PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqt_m.sp/fuma/FUMA_job769242/
# - FUMA output, Joana: same files
#     results/7_Maternal_Annotation/2_fuma_output/
#
# [OUTPUT]: none, checks printed to the console

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
snps_input_list <- "results/7_Maternal_Annotation/1_fuma_input/snps_fuma_input_maternal_sug.txt"
fuma_input_file <- "results/7_Maternal_Annotation/1_fuma_input/fuma_input_maternal_sug.txt.gz"
dir_fuma_mb     <- "/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqt_m.sp/fuma/FUMA_job769242"
dir_fuma_jllp   <- "results/7_Maternal_Annotation/2_fuma_output"

# same_value(): TRUE where two vectors have the same value, counting NA = NA
# as the same (e.g. CADD missing in both runs)
same_value <- function(x, y) {
  (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
}

# sort_list(): sorts the elements of ";"-separated lists, so that
# "rs2;rs1" and "rs1;rs2" compare as equal
sort_list <- function(x) {
  sapply(strsplit(x, ";"), function(v) paste(sort(v), collapse = ";"))
}

#==============================================================================#----
# 1. SETTINGS (params.config)                                                 #----
#==============================================================================#----
params_mb   <- readLines(file.path(dir_fuma_mb,   "params.config"))
params_jllp <- readLines(file.path(dir_fuma_jllp, "params.config"))

# Lines only in Mariona's file, and only in Joana's file
# Result: only job details, input column names and N differ; all analysis
# settings (thresholds, reference panel, gene mapping) and the FUMA version
# are the same. N is only used by MAGMA, which is off in both runs.
setdiff(params_mb, params_jllp)
# [1] "created_at = 2026-09-08 14:21:56"
# [2] "title = pace_mqtl_m.sp_v3"
# [3] "gwasfile = mqtl_m.sp_pre.fuma.txt.gz"
# [4] "chrcol = snp_chr"
# [5] "poscol = snp_pos"
# [6] "pcol = pval_m"
# [7] "eacol = ea_m"
# [8] "neacol = nea_m"
# [9] "becol = coef_m"
# [10] "secol = se_m"
# [11] "N = 864"
# [12] "Ncol = NA"

setdiff(params_jllp, params_mb)
# [1] "created_at = 2026-10-10 00:56:34"
# [2] "title = mqtl_materal_sug"
# [3] "gwasfile = fuma_input_maternal_sug.txt.gz"
# [4] "chrcol = CHR"
# [5] "poscol = POS"
# [6] "pcol = P"
# [7] "eacol = A1"
# [8] "neacol = A2"
# [9] "becol = BETA"
# [10] "secol = SE"
# [11] "N = NA"
# [12] "Ncol = N"

#==============================================================================#----
# 2. CANDIDATE SNPs (snps.txt)                                                 #----
#==============================================================================#----
snps_input_mat <- read.table(snps_input_list, header = TRUE, sep = "\t")
nrow(snps_input_mat)                               # 33,913 input SNPs

snps_all_mb   <- as.data.frame(data.table::fread(file.path(dir_fuma_mb,   "snps.txt")))
snps_all_jllp <- as.data.frame(data.table::fread(file.path(dir_fuma_jllp, "snps.txt")))
nrow(snps_all_mb)                                  # 97,675 (input + reference panel SNPs)
nrow(snps_all_jllp)                                # 101,373

# 2.1 Same columns in both files
identical(colnames(snps_all_mb), colnames(snps_all_jllp))

# 2.2 Input SNPs annotated by FUMA
snps_mb   <- snps_all_mb[snps_all_mb$uniqID %in% snps_input_mat$uniqID, ]
snps_jllp <- snps_all_jllp[snps_all_jllp$uniqID %in% snps_input_mat$uniqID, ]
nrow(snps_mb)                                      # 32,014
nrow(snps_jllp)                                    # 33,077 (+1,063)

# 2.3 Same SNPs in both (all candidate SNPs, not only input SNPs)
length(setdiff(snps_all_mb$uniqID,   snps_all_jllp$uniqID)) # 59 only in Mariona's run
length(setdiff(snps_all_jllp$uniqID, snps_all_mb$uniqID))   # 3,757 only in Joana's run

# 2.4 Same values per SNP, for every column: number of SNPs that differ
#
# NOTE - Why the two runs differ (confirmed 26 Nov 2026):
# In Mariona's FUMA input (5_mqtl_m_sug_ano.R, lines 371-439), the 1,068 SNPs
# without all-mothers results got the mp values for P, beta and SE, but not
# for the alleles: ea_m and nea_m stayed NA, and those were the allele columns
# given to FUMA (eacol = ea_m, neacol = nea_m). FUMA dropped these SNPs, so
# her run annotated 32,014 input SNPs. Our input has alleles for all SNPs
# (A1/A2 from mp for those SNPs), so FUMA annotated 1,063 of the 1,068 mp-only
# SNPs (33,077 in total). See 2.5.
# Consequences:
# - per-SNP annotation (rsID, alleles, P, beta, SE, gene, function, CADD,
#   RegulomeDB, chromatin states) is the same for the SNPs in both runs
# - the new SNPs add candidate SNPs (+3,757) and change independent SNPs
#   (r2, IndSigSNP), lead SNPs and loci in their regions
# - locus numbers (GenomicLocus) shift and are not comparable between runs:
#   FUMA numbers loci by position, so each new locus renumbers the following
# - in Mariona's analysis these SNPs were annotated manually (part of her
#   1,899 manual SNPs), although FUMA could annotate them
# Our run is the one used from here on; Mariona's counts (32,014 annotated,
# 1,899 manual, 856 lead SNPs, 537 loci) are not expected to match.
# TO TELL MARIONA: her maternal FUMA run lost the mp-only SNPs because of the
# missing alleles.

# Merge by uniqID: the runs do not have the same candidate SNPs (see 2.3), so
# the merge keeps only the SNPs in both (97,616)
snps_mb_jllp <- merge(snps_all_mb, snps_all_jllp, by = "uniqID",
                      suffixes = c("_mb", "_jllp"))
nrow(snps_mb_jllp)                                 # 97,616

snps_cols <- setdiff(colnames(snps_all_mb), "uniqID")
snps_n_diff <- sapply(snps_cols, function(col) {
  sum(!same_value(snps_mb_jllp[[paste0(col, "_mb")]],
                  snps_mb_jllp[[paste0(col, "_jllp")]]))
})
snps_n_diff
#        rsID               chr               pos non_effect_allele     effect_allele
#           0                 0                 0                 0                 0
#         MAF             gwasP              beta                se                r2
#           0                 0                 0                 0              3460
#   IndSigSNP      GenomicLocus       nearestGene              dist              func
#        3559             95636                 0                 0              1397
#        CADD               RDB       minChrState    commonChrState        posMapFilt
#           0                 0                 0                 0                 0
# eqtlMapFilt         ciMapFilt
#           0                 0
# - r2, IndSigSNP: SNPs now in LD with a newly included mp-only SNP
# - GenomicLocus: locus renumbering, not different loci (compared in step 4)
# - func: not expected (ANNOVAR consequence does not depend on the input);
#   checked below

# 2.4.1 func: which consequences differ?
func_diff <- !same_value(snps_mb_jllp$func_mb, snps_mb_jllp$func_jllp)
sum(func_diff)                                     # 1,397
table(mb = snps_mb_jllp$func_mb[func_diff], jllp = snps_mb_jllp$func_jllp[func_diff])
# Input SNPs or reference panel SNPs?
table(input_snp = snps_mb_jllp$uniqID[func_diff] %in% snps_input_mat$uniqID)
# input_snp
# FALSE 
# 1397 

# All 1,397 func differences are reference panel SNPs (in LD with the input
# SNPs, but not in our input); none are input SNPs, so the annotation of our
# SNPs is not affected (script 3 keeps input SNPs only). Likely cause: FUMA
# runs ANNOVAR per job on its own set of candidate SNPs, which differs between
# the two runs (+3,757 reference panel SNPs in Joana's run).


# 2.5 Which input SNPs are annotated in one run only?
input_only_jllp <- setdiff(snps_jllp$uniqID, snps_mb$uniqID)
input_only_mb   <- setdiff(snps_mb$uniqID, snps_jllp$uniqID)
length(input_only_jllp)                            # 1,063
length(input_only_mb)                              # 0

# Are they the mp-only SNPs (N = 764 in our FUMA input)?
# N records where the statistics come from: 864 = all mothers (527 + 337),
# 764 = paired mothers (427 + 337), used for SNPs without all-mothers results
# uniqID built from our input: chr:pos:allele1:allele2, alleles in alphabetical order
fuma_input_jllp <- read.table(gzfile(fuma_input_file), header = TRUE, sep = "\t")
fuma_input_jllp$uniqID <- paste(fuma_input_jllp$CHR, fuma_input_jllp$POS,
                                pmin(fuma_input_jllp$A1, fuma_input_jllp$A2),
                                pmax(fuma_input_jllp$A1, fuma_input_jllp$A2), sep = ":")
stopifnot(all(input_only_jllp %in% fuma_input_jllp$uniqID))

table(mp_only = fuma_input_jllp$N[match(input_only_jllp, fuma_input_jllp$uniqID)] == 764)
# mp_only
# TRUE 
# 1063 
# TRUE 1,063: all extra SNPs are mp-only

# How many mp-only SNPs did each run annotate?
mp_only_uniqID <- fuma_input_jllp$uniqID[fuma_input_jllp$N == 764]
length(mp_only_uniqID)                             # 1,068
sum(mp_only_uniqID %in% snps_mb$uniqID)            # 0 (dropped by FUMA in Mariona's run)
sum(mp_only_uniqID %in% snps_jllp$uniqID)          # 1,063

# The 5 mp-only SNPs not annotated in Joana's run either: are they the 5 SNPs
# whose meta-analysis alleles do not match the SNP ID (see script 3)?
mp_only_not_annot <- setdiff(mp_only_uniqID, snps_jllp$uniqID)
mp_only_not_annot
# [1] "5:131447648:C:T" "6:29740477:C:T"  "6:29742003:A:G"  "6:29771621:C:G"  "17:2260255:C:T" 

# Not the 5 allele-mismatch SNPs of script 3. Three are in the MHC region
# (chr6, 25-34 Mb), excluded from FUMA annotation; the other two are in
# regions where FUMA often places no locus (chr5, chr17; long LD, or SNP not
# in the reference panel). Like the other SNPs not annotated by FUMA, they
# get a manual locus in script 3.

# script 3: 16:10201960:C_G, 19:23733723:A_G, 21:40602103:C_T,
#           21:40650567:C_G, 22:30959074:C_G

#==============================================================================#----
# 3. LEAD SNPs (leadSNPs.txt)                                                  #----
#==============================================================================#----
lead_mb   <- read.table(file.path(dir_fuma_mb,   "leadSNPs.txt"), header = TRUE, sep = "\t")
lead_jllp <- read.table(file.path(dir_fuma_jllp, "leadSNPs.txt"), header = TRUE, sep = "\t")
nrow(lead_mb)                                      # 856 lead SNPs
nrow(lead_jllp)                                    # 899

# 3.1 Lead SNPs in one run only
lead_only_mb  <- setdiff(lead_mb$uniqID, lead_jllp$uniqID)
lead_only_jllp <- setdiff(lead_jllp$uniqID, lead_mb$uniqID)
length(lead_only_mb)              # 16 lead SNPs lost in Joana's run
length(lead_only_jllp)            # 59 new lead SNPs in Joana's run

# New lead SNPs that are mp-only SNPs (expected: most of them)
sum(lead_only_jllp %in% mp_only_uniqID) # 59

# 3.2 Lead SNPs in both runs: same P-value and independent SNPs
# (independent SNP lists sorted, so the order within the list does not matter)
# GenomicLocus is not compared: locus numbers shift between runs
lead_mb$IndSigSNPs   <- sort_list(lead_mb$IndSigSNPs)
lead_jllp$IndSigSNPs <- sort_list(lead_jllp$IndSigSNPs)

lead_mb_jllp <- merge(lead_mb, lead_jllp, by = "uniqID", suffixes = c("_mb", "_jllp"))
nrow(lead_mb_jllp)                                 # 840 lead SNPs in both runs

lead_cols <- c("rsID", "p", "nIndSigSNPs", "IndSigSNPs")
lead_n_diff <- sapply(lead_cols, function(col) {
  sum(!same_value(lead_mb_jllp[[paste0(col, "_mb")]],
                  lead_mb_jllp[[paste0(col, "_jllp")]]))
})
lead_n_diff
# rsID and p: expected 0
# nIndSigSNPs, IndSigSNPs: may differ for lead SNPs near the new SNPs
# rsID           p nIndSigSNPs  IndSigSNPs 
# 0           0          53          74 

#==============================================================================#----
# 4. GENOMIC RISK LOCI (GenomicRiskLoci.txt)                                   #----
#==============================================================================#----
loci_mb   <- read.table(file.path(dir_fuma_mb,   "GenomicRiskLoci.txt"), header = TRUE, sep = "\t")
loci_jllp <- read.table(file.path(dir_fuma_jllp, "GenomicRiskLoci.txt"), header = TRUE, sep = "\t")
nrow(loci_mb)                                      # 537 loci
nrow(loci_jllp)                                    # 565 loci (new SNPs)

# Locus numbers are not comparable between runs (FUMA numbers loci by
# position, so new loci shift the numbers): loci are matched by coordinates
loci_mb$locus_key   <- paste(loci_mb$chr,   loci_mb$start,   loci_mb$end,   sep = ":")
loci_jllp$locus_key <- paste(loci_jllp$chr, loci_jllp$start, loci_jllp$end, sep = ":")

sum(loci_mb$locus_key %in% loci_jllp$locus_key)    # 493 loci identical in both runs
sum(!(loci_mb$locus_key %in% loci_jllp$locus_key)) # 44 Mariona's loci that changed
sum(!(loci_jllp$locus_key %in% loci_mb$locus_key)) # 72 new or changed loci in Joana's run

# Identical loci: same content (lead SNP, number of SNPs, independent and lead SNPs)
loci_mb_jllp <- merge(loci_mb, loci_jllp, by = "locus_key", suffixes = c("_mb", "_jllp"))

loci_cols <- c("rsID", "nSNPs", "nGWASSNPs", "nIndSigSNPs", "nLeadSNPs")
loci_n_diff <- sapply(loci_cols, function(col) {
  sum(!same_value(loci_mb_jllp[[paste0(col, "_mb")]],
                  loci_mb_jllp[[paste0(col, "_jllp")]]))
})
loci_n_diff                                        # expected 0 for every column
# rsID       nSNPs   nGWASSNPs nIndSigSNPs   nLeadSNPs 
# 3          63          63          30           5 
#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----