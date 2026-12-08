#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated December 2026
#==============================================================================#

# [DESCRIPTION]: Prepares the FUMA input (SNP2GENE module;
# https://fuma.ctglab.nl/tutorial) to annotate the SNPs of the suggestive
# fetal mQTLs (paired children meta-analysis, cp, P <= 5e-8). FUMA works with
# SNPs, not SNP-CpG pairs, so each SNP is kept once, with the statistics of its
# most significant mQTL. SNPs are identified by chromosome and position
# (GRCh37/hg19). Run in FUMA with the same settings for the maternal and fetal sets.
#   1. Suggestive fetal mQTLs: 482,895 mQTLs, 159,047 SNPs
#   2. One row per SNP: the mQTL with the smallest P-value (ties broken by |z|)
#   3. Very small P-values capped at 1e-300, keeping their order (see below)
#   4. SNPs split by chromosome into 4 FUMA jobs
#   5. SNP list linking our SNP ID (CPAID) to the FUMA uniqID
#
# Changes compared with the first fetal run (job 790580) and with Mariona's
# fetal run (job 753784):
#   - Very small P-values: GWAMA writes P = 0 below ~5e-324 (409 SNPs, |z| > ~38),
#     and 400 more SNPs have P < 1e-300. FUMA skips P = 0, and values this small
#     are at the limit of what can be stored and read, so all 809 are set to
#     1e-300 and just above, in order of |z| (step 4.1): FUMA still picks the
#     strongest SNP as lead SNP. Mariona's run lost the 409 SNPs with P = 0.
#   - Split into 4 jobs: the full set (159,047 SNPs) stopped with ERROR:timeout
#     after FUMA's 8 h limit (job 790580), most likely because of server load
#     (Mariona's job with the same input and settings finished; see
#     Check_FUMA_Fetal_MB_JLLP.R). The SNPs are split by chromosome into 4 parts
#     with similar numbers of SNPs (step 6). LD, independent SNPs, lead SNPs and
#     loci are defined within chromosomes, so the results are the same as one
#     job, except that locus numbers restart in each part (renumbered when the
#     4 outputs are combined in script 3).
#
# FUMA jobs:
#   - Old input (409 P = 0 set to 1e-300; the 400 P < 1e-300 left as they were;
#     no |z| tie-break), run 2026-11-27: part1 790768, part2 790767,
#     part3 790769, part4 790770. Used for now to continue with scripts 2-3;
#     loci and gene mapping are the same, lead SNPs can differ in the loci with
#     capped SNPs.
#   - New input (this version): part1 ____, part2 ____, part3 ____, part4 ____
#     (to replace the old ones when done)

# [INPUT]: characterised mQTLs, paired children (Step 6):
#   results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds

# [OUTPUT]: results/7_Fetal_Annotation/1_fuma_input_fetal/
#   - fuma_input_fetal_sug.txt.gz           : FUMA input, all SNPs (reference
#                                             file for checks; not uploaded)
#       CHR   chromosome (1-22)
#       POS   position (GRCh37/hg19)
#       A1    effect allele
#       A2    other allele
#       BETA  effect size of A1
#       SE    standard error of BETA
#       P     P-value (no missing values, minimum 1e-300)
#       N     meta-analysis sample size (cp: 427 BiSC + 337 INMA)
#   - fuma_input_fetal_sug_part{1-4}.txt.gz : FUMA input split by chromosome,
#                                             one FUMA job per part
#   - fuma_input_fetal_sug_parts.txt        : chromosomes and number of SNPs per part
#   - snps_fuma_input_fetal_sug.txt         : SNP list, all SNPs
#       snp     our SNP ID (CPAID, chr:pos:allele1_allele2)
#       uniqID  FUMA SNP ID (chr:pos:allele1:allele2, alleles in alphabetical
#               order), built from the CPAID, not from A1/A2

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
dir_out <- "results/7_Fetal_Annotation/1_fuma_input_fetal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# Sample size of the cp meta-analysis (BiSC + INMA paired children)
n_meta <- 427 + 337

# Number of FUMA jobs
n_parts <- 4

#==============================================================================#----
# Fetal mQTLs                                                                  #----
#==============================================================================#----
# 1. Load data
fet_mqtl <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")
sum(fet_mqtl$pval_bn)                              # 372,196 Bonferroni mQTLs  OK

# 2. Keep suggestive mQTLs
fet_mqtl <- fet_mqtl[fet_mqtl$pval_sug, ]
nrow(fet_mqtl)                                     # 482,895  - OK
length(unique(fet_mqtl$snp))                       # 159,047  - OK

# 3. One row per SNP: most significant mQTL of each SNP (ties at P = 0 broken by |z|)
fet_mqtl <- fet_mqtl[order(fet_mqtl$pval, -abs(fet_mqtl$coef / fet_mqtl$se)), ]
fet_snp  <- fet_mqtl[!duplicated(fet_mqtl$snp), ]
stopifnot(nrow(fet_snp) == length(unique(fet_mqtl$snp)))

# 4. FUMA columns (Z kept temporarily to order the P-values capped in 4.1)
fuma_fet <- data.frame(
  CHR  = as.integer(fet_snp$snp_chr),
  POS  = as.integer(fet_snp$snp_pos),
  A1   = fet_snp$ea,
  A2   = fet_snp$nea,
  BETA = fet_snp$coef,
  SE   = fet_snp$se,
  P    = fet_snp$pval,
  N    = n_meta,
  Z    = fet_snp$coef / fet_snp$se
)
fuma_fet <- fuma_fet[order(fuma_fet$CHR, fuma_fet$POS), ]

# 4.1 Very small P-values: GWAMA writes P = 0 below ~5e-324 (|z| > ~38), and
# values below ~1e-300 are at the limit of what can be stored and read. FUMA
# skips P = 0, so all P < 1e-300 (zeros included) are set to values from 1e-300
# upwards, in order of |z| (largest |z| = smallest P), so FUMA still picks the
# strongest SNP as lead SNP. All stay below 1.001e-300, i.e. below every real P.
sum(fuma_fet$P == 0)                               # 409
sum(fuma_fet$P > 0 & fuma_fet$P < 1e-300)          # 400
summary(abs(fuma_fet$Z[fuma_fet$P == 0]))          # |z| of the P = 0 SNPs
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 38.51   40.00   41.52   42.84   44.54   53.71 
capped <- fuma_fet$P < 1e-300
sum(capped)                                        # 809
z_rank <- rank(-abs(fuma_fet$Z[capped]), ties.method = "first")
fuma_fet$P[capped] <- 1e-300 * (1 + (z_rank - 1) * 1e-6)
stopifnot(all(fuma_fet$P >= 1e-300),
          max(fuma_fet$P[capped]) < min(fuma_fet$P[!capped]))
fuma_fet$Z <- NULL                                 # not a FUMA column

# Checks: no missing values, chromosomes 1-22, one row per SNP (chr, pos and
# alleles; some positions have two different SNPs)
stopifnot(!anyNA(fuma_fet),
          all(fuma_fet$CHR %in% 1:22),
          !anyDuplicated(paste(fuma_fet$CHR, fuma_fet$POS,
                               pmin(fuma_fet$A1, fuma_fet$A2), pmax(fuma_fet$A1, fuma_fet$A2))))
head(fuma_fet)
# CHR    POS A1 A2      BETA       SE        P   N
# 46873   1 845635  T  C -0.654817 0.053099 6.65e-35 764
# 44993   1 846808  T  C -0.629874 0.050152 3.86e-36 764
# 43947   1 847228  T  C -0.669405 0.052759 7.55e-37 764
# 44698   1 850062  T  A -0.656656 0.052120 2.34e-36 764
# 47726   1 850123  T  C -0.645104 0.052717 2.15e-34 764
# 45587   1 851190  A  G -0.649901 0.052042 9.48e-36 764

# 5. SNP list (all SNPs)
# FUMA's uniqID (chr:pos:allele1:allele2, alleles in alphabetical order) is our
# SNP ID (CPAID, chr:pos:allele1_allele2) with "_" replaced by ":"
snps_input_fet <- data.frame(
  snp    = fet_snp$snp,
  uniqID = sub("_", ":", fet_snp$snp)
)
stopifnot(!anyDuplicated(snps_input_fet$uniqID)) #159,047

# Check: meta-analysis alleles vs SNP ID alleles (maternal: 0 mismatches)
alleles_meta  <- paste(pmin(fet_snp$ea, fet_snp$nea), pmax(fet_snp$ea, fet_snp$nea), sep = "_")
alleles_snpid <- sub("^[^:]+:[^:]+:", "", fet_snp$snp)
sum(alleles_meta != alleles_snpid)                 # expected 0

# 6. Split by chromosome into n_parts FUMA jobs
# Chromosomes are taken from largest to smallest (number of SNPs), and each
# one goes to the part with fewest SNPs so far, so the parts have similar
# sizes. A chromosome is never split between parts.
snps_chr <- sort(table(fuma_fet$CHR), decreasing = TRUE)
part_chr <- integer(0)                             # part of each chromosome
part_n   <- rep(0, n_parts)                        # SNPs per part so far
for (chr in names(snps_chr)) {
  part <- which.min(part_n)
  part_chr[chr] <- part
  part_n[part]  <- part_n[part] + snps_chr[[chr]]
}
fuma_fet_part <- part_chr[as.character(fuma_fet$CHR)]

# Checks: every SNP in one part, no SNP lost
stopifnot(!anyNA(fuma_fet_part), sum(table(fuma_fet_part)) == nrow(fuma_fet))
table(fuma_fet_part)                               # SNPs per part: __ / __ / __ / __
table(fuma_fet_part[capped])                       # capped SNPs per part (lead SNPs
# can differ from the old jobs only here)

# Summary of the parts: chromosomes and number of SNPs
parts_summary <- data.frame(
  part   = seq_len(n_parts),
  n_snps = as.vector(table(factor(fuma_fet_part, levels = seq_len(n_parts)))),
  chr    = sapply(seq_len(n_parts), function(p)
    paste(sort(as.integer(names(part_chr)[part_chr == p])), collapse = ","))
)
parts_summary
# part n_snps             chr
# 1    1  38662   6,15,17,19,20
# 2    2  40857   1,5,7,9,13,18
# 3    3  41011 4,8,11,14,16,21
# 4    4  38517    2,3,10,12,22

# 7. Save (gzipped, tab-separated, header without "#")
# 7.1 All SNPs (reference file for checks) and SNP list
write.table(fuma_fet, gzfile(file.path(dir_out, "fuma_input_fetal_sug.txt.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(snps_input_fet, file.path(dir_out, "snps_fuma_input_fetal_sug.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Check: the capped P-values are still all different once written
p_check <- read.table(gzfile(file.path(dir_out, "fuma_input_fetal_sug.txt.gz")), header = TRUE)$P
length(unique(p_check[p_check < 1.001e-300]))      # expected 809

# 7.2 One file per FUMA job, and the parts summary
for (p in seq_len(n_parts)) {
  write.table(fuma_fet[fuma_fet_part == p, ],
              gzfile(file.path(dir_out, paste0("fuma_input_fetal_sug_part", p, ".txt.gz"))),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(parts_summary, file.path(dir_out, "fuma_input_fetal_sug_parts.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----


