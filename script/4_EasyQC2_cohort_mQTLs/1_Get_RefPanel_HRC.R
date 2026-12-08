#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Prepares the HRC r1.1 reference panel (GRCh37, MAC >= 5 sites)
# for the cohort-level QC with EasyQC. EasyQC merges each cohort's mQTL results
# with this reference by a common SNP identifier (CPAID), then uses the
# reference alleles and frequencies to align effect alleles and flag
# inconsistent SNPs.
#
# CPAID = chr:pos:allele1_allele2, with the two alleles in alphabetical order
# (e.g. a SNP with REF = G and ALT = A gets 1:794332:A_G). Because the allele
# order no longer depends on which allele is REF, the same SNP gets the same
# CPAID in every cohort and in the reference. The same CPAID format is created
# for the mQTL results inside EasyQC.
#
# The genotype data were imputed with HRC r1.1 on the Michigan Imputation
# Server, so this panel matches the imputation reference.

# # [INPUT]
# - HRC r1.1 sites file, downloaded by this script:
#   https://github.com/comorment/containers (reference/hrc/HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz)
#   Same file as on the Sanger FTP:
#   ftp://ngs.sanger.ac.uk/production/hrc/HRC.r1-1/HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz
#
# [OUTPUT]:
# - HRC panel with a CPAID column (alphabetical allele order) and #CHROM
#   renamed to CHROM, as read by EasyQC:
#   db/ref/HRC.r1-1.GRCh37.wgs.mac5.sites.CPAID.tab.gz


#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
ref_dir   <- "db/ref"
hrc_raw   <- file.path(ref_dir, "HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz")
hrc_cpaid <- file.path(ref_dir, "HRC.r1-1.GRCh37.wgs.mac5.sites.CPAID.tab.gz")
hrc_url   <- "https://github.com/comorment/containers/blob/main/reference/hrc/HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz?raw=1"

dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# 1. Download HRC panel                                                        #----
#==============================================================================#----
if (!file.exists(hrc_raw)) {
  system2("wget", args = c("-O", shQuote(hrc_raw), shQuote(hrc_url)))
}

# Check: file exists and is a compressed table, not an error page
stopifnot(file.exists(hrc_raw), file.size(hrc_raw) > 1e6)
system(sprintf("file %s", shQuote(hrc_raw)))   # expected: Blocked GNU Zip Format (BGZF)
system(sprintf("zcat %s | head -n 6", shQuote(hrc_raw)))

# #CHROM	POS	ID	REF	ALT	AC	AN	AF	AC_EXCLUDING_1000G	AN_EXCLUDING_1000G	AF_EXCLUDING_1000G	AA
# 1	13380	rs571093408	C	G	5	64940	7.69941e-05	0	59950	0	.
# 1	16071	rs541172944	G	A	8	64940	0.000123191	0	59950	0	G
# 1	16141	rs529651976	C	T	9	64940	0.000138589	4	59950	6.67223e-05	C
# 1	16280	.	T	C	43	64940	0.00066215	2	59950	3.33611e-05	T

#==============================================================================#----
# 2. Build CPAID: chr:pos:allele1_allele2, alleles in alphabetical order       #----
#==============================================================================#----
# awk: rename #CHROM to CHROM in the header and add CPAID as last column;
# for each SNP, sort REF and ALT alphabetically before building the ID
cmd_cpaid <- sprintf(r"(zcat %s | awk 'BEGIN{OFS="\t"}
  NR==1 { sub(/^#CHROM$/, "CHROM", $1); print $0, "CPAID"; next }
  { a = $4; b = $5; if (a > b) { t = a; a = b; b = t }; print $0, $1":"$2":"a"_"b }' | gzip > %s)",
  shQuote(hrc_raw), shQuote(hrc_cpaid))

system(cmd_cpaid)

#==============================================================================#----
# 3. Checks                                                                    #----
#==============================================================================#----
# First rows: CHROM header, CPAID as last column
system(sprintf("zcat %s | head -n 5", shQuote(hrc_cpaid)))

# Same number of lines as the original (no SNPs lost)
n_lines_raw   <- as.numeric(system(sprintf("zcat %s | wc -l", shQuote(hrc_raw)),   intern = TRUE))
n_lines_cpaid <- as.numeric(system(sprintf("zcat %s | wc -l", shQuote(hrc_cpaid)), intern = TRUE))
stopifnot(n_lines_raw == n_lines_cpaid)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----