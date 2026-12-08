#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code: Itziar González
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Runs EasyQC2 to quality-control and harmonise the TensorQTL
# trans mQTL results of each subset before the meta-analysis. EasyQC2 does not
# run any association: it adds chromosome, position and alleles from the
# PLINK .pvar, merges with the HRC reference panel by CPAID (chr:pos with
# alleles in alphabetical order), aligns effect alleles to the reference,
# removes invalid values, produces QC plots and writes a standardised file.
# All steps and file names are defined in script/4_2_Param_EasyQC.ecf. 

# Steps (defined in the .ecf):
#   1) Define input files: TensorQTL results, .pvar, HRC reference
#   2) Merge the .pvar into the TensorQTL results (adds CHROM, POS, REF, ALT)
#   3) File QC: remove invalid or missing P, BETA, SE, EAF; report in .rep file
#   4) Add CPAID column (chr:pos with alleles in alphabetical order)
#   5) Merge with HRC by CPAID; align effect alleles to the reference
#   6) QC plots: PZ plot and allele frequency check
#   7) Write final file in the standard format

# [INPUT] (defined in the .ecf):
# - TensorQTL trans mQTL results: results/{mp,cp,m,c}/trans_mqtls_{mp,cp,m,c}.tsv.gz
# - PLINK 2 variant files (.pvar): chromosome, position, REF and ALT of each SNP
#   db/{mp,cp,m,c}/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_{mp,cp,m,c}.pvar
# - HRC reference panel with CPAID: db/ref/HRC.r1-1.GRCh37.wgs.mac5.sites.CPAID.tab.gz
# See "INPUT FILES NEEDED" below for the format of each.

# [OUTPUT] (in results/EasyQC2/):
# - Tab-separated file per subset, with columns:
#   QTL (CpG_cpaid, e.g. cg24108215_1:100002882:G_T, alleles alphabetical),
#   P, BETA, SE, EAF, N, CHROM, POS, OTHER_ALLELE, EFFECT_ALLELE
#   BETA and EAF refer to EFFECT_ALLELE.
# - QC report (.rep) with the number of variants kept and dropped at each step
# - QC plots: PZ plot and allele frequency plot (.png)

#==============================================================================#
# INSTALL EASYQC2                                                              #----
#==============================================================================#
# Activate conda environment: conda activate mqtl_env
#
# EasyQC2 is an extension of the EasyQC R package, with improved functionality.
# The current version and documentation are available in the CHARGE-GLI section:
#   https://www.genepi-regensburg.de/charge-gl
# Group website:
#   https://www.uni-regensburg.de/medizin/epidemiologie-praeventivmedizin/genetische-epidemiologie/charge-gli
# Current version: EasyQC2_1.1.2.tar.gz
#
# Citation:
#   Winkler et al. Quality control and conduct of genome-wide association
#   meta-analyses. Nature Protocols 2014.
#   And, if possible, the webpage: https://www.genepi-regensburg.de/easyqc2
#
# Steps (only once):
# 1) Download the .tar.gz file from https://www.genepi-regensburg.de/charge-gl
#    (clicking the link downloads it automatically)
# 2) Move the .tar.gz file to this working folder (manually)
# 3) Install the R packages EasyQC2 needs:
#    install.packages(c("plotrix", "forestplot", "Cairo", "data.table"), dependencies = TRUE)
# 4) Install EasyQC2 (in bash):
#    R CMD INSTALL EasyQC2_1.1.2.tar.gz

#==============================================================================#----
# RUN EASYQC                                                                   #----
#==============================================================================#----

library(EasyQC2)
# Run mQTL
EasyQC2("script/4_EasyQC2_cohort_mQTLs/2_Define_Steps_EasyQC.ecf")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----










