#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTUOIN]: Formats the EasyQC2-cleaned mQTL results of BiSC and INMA as
# GWAMA study files, and writes the GWAMA input list (.in) for each
# meta-analysis. Both cohorts were harmonised with EasyQC2 against HRC, so
# mQTLs have the same ID in both (QTL = CpG_CPAID) and the same effect allele
# (HRC ALT).
#
# Meta-analyses (as in the analysis plan):
# - mp: BiSC paired mothers + INMA paired mothers
# - cp: BiSC paired children + INMA paired children
# - m:  BiSC all mothers  + INMA paired mothers 
#
# [INPUT]: EasyQC2 output per cohort and subset (tab-separated), with columns
#   QTL, P, BETA, SE, EAF, N, CHROM, POS, OTHER_ALLELE, EFFECT_ALLELE
# - BiSC: results/4_EasyQC2_cohort_mQTLs/{mp,cp,m}/CLEANED.bisc_{mp,cp,m}.txt
# - INMA: results/INMA_results/CLEANED_inma_mother.txt (mothers)
#         results/INMA_results/CLEANED_inma_child.txt  (children)
#
# [OUTPUT]: per meta-analysis, in results/5_Meta_mQTLs/{mp,cp,m}/:
# - GWAMA study files: bisc_mQTLs_gwamaf_*.txt, inma_mQTLs_gwamaf_*.txt, with
#   columns MARKERNAME, EA, NEA, EAF, BETA, SE, P, N

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

library(data.table)

inma_child_file <- "results/INMA_results/CLEANED_inma_children.txt"   
inma_mother_file  <- "results/INMA_results/CLEANED_inma_mother.txt"   # check file name

#==============================================================================#----
# Paired mothers (mp): BiSC mp + INMA paired mothers                           #----
#==============================================================================#----
dir.create("results/5_Meta_mQTLs/mp", recursive = TRUE, showWarnings = FALSE)

bisc_mp <- fread("results/4_EasyQC2_cohort_mQTLs/mp/CLEANED.bisc_mp.txt")
inma_mp <- fread(inma_mother_file)

# 1. Columns as expected by GWAMA
bisc_mp_gwama <- bisc_mp[, .(MARKERNAME = QTL, EA = EFFECT_ALLELE, NEA = OTHER_ALLELE,
                             EAF = EAF, BETA = BETA, SE = SE, P = P, N = N)]
inma_mp_gwama <- inma_mp[, .(MARKERNAME = QTL, EA = EFFECT_ALLELE, NEA = OTHER_ALLELE,
                             EAF = EAF, BETA = BETA, SE = SE, P = P, N = N)]

# Check: unique mQTL IDs in each file
stopifnot(!anyDuplicated(bisc_mp_gwama$MARKERNAME), !anyDuplicated(inma_mp_gwama$MARKERNAME))

# 2. Save study files and GWAMA input list
study_bisc_mp <- "results/5_Meta_mQTLs/mp/bisc_mQTLs_gwamaf_mp.txt"
study_inma_mp <- "results/5_Meta_mQTLs/mp/inma_mQTLs_gwamaf_mp.txt"
fwrite(bisc_mp_gwama, study_bisc_mp, sep = "\t")
fwrite(inma_mp_gwama, study_inma_mp, sep = "\t")

#==============================================================================#----
# Paired children (cp): BiSC cp + INMA paired children                         #----
#==============================================================================#----
dir.create("results/5_Meta_mQTLs/cp", recursive = TRUE, showWarnings = FALSE)

bisc_cp <- fread("results/4_EasyQC2_cohort_mQTLs/cp/CLEANED.bisc_cp.txt")
inma_cp <- fread(inma_child_file)

bisc_cp_gwama <- bisc_cp[, .(MARKERNAME = QTL, EA = EFFECT_ALLELE, NEA = OTHER_ALLELE,
                             EAF = EAF, BETA = BETA, SE = SE, P = P, N = N)]
inma_cp_gwama <- inma_cp[, .(MARKERNAME = QTL, EA = EFFECT_ALLELE, NEA = OTHER_ALLELE,
                             EAF = EAF, BETA = BETA, SE = SE, P = P, N = N)]

stopifnot(!anyDuplicated(bisc_cp_gwama$MARKERNAME), !anyDuplicated(inma_cp_gwama$MARKERNAME))

study_bisc_cp <- "results/5_Meta_mQTLs/cp/bisc_mQTLs_gwamaf_cp.txt"
study_inma_cp <- "results/5_Meta_mQTLs/cp/inma_mQTLs_gwamaf_cp.txt"
fwrite(bisc_cp_gwama, study_bisc_cp, sep = "\t")
fwrite(inma_cp_gwama, study_inma_cp, sep = "\t")

#==============================================================================#----
# All mothers (m): BiSC m + INMA paired mothers (all INMA mothers are paired)  #----
#==============================================================================#----

dir.create("results/5_Meta_mQTLs/m", recursive = TRUE, showWarnings = FALSE)

bisc_m <- fread("results/4_EasyQC2_cohort_mQTLs/m/CLEANED.bisc_m.txt")
inma_m <- fread(inma_mother_file)

bisc_m_gwama <- bisc_m[, .(MARKERNAME = QTL, EA = EFFECT_ALLELE, NEA = OTHER_ALLELE,
                           EAF = EAF, BETA = BETA, SE = SE, P = P, N = N)]
inma_m_gwama <- inma_m[, .(MARKERNAME = QTL, EA = EFFECT_ALLELE, NEA = OTHER_ALLELE,
                           EAF = EAF, BETA = BETA, SE = SE, P = P, N = N)]

stopifnot(!anyDuplicated(bisc_m_gwama$MARKERNAME), !anyDuplicated(inma_m_gwama$MARKERNAME))

study_bisc_m <- "results/5_Meta_mQTLs/m/bisc_mQTLs_gwamaf_m.txt"
study_inma_m <- "results/5_Meta_mQTLs/m/inma_mQTLs_gwamaf_m.txt"
fwrite(bisc_m_gwama, study_bisc_m, sep = "\t")
fwrite(inma_m_gwama, study_inma_m, sep = "\t")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----


