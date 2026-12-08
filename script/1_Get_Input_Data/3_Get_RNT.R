#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Prepares the placental DNAm data for TensorQTL. For each subset,
# beta values are rank normal transformed per CpG (RNT) and written in the BED
# format TensorQTL requires. CpGs on the sex chromosomes are removed.
# The RNT values are used in two steps:
#   1) computation of the mPCs
#   2) the mQTL models in TensorQTL
#
# BED format (tab-separated, one row per CpG, sorted by chromosome and position;
# start is 0-based, end is the CpG position):
#   #Chr  start   end    ID          sample1  sample2  ...  sampleN
#   1     12344   12345  cg00000001  0.54     -0.12    ...  0.33

# Steps, per subset:
# 1. Rank normal transform the beta values of each CpG across samples.
# 2. Add chromosome and position of each CpG (Illumina EPIC annotation, hg19).
# 3. Remove CpGs on the X and Y chromosomes.
# 4. Set BED coordinates and sort by chromosome and position.


# [INPUT]:
# Filtered Methylation Data saved in .rds: CpGs × samples, columns named FID_IID, no other information 
#   - Paired mother (N=427): db/mp/betas_pladnam_mp.rds
#   - Paired children (N=427): db/cp/betas_pladnam_cp.rds
#   - All mother (N=527): db/m/betas_pladnam_m.rds
#   - All children (N=463): db/c/betas_pladnam_c.rds

# [OUTPUT]: 
# - RNT DNAm values in BED format, autosomal CpGs: rows are CpGs and 
# columns are chromosome, start, end, CpG ID, then one column per participant (FID_IID)
# and chromosme star end id
#   - Paired mother (N=427): db/mp/rnt_pladnam_mp.bed 
#   - Paired children (N=427): db/cp/rnt_pladnam_cp.bed
#   - All mother (N=527): db/m/rnt_pladnam_m.bed
#   - All children (N=463): db/c/rnt_pladnam_c.bed

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

# Load libraries
library(minfi)
library(stringr)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
library(readr)

# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("IlluminaHumanMethylationEPICanno.ilm10b4.hg19")

library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
annot <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----
# Load methylation data 
betas <- readRDS("db/mp/betas_pladnam_mp.rds") 

# Transform beta values 
rnt <- qnorm(t(apply(betas, 1, rank, ties.method = "average"))/ (ncol(betas)+1))

# Tune into BED-like format 

# 1. Annotate CpGs (1=Row.names, 2=chr, 4 = pos.1)
annot_rnt <- merge(x=annot[,c(1,2,2,4)], y=rnt, by=0)

# 2. Make CpG names' as row.names of the data.frame 
rownames(annot_rnt) <- annot_rnt$Row.names
annot_rnt <- annot_rnt[,-1]  #Remove column with CpG names'

# 3. Change "chr1" by "1" 
annot_rnt$chr = stringr::str_remove(annot_rnt$chr, "chr")

# 4. Change column names to BED typical colum names 
colnames(annot_rnt)[1:4] <- c("#Chr", "start", "end", "ID")

# 5. Remove CpGs on sexual Chr
annot_rnt_sex <- annot_rnt[annot_rnt$`#Chr`!=("Y"),]
annot_rnt_sex <- annot_rnt_sex[annot_rnt_sex$`#Chr`!=("X"),]

# 6. Define the CpG-window (end = start + 1)
annot_rnt_sex$end <- annot_rnt_sex$start + 1

# 7. Sort rows by Chr, start, end, ID
annot_rnt_sex <- annot_rnt_sex[order(
  as.integer(annot_rnt_sex$`#Chr`),  
  annot_rnt_sex$start,
  annot_rnt_sex$end,
  annot_rnt_sex$ID
), ]

# Save 
write.table(x = annot_rnt_sex, 
            file = "db/mp/rnt_pladnam_mp.bed", 
            quote = FALSE, 
            sep = "\t", 
            row.names = FALSE, 
            col.names = TRUE)

#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----

# Load methylation data 
betas <- readRDS("db/cp/betas_pladnam_cp.rds") 

# Transform beta values 
rnt <- qnorm(t(apply(betas, 1, rank, ties.method = "average"))/ (ncol(betas)+1))

# Tune into BED-like format 

# 1. Annotate CpGs (1=Row.names, 2=chr, 4 = pos.1)
annot_rnt <- merge(x=annot[,c(1,2,2,4)], y=rnt, by=0)

# 2. Make CpG names' as row.names of the data.frame 
rownames(annot_rnt) <- annot_rnt$Row.names
annot_rnt <- annot_rnt[,-1]  #Remove column with CpG names'

# 3. Change "chr1" by "1" 
annot_rnt$chr = stringr::str_remove(annot_rnt$chr, "chr")

# 4. Change column names to BED typical colum names 
colnames(annot_rnt)[1:4] <- c("#Chr", "start", "end", "ID")

# 5. Remove CpGs on sexual Chr
annot_rnt_sex <- annot_rnt[annot_rnt$`#Chr`!=("Y"),]
annot_rnt_sex <- annot_rnt_sex[annot_rnt_sex$`#Chr`!=("X"),]

# 6. Define the CpG-window (end = start + 1)
annot_rnt_sex$end <- annot_rnt_sex$start + 1

# 7. Sort rows by Chr, start, end, ID
annot_rnt_sex <- annot_rnt_sex[order(
  as.integer(annot_rnt_sex$`#Chr`),  
  annot_rnt_sex$start,
  annot_rnt_sex$end,
  annot_rnt_sex$ID
), ]

# Save 
write.table(x = annot_rnt_sex, 
            file = "db/cp/rnt_pladnam_cp.bed", 
            quote = FALSE, 
            sep = "\t", 
            row.names = FALSE, 
            col.names = TRUE)


#==============================================================================#----
# All mothers (N=527)                                                          #----
#==============================================================================#----

# Load methylation data 
betas <- readRDS("db/m/betas_pladnam_m.rds") 

# Transform beta values 
rnt <- qnorm(t(apply(betas, 1, rank, ties.method = "average"))/ (ncol(betas)+1))

# Tune into BED-like format 

# 1. Annotate CpGs (1=Row.names, 2=chr, 4 = pos.1)
annot_rnt <- merge(x=annot[,c(1,2,2,4)], y=rnt, by=0)

# 2. Make CpG names' as row.names of the data.frame 
rownames(annot_rnt) <- annot_rnt$Row.names
annot_rnt <- annot_rnt[,-1]  #Remove column with CpG names'

# 3. Change "chr1" by "1" 
annot_rnt$chr = stringr::str_remove(annot_rnt$chr, "chr")

# 4. Change column names to BED typical colum names 
colnames(annot_rnt)[1:4] <- c("#Chr", "start", "end", "ID")

# 5. Remove CpGs on sexual Chr
annot_rnt_sex <- annot_rnt[annot_rnt$`#Chr`!=("Y"),]
annot_rnt_sex <- annot_rnt_sex[annot_rnt_sex$`#Chr`!=("X"),]

# 6. Define the CpG-window (end = start + 1)
annot_rnt_sex$end <- annot_rnt_sex$start + 1

# 7. Sort rows by Chr, start, end, ID
annot_rnt_sex <- annot_rnt_sex[order(
  as.integer(annot_rnt_sex$`#Chr`),  
  annot_rnt_sex$start,
  annot_rnt_sex$end,
  annot_rnt_sex$ID
), ]

# Save 
write.table(x = annot_rnt_sex, 
            file = "db/m/rnt_pladnam_m.bed", 
            quote = FALSE, 
            sep = "\t", 
            row.names = FALSE, 
            col.names = TRUE)

#==============================================================================#----
# All children (N=463)                                                         #----
#==============================================================================#----

# Load methylation data 
betas <- readRDS("db/c/betas_pladnam_c.rds") 

# Transform beta values 
rnt <- qnorm(t(apply(betas, 1, rank, ties.method = "average"))/ (ncol(betas)+1))

# Tune into BED-like format 

# 1. Annotate CpGs (1=Row.names, 2=chr, 4 = pos.1)
annot_rnt <- merge(x=annot[,c(1,2,2,4)], y=rnt, by=0)

# 2. Make CpG names' as row.names of the data.frame 
rownames(annot_rnt) <- annot_rnt$Row.names
annot_rnt <- annot_rnt[,-1]  #Remove column with CpG names'

# 3. Change "chr1" by "1" 
annot_rnt$chr = stringr::str_remove(annot_rnt$chr, "chr")

# 4. Change column names to BED typical colum names 
colnames(annot_rnt)[1:4] <- c("#Chr", "start", "end", "ID")

# 5. Remove CpGs on sexual Chr
annot_rnt_sex <- annot_rnt[annot_rnt$`#Chr`!=("Y"),]
annot_rnt_sex <- annot_rnt_sex[annot_rnt_sex$`#Chr`!=("X"),]

# 6. Define the CpG-window (end = start + 1)
annot_rnt_sex$end <- annot_rnt_sex$start + 1

# 7. Sort rows by Chr, start, end, ID
annot_rnt_sex <- annot_rnt_sex[order(
  as.integer(annot_rnt_sex$`#Chr`),  
  annot_rnt_sex$start,
  annot_rnt_sex$end,
  annot_rnt_sex$ID
), ]

# Save 
write.table(x = annot_rnt_sex, 
            file = "db/c/rnt_pladnam_c.bed", 
            quote = FALSE, 
            sep = "\t", 
            row.names = FALSE, 
            col.names = TRUE)


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

