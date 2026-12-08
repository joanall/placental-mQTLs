#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: This script computes the genetic principal components (gPCs) ,
# eigenvalues which capture genetic ancestry. They are used later in two steps:
#  - Computation of the mPCs: gPCs are included as covariates when computing the 
#    DNAm principal components (mPCs), so that the mPCs do not capture ancestry.
#  - mQTL models:  gPCs are included as covariates to control for population 
#    stratification, since allele frequencies and DNAm levels can both differ 
#    between ancestry groups.

# gPCs are computed within each subset rather than in the whole BiSC sample.
# Removing individuals changes the genetic covariance structure (for example
# the ancestry composition), which can shift the PCs, so PCs from the whole
# sample would not describe each subset accurately.

# Steps, with PLINK 2, per subset:
#   2) LD pruning on autosomes (--indep-pairwise 50 5 0.2): windows of 50 SNPs,
#      shifted by 5 SNPs, keeping SNPs with r2 < 0.2
#   3) PCA on the pruned autosomal SNPs (--pca 20); the first 5 gPCs are used
#      as covariates

# [INPUT]: 4 PLINK subsets(pgen/pvar/psam):
# - db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp 
# - db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp 
# - db/m/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_m   
# - db/c/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_c   

# [OUTPUT]: For each PLINK subdataset we obtain
#   - file _pruned .log/.prune.in/.prune.out
#   - file _pca .log/.eigenvec/.eigenval 


#==============================================================================#----
# GET gPCS and PCA for PAIRED SUBSET                                           #----
#==============================================================================#----
# Get directory
working_dir <- getwd()
path_to_plink <- Sys.which("plink2")

#==============================================================================#----
# Paired Mothers                                                               #----
#==============================================================================#----
# Filtered PLINK
infile_mp  <- file.path(working_dir, "db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp")

# Define output names
prune_mp  <- paste0(infile_mp, "_pruned")
pca_mp <- paste0(infile_mp, "_pca")

# 1. LD pruning, autosomes only 
system2(path_to_plink, args = c(
  "--pfile", infile_mp,
  "--indep-pairwise", "50", "5", "0.2",
  "--out", prune_mp
))

# 2. PCA on pruned autosomal SNPs
system2(path_to_plink, args = c(
  "--pfile", infile_mp,
  "--extract", paste0(prune_mp , ".prune.in"),
  "--pca", "20",
  "--out", pca_mp 
))



#==============================================================================#----
# Paired Children                                                              #----
#==============================================================================#----
# Filtered PLINK
infile_cp  <- file.path(working_dir, "db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp")

# Define output names
prune_cp <- paste0(infile_cp, "_pruned")
pca_cp <- paste0(infile_cp, "_pca")

# 1. LD pruning, autosomes only 
system2(path_to_plink, args = c(
  "--pfile", infile_cp,
  "--indep-pairwise", "50", "5", "0.2",
  "--out", prune_cp
))

# 2. PCA on pruned autosomal SNPs
system2(path_to_plink, args = c(
  "--pfile", infile_cp,
  "--extract", paste0(prune_cp , ".prune.in"),
  "--pca", "20",
  "--out", pca_cp 
))

#==============================================================================#----
# All Mothers                                                                  #----
#==============================================================================#----
# Filtered PLINK
infile_m  <- file.path(working_dir, "db/m/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_m")

# Define output names
prune_m <- paste0(infile_m, "_pruned")
pca_m <- paste0(infile_m, "_pca")

# 1. LD pruning, autosomes only 
system2(path_to_plink, args = c(
  "--pfile", infile_m,
  "--indep-pairwise", "50", "5", "0.2",
  "--out", prune_m
))

# 2. PCA on pruned autosomal SNPs
system2(path_to_plink, args = c(
  "--pfile", infile_m,
  "--extract", paste0(prune_m, ".prune.in"),
  "--pca", "20",
  "--out", pca_m 
))


#==============================================================================#----
# All Children                                                                 #----
#==============================================================================#----
# Filtered PLINK
infile_c <- file.path(working_dir, "db/c/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_c")

# Define output names
prune_c <- paste0(infile_c, "_pruned")
pca_c <- paste0(infile_c, "_pca")

# 1. LD pruning, autosomes only 
system2(path_to_plink, args = c(
  "--pfile", infile_c,
  "--indep-pairwise", "50", "5", "0.2",
  "--out", prune_c
))

# 2. PCA on pruned autosomal SNPs
system2(path_to_plink, args = c(
  "--pfile", infile_c,
  "--extract", paste0(prune_c, ".prune.in"),
  "--pca", "20",
  "--out", pca_c 
))


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
















