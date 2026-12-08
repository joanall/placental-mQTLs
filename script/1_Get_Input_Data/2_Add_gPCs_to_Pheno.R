#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Adds the first 5 genetic principal components (gPC1-5),
# computed in 1_1_Get_gPCs.R, to the covariate dataset of each subset. They are
# matched by FID_IID, so each placenta gets the gPCs of the genotyped
# individual in that subset (the mother in mp and m, the child in cp and c).
# The gPCs are later used as covariates to compute the mPCs and in the mQTL models.
#
# [INPUT]: 
# - gPCs from 1_1_Get_gPCs.R (20 per sample):
#   db/{mp,cp,m,c}/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_{mp,cp,m,c}_pca.eigenvec
  
# Pheno data - 4 each per susbet 

# [OUTPUT]:Overwrite input pheno now with gPCs per subset
# - Paired mothers (N=427): "db/mp/pheno_mp.rds
# - Paired children (N=427): "db/mp/pheno_cp.rds
# - All mothers (N=527): "db/mp/pheno_m.rds
# - All children (N=463): "db/mp/pheno_c.rds


#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----
# Get gPCA eigenvec and pheno data
pca_path <- "db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp_pca.eigenvec"
pcs_mp <- read.table(pca_path, header = FALSE) # 427 x 21
pheno_mp <- readRDS("db/mp/pheno_mp.rds")

# Rename colanmes, from V1, V2, V3 to meaningful names: FID_IID (FID_IID) + PC1-20
colnames(pcs_mp) <- c("FID_IID",  paste0("gPC", 1:20))

# Add 5 first gPCs into Pheno Data,  by FID_IID
pheno_mp <- cbind(pheno_mp, pcs_mp[match(pheno_mp$FID_IID, pcs_mp$FID_IID), paste0("gPC", 1:5)])
saveRDS(pheno_mp, "db/mp/pheno_mp.rds")

#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----

# Get gPCA eigenvec and pheno data
pca_path <- "db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp_pca.eigenvec"
pcs_cp <- read.table(pca_path, header = FALSE) # 427 x 21
pheno_cp <- readRDS("db/cp/pheno_cp.rds")

# Rename colanmes, from V1, V2, V3 to meaningful names: FID_IID (FID_IID) + PC1-20
colnames(pcs_cp) <- c("FID_IID",  paste0("gPC", 1:20))

# Add 5 first gPCs into Pheno Data,  by FID_IID
pheno_cp <- cbind(pheno_cp, pcs_cp[match(pheno_cp$FID_IID, pcs_cp$FID_IID), paste0("gPC", 1:5)])
saveRDS(pheno_cp, "db/cp/pheno_cp.rds")

#==============================================================================#----
# All mothers (N=527)                                                          #----
#==============================================================================#----

# Get gPCA eigenvec and pheno data
pca_path <- "db/m/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_m_pca.eigenvec"
pcs_m <- read.table(pca_path, header = FALSE) # 427 x 21
pheno_m <- readRDS("db/m/pheno_m.rds")

# Rename colanmes, from V1, V2, V3 to meaningful names: FID_IID (FID_IID) + PC1-20
colnames(pcs_m) <- c("FID_IID",  paste0("gPC", 1:20))

# Add 5 first gPCs itno Pheno Data,  by FID_IID
pheno_m <- cbind(pheno_m, pcs_m[match(pheno_m$FID_IID, pcs_m$FID_IID), paste0("gPC", 1:5)])
saveRDS(pheno_m, "db/m/pheno_m.rds")

#==============================================================================#----
# All children (N=463)                                                         #----
#==============================================================================#----

# Get gPCA eigenvec and pheno data
pca_path <- "db/c/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_c_pca.eigenvec"
pcs_c <- read.table(pca_path, header = FALSE) # 427 x 21
pheno_c <- readRDS("db/c/pheno_c.rds")

# Rename colanmes, from V1, V2, V3 to meaningful names: FID_IID (FID_IID) + PC1-20
colnames(pcs_c) <- c("FID_IID",  paste0("gPC", 1:20))

# Add 5 first gPCs itno Pheno Data,  by FID_IID
pheno_c <- cbind(pheno_c, pcs_c[match(pheno_c$FID_IID, pcs_c$FID_IID), paste0("gPC", 1:5)])
saveRDS(pheno_c, "db/c/pheno_c.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----