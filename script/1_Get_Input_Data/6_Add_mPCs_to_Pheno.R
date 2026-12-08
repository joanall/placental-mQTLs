#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Adds the retained DNAm principal components (mPCs) to the
# covariate dataset of each subset. Retained mPCs are those explaining at least
# 1% of the variance and without genetic associations in the previous script
# (GWAS without covariates, P < 1e-7).
#
# The retained mPCs are renamed mPC1, mPC2, ... in their original order, so
# that mPC1-mPC5 in TensorQTL are always the first 5 retained mPCs (e.g. if
# mPC3 was excluded, the original mPC4 becomes mPC3). The mapping from original
# to new names is printed in the log.

# mPCs are added by FID_IID. Each dataset is saved as .rds, and as a tab-separated .txt 
# with FID_IID as first column, which is the covariate format TensorQTL reads. 
# The datasets then contain all model covariates: sex, the 6 cell type proportions, 
# gPC1–5 and the retained mPCs.

# [INPUT]: 
# - Retained mPCs from the previous script (#IID + mPCs):
#   db/{mp,cp,m,c}/final_mpcs_{mp,cp,m,c}.rds
# - Pheno datasets with gPC1-5:
#   db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.rds

# [OUPUT]:  Pheno datasets with the retained mPCs added
#   db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.rds
#   db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.txt

#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----
# Load retained mPCs and pheno
mpcs_mp  <- as.data.frame(readRDS("db/mp/final_mpcs_mp.rds"))   # #IID + retained mPCs
pheno_mp <- readRDS("db/mp/pheno_mp.rds")

# Rename retained mPCs to mPC1, mPC2, ... in their original order
mpc_old_mp <- setdiff(colnames(mpcs_mp), "#IID")
colnames(mpcs_mp) <- c("#IID", paste0("mPC", seq_along(mpc_old_mp)))

# Add mPCs by FID_IID
pheno_mp <- merge(pheno_mp, mpcs_mp, by.x = "FID_IID", by.y = "#IID", all.x = TRUE)

# Save .rds and .txt for TensorQTL (merge already puts FID_IID first)
saveRDS(pheno_mp, "db/mp/pheno_mp.rds")
write.table(pheno_mp,
            file = "db/mp/pheno_mp.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----
# Load retained mPCs and pheno
mpcs_cp  <- as.data.frame(readRDS("db/cp/final_mpcs_cp.rds"))   # #IID + retained mPCs
pheno_cp <- readRDS("db/cp/pheno_cp.rds")

# Rename retained mPCs to mPC1, mPC2, ... in their original order
mpc_old_cp <- setdiff(colnames(mpcs_cp), "#IID")
colnames(mpcs_cp) <- c("#IID", paste0("mPC", seq_along(mpc_old_cp)))

# Add mPCs by FID_IID
pheno_cp <- merge(pheno_cp, mpcs_cp, by.x = "FID_IID", by.y = "#IID", all.x = TRUE)
stopifnot(nrow(pheno_cp) == 427, !anyNA(pheno_cp$mPC1))        # no sample lost or without mPCs

# Save .rds and .txt for TensorQTL 
saveRDS(pheno_cp, "db/cp/pheno_cp.rds")
write.table(pheno_cp,
            file = "db/cp/pheno_cp.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

#==============================================================================#----
# All Mothers (N=527)                                                          #----
#==============================================================================#----
# Load retained mPCs and pheno
mpcs_m  <- as.data.frame(readRDS("db/m/final_mpcs_m.rds"))      # #IID + retained mPCs
pheno_m <- readRDS("db/m/pheno_m.rds")

# Rename retained mPCs to mPC1, mPC2, ... in their original order
mpc_old_m <- setdiff(colnames(mpcs_m), "#IID")
colnames(mpcs_m) <- c("#IID", paste0("mPC", seq_along(mpc_old_m)))

# Add mPCs by FID_IID
pheno_m <- merge(pheno_m, mpcs_m, by.x = "FID_IID", by.y = "#IID", all.x = TRUE)

# Save .rds and .txt for TensorQTL 
saveRDS(pheno_m, "db/m/pheno_m.rds")
write.table(pheno_m,
            file = "db/m/pheno_m.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

#==============================================================================#----
# All Children (N=463)                                                         #----
#==============================================================================#----
# Load retained mPCs and pheno
mpcs_c  <- as.data.frame(readRDS("db/c/final_mpcs_c.rds"))      # #IID + retained mPCs
pheno_c <- readRDS("db/c/pheno_c.rds")

# Rename retained mPCs to mPC1, mPC2, ... in their original order
mpc_old_c <- setdiff(colnames(mpcs_c), "#IID")
colnames(mpcs_c) <- c("#IID", paste0("mPC", seq_along(mpc_old_c)))

# Add mPCs by FID_IID
pheno_c <- merge(pheno_c, mpcs_c, by.x = "FID_IID", by.y = "#IID", all.x = TRUE)


# Save .rds and .txt for TensorQTL
saveRDS(pheno_c, "db/c/pheno_c.rds")
write.table(pheno_c,
            file = "db/c/pheno_c.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----