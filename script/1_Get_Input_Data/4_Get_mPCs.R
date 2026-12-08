#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Computes the DNAm principal components (mPCs), following the
# GoDMC2 protocol. mPCs capture non-genetic variation in placental DNAm (e.g.
# technical or environmental) and are used as covariates in the mQTL models.
#
# Steps, per subset:
#   1. Regress RNT1 (RNT beta values, from 1_3_Get_RNT.R) on sex, gPC1-5 and the
#      6 cell type proportions; keep the residuals
#   2. Select the 20,000 CpGs with the most variable residuals
#   3. Rank normal transform the residuals of these CpGs again (RNT2)
#   4. PCA on RNT2; keep mPCs explaining at least 1% of the variance
#
# The next scripts test the retained mPCs for genetic associations (GWAS without
# covariates, p < 1e-7), discard any mPC with an association, and add the first
# 5 remaining mPCs to the covariate datasets.

# [INPUT]:
# - RNT1 DNAm values in BED format: db/{mp,cp,m,c}/rnt_pladnam_{mp,cp,m,c}.bed
# - Covariate datasets (including gPC1-5): db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.rds
#
# [OUTPUT]: 
# - mPCs explaining >= 1% of variance, as PLINK phenotype files
#   db/{mp,cp,m,c}/mpcs_{mpcp,m,c}.txt - for each subset 


#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----
# Filtered PLINK
rnt_mp <- "db/mp/rnt_pladnam_mp.bed"
pheno_mp <- "db/mp/pheno_mp.rds"

# Load RNT & format to matrix: samples (FID_IID) x CpGs
rnt <- as.data.frame(fread(rnt_mp)) # CpGs x Basename
rownames(rnt) <- rnt$ID 
rnt <- rnt[,-c(1:4)] # remove chr, start, end and ID columns
rnt_t <- t(rnt) # transpose datatable - Basename x CpGs

# Load Pheno Data 
pheno <- readRDS(pheno_mp) 
rownames(pheno) <- pheno$FID_IID

# Check: Order  in RNT == Pheno
pheno_ordered <- pheno[rownames(rnt_t), ]
stopifnot(nrow(pheno_ordered) == 427, !anyNA(pheno_ordered$FID_IID))
stopifnot(all(rownames(rnt_t) == rownames(pheno_ordered)))

# 1. Run LM : methylation(RNT) ~ fetal sex + gPCs + 6 CTprop
fit <- lm(as.matrix(rnt_t) ~ sex_0y_c + gPC1 + gPC2 + gPC3 + gPC4 + gPC5 + 
            Trophoblasts + Stromal + Hofbauer + Endothelial + nRBC + Syncytiotrophoblast, 
           data = pheno_ordered)

# 2. Get residuals 
residuals <- fit$residuals # Basename x CpGs 

# 3. Calculate RNT of the residues (RNT2) 
rnt2 <- qnorm(t(apply(residuals, 1, rank, ties.method = "average")) / (ncol(residuals) + 1))

# 4. Get variance explained by each probe
variance_per_probe <- apply(rnt2, 2, var) # numeric, " 1 row" is variance x all CpGs

# 5. Select the 20.000 most variable methylation probes 
top_20000_variance <- order(variance_per_probe, decreasing = TRUE)[1:20000]
methylation_data_top_20000 <- rnt2[, top_20000_variance] #matrix
methylation_data_top_20000[1:2,1:2]

# 6. Perform PCA on RNT2 to get mPCs
PC_result <- prcomp(methylation_data_top_20000, scale. = TRUE)

# 7. Calculate the variance explained by each mPC and filter those explaining at least 1% of the total variance
variance_explained <- (PC_result$sdev)^2 / sum((PC_result$sdev)^2)
pcs_to_keep <- which(variance_explained >= 0.01) # 5

# 8. # Add "#IID"  rownames as columns 1 so PLINK2 recognizes it
pca_result_selected <- data.frame(rownames(methylation_data_top_20000),
                                  PC_result$x[, pcs_to_keep, drop = FALSE])
colnames(pca_result_selected) <- c("#IID", paste0("mPC", pcs_to_keep))

# Save as PLINK phenotype file 
write.table(x = pca_result_selected, 
            file = "db/mp/mpcs_mp.txt", 
            col.names = T, 
            row.names = F, 
            sep="\t", quote = F)


#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----
# Filtered PLINK
rnt_cp <- "db/cp/rnt_pladnam_cp.bed"
pheno_cp <- "db/cp/pheno_cp.rds"

# Load RNT & format to matrix: samples (FID_IID) x CpGs
rnt <- as.data.frame(fread(rnt_cp)) # CpGs x samples
rownames(rnt) <- rnt$ID 
rnt <- rnt[,-c(1:4)] # remove chr, start, end and ID columns
rnt_t <- t(rnt) # transpose - samples x CpGs

# Load Pheno Data 
pheno <- readRDS(pheno_cp) 
rownames(pheno) <- pheno$FID_IID

# Check: Order  in RNT == Pheno
pheno_ordered <- pheno[rownames(rnt_t), ]
stopifnot(nrow(pheno_ordered) == 427, !anyNA(pheno_ordered$FID_IID))
stopifnot(all(rownames(rnt_t) == rownames(pheno_ordered)))

# 1. Run LM : methylation(RNT) ~ fetal sex + gPCs + 6 CTprop
fit <- lm(as.matrix(rnt_t) ~ sex_0y_c + gPC1 + gPC2 + gPC3 + gPC4 + gPC5 + 
            Trophoblasts + Stromal + Hofbauer + Endothelial + nRBC + Syncytiotrophoblast, 
          data = pheno_ordered)

# 2. Get residuals 
residuals <- fit$residuals # samples x CpGs 

# 3. Calculate RNT of the residues (RNT2) 
rnt2 <- qnorm(t(apply(residuals, 1, rank, ties.method = "average")) / (ncol(residuals) + 1))

# 4. Get variance explained by each probe
variance_per_probe <- apply(rnt2, 2, var)

# 5. Select the 20.000 most variable methylation probes 
top_20000_variance <- order(variance_per_probe, decreasing = TRUE)[1:20000]
methylation_data_top_20000 <- rnt2[, top_20000_variance] #matrix
methylation_data_top_20000[1:2,1:2]

# 6. Perform PCA on RNT2 to get mPCs
PC_result <- prcomp(methylation_data_top_20000, scale. = TRUE)

# 7. Calculate the variance explained by each mPC and filter those explaining at least 1% of the total variance
variance_explained <- (PC_result$sdev)^2 / sum((PC_result$sdev)^2)
pcs_to_keep <- which(variance_explained >= 0.01)

# 8. Add "#IID" as column 1 so PLINK2 recognizes it
pca_result_selected <- data.frame(rownames(methylation_data_top_20000),
                                  PC_result$x[, pcs_to_keep, drop = FALSE])
colnames(pca_result_selected) <- c("#IID", paste0("mPC", pcs_to_keep))

# Save as PLINK phenotype file 
write.table(x = pca_result_selected, 
            file = "db/cp/mpcs_cp.txt", 
            col.names = T, 
            row.names = F, 
            sep="\t", quote = F)

#==============================================================================#----
# All Mothers (N=527)                                                          #----
#==============================================================================#----
# Filtered PLINK
rnt_m <- "db/m/rnt_pladnam_m.bed"
pheno_m <- "db/m/pheno_m.rds"

# Load RNT & format to matrix: samples (FID_IID) x CpGs
rnt <- as.data.frame(fread(rnt_m)) # CpGs x samples
rownames(rnt) <- rnt$ID 
rnt <- rnt[,-c(1:4)] # remove chr, start, end and ID columns
rnt_t <- t(rnt) # transpose - samples x CpGs

# Load Pheno Data 
pheno <- readRDS(pheno_m) 
rownames(pheno) <- pheno$FID_IID

# Check: Order  in RNT == Pheno
pheno_ordered <- pheno[rownames(rnt_t), ]
stopifnot(nrow(pheno_ordered) == 527, !anyNA(pheno_ordered$FID_IID))
stopifnot(all(rownames(rnt_t) == rownames(pheno_ordered)))

# 1. Run LM : methylation(RNT) ~ fetal sex + gPCs + 6 CTprop
fit <- lm(as.matrix(rnt_t) ~ sex_0y_c + gPC1 + gPC2 + gPC3 + gPC4 + gPC5 + 
            Trophoblasts + Stromal + Hofbauer + Endothelial + nRBC + Syncytiotrophoblast, 
          data = pheno_ordered)

# 2. Get residuals 
residuals <- fit$residuals # samples x CpGs 

# 3. Calculate RNT of the residues (RNT2) 
rnt2 <- qnorm(t(apply(residuals, 1, rank, ties.method = "average")) / (ncol(residuals) + 1))

# 4. Get variance explained by each probe
variance_per_probe <- apply(rnt2, 2, var)

# 5. Select the 20.000 most variable methylation probes 
top_20000_variance <- order(variance_per_probe, decreasing = TRUE)[1:20000]
methylation_data_top_20000 <- rnt2[, top_20000_variance] #matrix
methylation_data_top_20000[1:2,1:2]

# 6. Perform PCA on RNT2 to get mPCs
PC_result <- prcomp(methylation_data_top_20000, scale. = TRUE)

# 7. Calculate the variance explained by each mPC and filter those explaining at least 1% of the total variance
variance_explained <- (PC_result$sdev)^2 / sum((PC_result$sdev)^2)
pcs_to_keep <- which(variance_explained >= 0.01)

# 8. Add "#IID" as column 1 so PLINK2 recognizes it
pca_result_selected <- data.frame(rownames(methylation_data_top_20000),
                                  PC_result$x[, pcs_to_keep, drop = FALSE])
colnames(pca_result_selected) <- c("#IID", paste0("mPC", pcs_to_keep))

# Save as PLINK phenotype file 
write.table(x = pca_result_selected, 
            file = "db/m/mpcs_m.txt", 
            col.names = T, 
            row.names = F, 
            sep="\t", quote = F)

#==============================================================================#----
# All Children (N=463)                                                         #----
#==============================================================================#----
# Filtered PLINK
rnt_c <- "db/c/rnt_pladnam_c.bed"
pheno_c <- "db/c/pheno_c.rds"

# Load RNT & format to matrix: samples (FID_IID) x CpGs
rnt <- as.data.frame(fread(rnt_c)) # CpGs x samples
rownames(rnt) <- rnt$ID 
rnt <- rnt[,-c(1:4)] # remove chr, start, end and ID columns
rnt_t <- t(rnt) # transpose - samples x CpGs

# Load Pheno Data 
pheno <- readRDS(pheno_c) 
rownames(pheno) <- pheno$FID_IID

# Check: Order  in RNT == Pheno
pheno_ordered <- pheno[rownames(rnt_t), ]
stopifnot(nrow(pheno_ordered) == 463, !anyNA(pheno_ordered$FID_IID))
stopifnot(all(rownames(rnt_t) == rownames(pheno_ordered)))

# 1. Run LM : methylation(RNT) ~ fetal sex + gPCs + 6 CTprop
fit <- lm(as.matrix(rnt_t) ~ sex_0y_c + gPC1 + gPC2 + gPC3 + gPC4 + gPC5 + 
            Trophoblasts + Stromal + Hofbauer + Endothelial + nRBC + Syncytiotrophoblast, 
          data = pheno_ordered)

# 2. Get residuals 
residuals <- fit$residuals # samples x CpGs 

# 3. Calculate RNT of the residues (RNT2) 
rnt2 <- qnorm(t(apply(residuals, 1, rank, ties.method = "average")) / (ncol(residuals) + 1))

# 4. Get variance explained by each probe
variance_per_probe <- apply(rnt2, 2, var)

# 5. Select the 20.000 most variable methylation probes 
top_20000_variance <- order(variance_per_probe, decreasing = TRUE)[1:20000]
methylation_data_top_20000 <- rnt2[, top_20000_variance] #matrix
methylation_data_top_20000[1:2,1:2]

# 6. Perform PCA on RNT2 to get mPCs
PC_result <- prcomp(methylation_data_top_20000, scale. = TRUE)

# 7. Calculate the variance explained by each mPC and filter those explaining at least 1% of the total variance
variance_explained <- (PC_result$sdev)^2 / sum((PC_result$sdev)^2)
pcs_to_keep <- which(variance_explained >= 0.01)

# 8. Add "#IID" as column 1 so PLINK2 recognizes it
pca_result_selected <- data.frame(rownames(methylation_data_top_20000),
                                  PC_result$x[, pcs_to_keep, drop = FALSE])
colnames(pca_result_selected) <- c("#IID", paste0("mPC", pcs_to_keep))

# Save as PLINK phenotype file 
write.table(x = pca_result_selected, 
            file = "db/c/mpcs_c.txt", 
            col.names = T, 
            row.names = F, 
            sep="\t", quote = F)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----