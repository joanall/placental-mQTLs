#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Filters the BiSC placental DNAm beta values (565 placentas)
# into the four analysis subsets, using the dictionaries created by
# 2_Get_IDs_to_filter_PLINK.R. Columns are renamed from the array sample ID
# (Basename) to the genotype ID (FID_IID), so that DNAm and genotype sample
# names match in TensorQTL. In the maternal subsets (mp, m), each placenta is
# labelled with its mother's FID_IID: maternal mQTL models use the child's
# placental DNAm as outcome.
#
# Runs in parallel with the PLINK filtering script: both depend only on the
# outputs of Script 2.


# [INPUT]:
# - Placental DNAm object (processedOut, 807,201 CpGs x 565 placentas):
# "/PROJECTES/BISC_OMICS/data_final/methyl/child/0y/placenta_EPIC_QCPACE_20220823/BISC_Pla_MethylEPIC_Preprocessed_20231115.RData" 
# - Dict IDs susbets to be filtered from Script 2: 
#   - Paired mother (N=427): db/mp/id_dict_pladnam_gwas_mp.rds
#   - Paired children (N=427): db/cp/id_dict_pladnam_gwas_cp.rds
#   - All mother (N=427): db/m/id_dict_pladnam_gwas_m.rds
#   - All children (N=427): db/c/id_dict_pladnam_gwas_c.rds

# [OUTPUT]: 
# Filtered Methylation Data saved in .rds: 
#   - Paired mother (N=427): db/mp/betas_pladnam_mp.rds
#   - Paired children (N=427): db/cp/betas_pladnam_cp.rds
#   - All mother (N=427): db/m/betas_pladnam_m.rds
#   - All children (N=427): db/c/betas_pladnam_c.rds

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

meth_path <- "/PROJECTES/BISC_OMICS/data_final/methyl/child/0y/placenta_EPIC_QCPACE_20220823/BISC_Pla_MethylEPIC_Preprocessed_20231115.RData"
load(meth_path) #named object processedOut

# Get methylation Beta values  
betas <- processedOut$processedBetas
dim(betas) # 807201 CpGs  x 565 child samples 


#==============================================================================#----
# Filter Methylation Data                                                      #----
#==============================================================================#----
# Filter paired mums (N=427)
ids <- readRDS("db/mp/id_dict_pladnam_gwas_mp.rds")
subset_betas <- betas[, colnames(betas) %in% ids$Basename] 
name_map <- setNames(ids$FID_IID, ids$Basename)
colnames(subset_betas) <- name_map[colnames(subset_betas)]
saveRDS(subset_betas, file = "db/mp/betas_pladnam_mp.rds")

# Filter paired children (N=427)
ids <- readRDS("db/cp/id_dict_pladnam_gwas_cp.rds")
subset_betas <- betas[, colnames(betas) %in% ids$Basename] 
name_map <- setNames(ids$FID_IID, ids$Basename)
colnames(subset_betas) <- name_map[colnames(subset_betas)]
saveRDS(subset_betas, file = "db/cp/betas_pladnam_cp.rds")

# Filter all mums (N=527)
ids <- readRDS("db/m/id_dict_pladnam_gwas_m.rds")
subset_betas <- betas[, colnames(betas) %in% ids$Basename] 
name_map <- setNames(ids$FID_IID, ids$Basename)
colnames(subset_betas) <- name_map[colnames(subset_betas)]
saveRDS(subset_betas, file = "db/m/betas_pladnam_m.rds")

# Filter all children (N=463)
ids <- readRDS("db/c/id_dict_pladnam_gwas_c.rds")
subset_betas <- betas[, colnames(betas) %in% ids$Basename] 
name_map <- setNames(ids$FID_IID, ids$Basename)
colnames(subset_betas) <- name_map[colnames(subset_betas)]
saveRDS(subset_betas, file = "db/c/betas_pladnam_c.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

