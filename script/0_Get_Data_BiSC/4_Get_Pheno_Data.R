#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Builds one dataset of covariates and descriptive variables for
# all 565 placentas with DNAm, then filters it into the four analysis subsets.
# Variables come from three sources, linked by Basename (DNAm) and by the
# mother's and child's IDs:
#   - DNAm object: cell type proportions and technical variables
#   - BiSC questionnaire data (df2): sociodemographic and pregnancy variables
#   - Genotype metadata: genetic ancestry of mother and child
# Each subset dataset is ordered as its dictionary and includes FID_IID, so it
# matches the genotype (PLINK) and DNAm (betas) sample names in TensorQTL.
# Only model covariates are coded as numeric (TensorQTL needs numeric input);
# categorical variables used only for descriptives are kept as factors.
# Genetic (gPCs) and DNAm (mPCs) principal components are added in next scripts.

# Variables:
#   Mother:    hospital_delivery, ethnicity_m_3cat, age_12w_m,
#              educ_level_m_3cat, gwas_anc_3c_m
#   Child:     sex_0y_c (Girl = 0, Boy = 1), ethnicity_c_4cat, weight_0y_c,
#              gestage_0y_c_weeks, gwas_anc_3c_c
#   Pregnancy: prematurity_c_2cat, C_DG (gestational diabetes),
#              hdp_denovo_m (gestational hypertension), pe_total_m (preeclampsia)
#   Placenta:  cell type proportions (syncytiotrophoblasts, trophoblasts,
#              stromal, Hofbauer, endothelial, nRBC)
#   Technical: Meanlog2oddsContamination, covid_confinement_m_3cat,
#              array.pos, Array, quality_260_280


# [INPUT]:
# - BiSC questionnaire data (df2): db/1126_jllaurado_mQTLs.RData

# - genotype metadata
#   /PROJECTES/BISC_OMICS/data_final/gwas/mother_child_father/
#            gsa_qc_all_20250710/BISC_GWAS_metadata_final_20250910.xlsx

# - DNAm object (processedOut)
#   /PROJECTES/BISC_OMICS/data_final/methyl/child/0y/
#           placenta_EPIC_QCPACE_20220823/BISC_Pla_MethylEPIC_Preprocessed_20231115.RData

# [OUTPUT]: One dataset per subset (rows = placentas, ordered as dictionary):
# - Paired mothers (N=427): "db/mp/pheno_mp.rds
# - Paired children (N=427): "db/mp/pheno_cp.rds
# - All mothers (N=527): "db/mp/pheno_m.rds
# - All children (N=463): "db/mp/pheno_c.rds



#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
# Load all input DBs
meth_path <- "/PROJECTES/BISC_OMICS/data_final/methyl/child/0y/placenta_EPIC_QCPACE_20220823/BISC_Pla_MethylEPIC_Preprocessed_20231115.RData"
load(meth_path) # named object processedOut

load("db/1126_jllaurado_mQTLs.RData") # named df2

plink_pheno_path <- "/PROJECTES/BISC_OMICS/data_final/gwas/mother_child_father/gsa_qc_all_20250710/BISC_GWAS_metadata_final_20250910.xlsx"
plink_pheno_data <- readxl::read_excel(plink_pheno_path)


#==============================================================================#----
# Methylation related covariables                                              #----
#==============================================================================#----

# Get Cell Type Proportions  processedOut$Omega
ct_prop <- data.frame(processedOut$Omega)
ct_prop$Basename <- rownames(ct_prop)

# Get technical variables 
dnam_cov <- data.frame(processedOut$mset@colData)
dnam_cov <- dnam_cov[,c('Basename', 
                        'id_child', 
                        'id_mother', 
                        'Meanlog2oddsContamination',
                        "covid_confinement_m_3cat",
                        "array.pos",
                        "Array",
                        "quality_260_280")]

# Merge 
dnam_cov <- merge(dnam_cov, ct_prop, by = "Basename")
rm(processedOut, ct_prop)

#==============================================================================#----
# Sociodemographic related covariables                                         #----
#==============================================================================#----
df2 <- df2[ ,c("id_bisc",
               
               # mother-related
               "hospital_delivery", 
               "ethnicity_m_3cat",  
               "age_12w_m",
               "educ_level_m_3cat",     
                      
               # child-related
               "sex_0y_c", 
               "ethnicity_c_4cat", 
               "weight_0y_c", 
               "gestage_0y_c_weeks" , 
                      
               # pregnancy-related
               "prematurity_c_2cat", 
               "C_DG", 
               "hdp_denovo_m", 
               "pe_total_m")
            ]


# Merge socio covs with pladnam_cov
# Comment: id_bisc == "10000111" -> mother id because it ends with "11"
dnam_cov <- merge(dnam_cov, df2,  by.x = "id_mother", by.y = 'id_bisc')

rm(df2)

#==============================================================================#----
# Genetic-related covariables                                                  #----
#==============================================================================#----

# Get "gwas_anc_3c" for the mother and the child based on IID
dnam_cov$gwas_anc_3c_m <- plink_pheno_data$gwas_anc_3c[match(dnam_cov$id_mother, plink_pheno_data$IID)]  
dnam_cov$gwas_anc_3c_c <- plink_pheno_data$gwas_anc_3c[match(dnam_cov$id_child, plink_pheno_data$IID)]  

rm(plink_pheno_data)

#==============================================================================#----
# Recode to numeric variables to be used for modeeling in TensorQTL            #----
#==============================================================================#----

# Recode sex_0y_c as Girl = 0 , Boy = 1 
dnam_cov$sex_0y_c[dnam_cov$sex_0y_c == "Girl"] <- 0
dnam_cov$sex_0y_c[dnam_cov$sex_0y_c == "Boy"] <- 1
dnam_cov$sex_0y_c <- as.numeric(dnam_cov$sex_0y_c)

# Recode Hsp  as  HSPau = 0 , HSjD = 1, Other, Home, Maternitat = 2
dnam_cov$hospital_delivery <- as.character(dnam_cov$hospital_delivery)
dnam_cov$hospital_delivery[dnam_cov$hospital_delivery == "HSPau"] <- 0
dnam_cov$hospital_delivery[dnam_cov$hospital_delivery == "HSjD"] <- 1
dnam_cov$hospital_delivery[dnam_cov$hospital_delivery == "Home"] <- 2
dnam_cov$hospital_delivery[dnam_cov$hospital_delivery == "Maternitat"] <- 2
dnam_cov$hospital_delivery[dnam_cov$hospital_delivery == "Other"] <- 2
dnam_cov$hospital_delivery <- as.numeric(dnam_cov$hospital_delivery)

# Recode covid conf "confined" = 0, "non_confined_pre" =1,  "non_confined_post = 2
dnam_cov$covid_confinement_m_3cat[dnam_cov$covid_confinement_m_3cat == "confined"] <- 0
dnam_cov$covid_confinement_m_3cat[dnam_cov$covid_confinement_m_3cat == "non_confined_pre"] <- 1
dnam_cov$covid_confinement_m_3cat[dnam_cov$covid_confinement_m_3cat == "non_confined_post" ] <- 2
dnam_cov$covid_confinement_m_3cat <- as.numeric(dnam_cov$covid_confinement_m_3cat)

# Recode  ethnicity : eur =1, eur_lat_amr, lat_amt, other = 2
dnam_cov$ethnicity_c_4cat[dnam_cov$ethnicity_c_4cat == "eur"] <- 1
dnam_cov$ethnicity_c_4cat[dnam_cov$ethnicity_c_4cat == "eur_lat_amr"] <- 2
dnam_cov$ethnicity_c_4cat[dnam_cov$ethnicity_c_4cat == "lat_amr"] <- 2
dnam_cov$ethnicity_c_4cat[dnam_cov$ethnicity_c_4cat == "other"] <- 2
dnam_cov$ethnicity_c_4cat <- as.numeric(dnam_cov$ethnicity_c_4cat)

#==============================================================================#----
# Filter & add FID_IID                                                         #----
#==============================================================================#----
# Filter paired mothers (N=427)
dict_mp <- readRDS("db/mp/id_dict_pladnam_gwas_mp.rds")
dnam_cov_mp <- dnam_cov[dnam_cov$Basename %in% dict_mp$Basename,]
dnam_cov_mp$FID_IID <- dict_mp$FID_IID[match(dnam_cov_mp$Basename, dict_mp$Basename)]
saveRDS(dnam_cov_mp, "db/mp/pheno_mp.rds")

# Filter paired children (N=427)
dict_cp <- readRDS("db/cp/id_dict_pladnam_gwas_cp.rds")
dnam_cov_cp <- dnam_cov[dnam_cov$Basename %in% dict_cp$Basename,]
dnam_cov_cp$FID_IID <- dict_cp$FID_IID[match(dnam_cov_cp$Basename, dict_cp$Basename)]
saveRDS(dnam_cov_cp, "db/cp/pheno_cp.rds")

# Filter all mothers (N=527)
dict_m  <- readRDS("db/m/id_dict_pladnam_gwas_m.rds")
dnam_cov_m <- dnam_cov[dnam_cov$Basename %in% dict_m$Basename,]
dnam_cov_m$FID_IID <- dict_m$FID_IID[match(dnam_cov_m$Basename, dict_m$Basename)]
saveRDS(dnam_cov_m, "db/m/pheno_m.rds")

# Filter all children (N=463)
dict_c  <- readRDS("db/c/id_dict_pladnam_gwas_c.rds")
dnam_cov_c <- dnam_cov[dnam_cov$Basename %in% dict_c$Basename,]
dnam_cov_c$FID_IID <- dict_c$FID_IID[match(dnam_cov_c$Basename, dict_c$Basename)]
saveRDS(dnam_cov_c, "db/c/pheno_c.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
