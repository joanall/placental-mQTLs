#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Descriptive table (Table 1) of the study population, for two
# datasets:
#   - All mothers (N = 527): genotyped mothers whose child has placental DNAm
#     (paired mother-child pairs + mothers whose child is not genotyped)
#   - Paired mother-child pairs (N = 427)
# Variables: maternal (hospital, ethnicity, genetic ancestry, age, education),
# child (sex, ethnicity, genetic ancestry, birth weight, gestational age),
# pregnancy (preterm birth, gestational diabetes, gestational hypertension,
# preeclampsia) and placental cell type proportions.
# Categorical variables: n (%); continuous: mean (SD); cell type proportions:
# median [IQR].


# [INPUT]:
# - Covariate datasets: db/m/pheno_m.rds (N = 527), db/mp/pheno_mp.rds (N = 427)
#
# [OUTPUT]:
# - results/1_Descr_Input_Data/table1_m.xlsx --> all mothers (N = 527)
# - results/1_Descr_Input_Data/table1_mpcp.xlsx --> paired mother-child pairs (N = 427)



#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(tableone)
library(writexl)

dir.create("results/1_Descr_Input_Data", recursive = TRUE, showWarnings = FALSE)

# Variables in Table 1
vars <- c("hospital_delivery", "ethnicity_m_3cat", "gwas_anc_3c_m",     # mother-related
          "age_12w_m", "educ_level_m_3cat",
          "sex_0y_c", "ethnicity_c_4cat", "gwas_anc_3c_c",               # child-related
          "weight_0y_c", "gestage_0y_c_weeks",
          "prematurity_c_2cat", "C_DG", "hdp_denovo_m", "pe_total_m",    # pregnancy-related
          "Trophoblasts", "Stromal", "Hofbauer",                         # cell types
          "Endothelial", "nRBC", "Syncytiotrophoblast")

# Categorical variables: n (%)
factor_vars <- c("hospital_delivery", "ethnicity_m_3cat", "gwas_anc_3c_m",
                 "educ_level_m_3cat", "sex_0y_c", "ethnicity_c_4cat", "gwas_anc_3c_c",
                 "prematurity_c_2cat", "C_DG", "hdp_denovo_m", "pe_total_m")

# Skewed continuous variables: median [IQR]
nonnormal_vars <- c("Trophoblasts", "Stromal", "Hofbauer",
                    "Endothelial", "nRBC", "Syncytiotrophoblast")

# Restore labels of variables recoded as numbers in the covariate script
add_labels <- function(df) {
  df$sex_0y_c          <- factor(df$sex_0y_c, levels = c(0, 1), labels = c("Girl", "Boy"))
  df$hospital_delivery <- factor(df$hospital_delivery, levels = c(0, 1, 2),
                                 labels = c("HSPau", "HSjD", "Other"))
  df$ethnicity_c_4cat  <- factor(df$ethnicity_c_4cat, levels = c(0, 1, 2, 3),
                                 labels = c("eur", "eur_lat_amr", "lat_amr", "other"))
  df
}

#==============================================================================#----
# All Mothers (N=527)                                                          #----
#==============================================================================#----
pheno_m <- add_labels(readRDS("db/m/pheno_m.rds"))
stopifnot(nrow(pheno_m) == 527)

t1_m  <- CreateTableOne(vars = vars, factorVars = factor_vars, data = pheno_m)
tab_m <- print(t1_m, nonnormal = nonnormal_vars, showAllLevels = TRUE,
               printToggle = FALSE, noSpaces = TRUE)

write_xlsx(data.frame(Variable = rownames(tab_m), tab_m, check.names = FALSE),
           "results/1_Descr_Input_Data/table1_m.xlsx")

#==============================================================================#----
# Paired Mother-Child Pairs (N=427)                                            #----
#==============================================================================#----
pheno_mp <- add_labels(readRDS("db/mp/pheno_mp.rds"))
stopifnot(nrow(pheno_mp) == 427)

t1_mp  <- CreateTableOne(vars = vars, factorVars = factor_vars, data = pheno_mp)
tab_mp <- print(t1_mp, nonnormal = nonnormal_vars, showAllLevels = TRUE,
                printToggle = FALSE, noSpaces = TRUE)

write_xlsx(data.frame(Variable = rownames(tab_mp), tab_mp, check.names = FALSE),
           "results/1_Descr_Input_Data/table1_mpcp.xlsx")

 

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----





  