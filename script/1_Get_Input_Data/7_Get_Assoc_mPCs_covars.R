#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Explores which biological and technical variables the methylation
# principal components (mPC1-5) capture, in each subset. Each mPC is tested
# against each variable with a linear regression (ANOVA for categorical
# variables); P-values are FDR-adjusted across all tests of the subset.

# Little or no association is expected with:
#   - sex, the 6 cell type proportions and gPC1-5, since the mPCs were computed
#     from DNAm residualized on these variables;
#   - array  since DNAm was corrected for array with ComBat during QC.
# The remaining variables were not removed and may be captured by the mPCs:
# technical ones (position on the array, contamination, RNA quality) and
# biological or pregnancy-related ones (gestational age, COVID period,
# hospital, ethnicity). Capturing this non-genetic variation is the role of the
# mPCs as covariates in the mQTL models.

# The variance explained by each mPC is computed from the mPC scores: with
# scale. = TRUE in the PCA, each of the 20,000 CpGs has variance 1, so the total
# variance is 20,000 and the proportion explained by an mPC is var(mPC) / 20,000.
#
# [INPUT]:
# - Covariate datasets with mPC1-5 (rows = participants, columns = variables):
#   db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.rds
#
# [OUTPUT]: For each subset, in results/1_Descr_Input_Data/{mp,cp,m,c}/:
# - mPCs_assoc_table_{mp,cp,m,c}.csv   : mPC-covariate associations (P, adjusted R², FDR)
# - mPCs_explvar_table_{mp,cp,m,c}.csv : variance explained by mPC1-5
# - mPCs_assoc_heatmap_{mp,cp,m,c}.png : heatmap of the associations

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

source("script/00_template_plot.R")
source("script/00_functions.R")

mpcs <- c('mPC1', 'mPC2', 'mPC3', 'mPC4', 'mPC5')

covars_to_check <- c("sex_0y_c", "hospital_delivery", "Meanlog2oddsContamination",
                     "covid_confinement_m_3cat", "gestage_0y_c_weeks",
                     "ethnicity_c_4cat", "array.pos", "Array", "quality_260_280")

n_cpgs_pca <- 20000   # CpGs used in the mPC PCA (total variance with scale. = TRUE)

#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----
# 1. Load data 
pheno_mp <- readRDS("db/mp/pheno_mp.rds") 
dir.create("results/1_Descr_Input_Data/mp", recursive = TRUE, showWarnings = FALSE)


# 2. Compute associations
assoc_mp <- test_association(components = mpcs,
                             covariates = covars_to_check,
                             data = pheno_mp)
assoc_mp$FDR <- p.adjust(assoc_mp$P.Value, method = "fdr")
assoc_mp$sig <- assoc_mp$FDR < 0.05

# 3. Save associations into csv table 
write.table(assoc_mp, "results/1_Descr_Input_Data/mp/mPCs_assoc_table_mp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each mPC (var of scores / 20,000 scaled CpGs)
eigen_mp <- sapply(pheno_mp[, mpcs], var)
mpc_variance_mp <- data.frame(
  PC = mpcs,
  Eigenvalue = eigen_mp,
  PropVar = eigen_mp / n_cpgs_pca,
  CumPropVar = cumsum(eigen_mp) / n_cpgs_pca
)

# 5. Save variance table
write.table(mpc_variance_mp, "results/1_Descr_Input_Data/mp/mPCs_explvar_table_mp.csv",
            sep = ";", dec = ",", row.names = FALSE)


# 6. Prepare data heatmap: -log10(P), FDR stars, label, mPC names with % variance
heat_mp <- assoc_mp
heat_mp$negLog10P <- -log10(heat_mp$P.Value)
heat_mp$Stars <- sapply(heat_mp$FDR, get_stars)
heat_mp$Label <- paste0("R²=", sprintf("%.2f", heat_mp$Radj2),
                        "\nP=", format(heat_mp$P.Value, scientific = TRUE, digits = 2),
                        "\n", heat_mp$Stars)

pct_mp <- round(100 * gpc_variance_mp$PropVar[1:5], 1)
heat_mp$Component <- factor(heat_mp$Component, levels = gpcs,
                            labels = paste0(gpcs, " (", pct_mp, "%)"))

# 7. Plot and save
# Heatmap of mPC-covariate associations: mPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_mp <- plot_heatmap(heat_mp, "mPC–covariate associations, paired mothers", y_lab = "mPC")
save_plot(heatmap_mp, "results/1_Descr_Input_Data/mp/mPCs_assoc_heatmap_mp.png",
          width = 10, height = 5)
#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----
# 1. Load data
pheno_cp <- readRDS("db/cp/pheno_cp.rds")
dir.create("results/1_Descr_Input_Data/cp", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_cp <- test_association(components = mpcs,
                             covariates = covars_to_check,
                             data       = pheno_cp)
assoc_cp$FDR <- p.adjust(assoc_cp$P.Value, method = "fdr")
assoc_cp$sig <- assoc_cp$FDR < 0.05

# 3. Save associations table
write.table(assoc_cp, "results/1_Descr_Input_Data/cp/mPCs_assoc_table_cp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each mPC (var of scores / 20,000 scaled CpGs)
eigen_cp <- sapply(pheno_cp[, mpcs], var)
mpc_variance_cp <- data.frame(
  PC         = mpcs,
  Eigenvalue = eigen_cp,
  PropVar    = eigen_cp / n_cpgs_pca,
  CumPropVar = cumsum(eigen_cp) / n_cpgs_pca
)

# 5. Save variance table
write.table(mpc_variance_cp, "results/1_Descr_Input_Data/cp/mPCs_explvar_table_cp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6. Prepare data heatmap: -log10(P), FDR stars, label, mPC names with % variance
heat_cp <- assoc_cp
heat_cp$negLog10P <- -log10(heat_cp$P.Value)
heat_cp$Stars     <- sapply(heat_cp$FDR, get_stars)
heat_cp$Label     <- paste0("R²=", sprintf("%.2f", heat_cp$Radj2),
                            "\nP=", format(heat_cp$P.Value, scientific = TRUE, digits = 2),
                            "\n", heat_cp$Stars)

pct_cp <- round(100 * mpc_variance_cp$PropVar, 1)
heat_cp$Component <- factor(heat_cp$Component, levels = mpcs,
                            labels = paste0(mpcs, " (", pct_cp, "%)"))

# 7. Plot and save
# Heatmap of mPC-covariate associations: mPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_cp <- plot_heatmap(heat_cp, "mPC–covariate associations, paired children", y_lab = "mPC")
save_plot(heatmap_cp, "results/1_Descr_Input_Data/cp/mPCs_assoc_heatmap_cp.png",
          width = 10, height = 5)

#==============================================================================#----
# All Mothers (N=527)                                                          #----
#==============================================================================#----
# 1. Load data
pheno_m <- readRDS("db/m/pheno_m.rds")
dir.create("results/1_Descr_Input_Data/m", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_m <- test_association(components = mpcs,
                            covariates = covars_to_check,
                            data       = pheno_m)
assoc_m$FDR <- p.adjust(assoc_m$P.Value, method = "fdr")
assoc_m$sig <- assoc_m$FDR < 0.05

# 3. Save associations table
write.table(assoc_m, "results/1_Descr_Input_Data/m/mPCs_assoc_table_m.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each mPC (var of scores / 20,000 scaled CpGs)
eigen_m <- sapply(pheno_m[, mpcs], var)
mpc_variance_m <- data.frame(
  PC         = mpcs,
  Eigenvalue = eigen_m,
  PropVar    = eigen_m / n_cpgs_pca,
  CumPropVar = cumsum(eigen_m) / n_cpgs_pca
)

# 5. Save variance table
write.table(mpc_variance_m, "results/1_Descr_Input_Data/m/mPCs_explvar_table_m.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6. Prepare data heatmap: -log10(P), FDR stars, label, mPC names with % variance
heat_m <- assoc_m
heat_m$negLog10P <- -log10(heat_m$P.Value)
heat_m$Stars     <- sapply(heat_m$FDR, get_stars)
heat_m$Label     <- paste0("R²=", sprintf("%.2f", heat_m$Radj2),
                           "\nP=", format(heat_m$P.Value, scientific = TRUE, digits = 2),
                           "\n", heat_m$Stars)

pct_m <- round(100 * mpc_variance_m$PropVar, 1)
heat_m$Component <- factor(heat_m$Component, levels = mpcs,
                           labels = paste0(mpcs, " (", pct_m, "%)"))

# 7. Plot and save
# Heatmap of mPC-covariate associations: mPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_m <- plot_heatmap(heat_m, "mPC–covariate associations, all mothers", y_lab = "mPC")
save_plot(heatmap_m, "results/1_Descr_Input_Data/m/mPCs_assoc_heatmap_m.png",
          width = 10, height = 5)

#==============================================================================#----
# All Children (N=463)                                                         #----
#==============================================================================#----
# 1. Load data
pheno_c <- readRDS("db/c/pheno_c.rds")
dir.create("results/1_Descr_Input_Data/c", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_c <- test_association(components = mpcs,
                            covariates = covars_to_check,
                            data       = pheno_c)
assoc_c$FDR <- p.adjust(assoc_c$P.Value, method = "fdr")
assoc_c$sig <- assoc_c$FDR < 0.05

# 3. Save associations table
write.table(assoc_c, "results/1_Descr_Input_Data/c/mPCs_assoc_table_c.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each mPC (var of scores / 20,000 scaled CpGs)
eigen_c <- sapply(pheno_c[, mpcs], var)
mpc_variance_c <- data.frame(
  PC         = mpcs,
  Eigenvalue = eigen_c,
  PropVar    = eigen_c / n_cpgs_pca,
  CumPropVar = cumsum(eigen_c) / n_cpgs_pca
)

# 5. Save variance table
write.table(mpc_variance_c, "results/1_Descr_Input_Data/c/mPCs_explvar_table_c.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6. Prepare data heatmap: -log10(P), FDR stars, label, mPC names with % variance
heat_c <- assoc_c
heat_c$negLog10P <- -log10(heat_c$P.Value)
heat_c$Stars     <- sapply(heat_c$FDR, get_stars)
heat_c$Label     <- paste0("R²=", sprintf("%.2f", heat_c$Radj2),
                           "\nP=", format(heat_c$P.Value, scientific = TRUE, digits = 2),
                           "\n", heat_c$Stars)

pct_c <- round(100 * mpc_variance_c$PropVar, 1)
heat_c$Component <- factor(heat_c$Component, levels = mpcs,
                           labels = paste0(mpcs, " (", pct_c, "%)"))

# 7. Plot and save
# Heatmap of mPC-covariate associations: mPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_c <- plot_heatmap(heat_c, "mPC–covariate associations, all children", y_lab = "mPC")
save_plot(heatmap_c, "results/1_Descr_Input_Data/c/mPCs_assoc_heatmap_c.png",
          width = 10, height = 5)

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----










