#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Explores which biological and technical variables the genetic
# principal components (gPC1-5) capture, in each subset. Each gPC is tested
# against each variable with a linear regression (ANOVA for categorical
# variables); P-values are FDR-adjusted across all tests of the subset. The
# variance explained by each gPC is computed from the eigenvalues (relative to
# the 20 computed PCs) and shown in the gPC labels of the heatmap.

# [INPUT]:
# - Pheno data : Rows PArticipants, Columns variales
#   db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.rds
# - Eigenval file object, where variance og comptue gPCs are stored 
#   "db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp_pca.eigenval"

# [OUTPUT]: For each subset, in results/1_Descr_Input_Data/{mp,cp,m,c}/:
# - gPCs_assoc_table_{mp,cp,m,c}.csv --> gPC-covariate associations (P, adjusted R², FDR)
# - gPCs_explvar_table_{mp,cp,m,c}.csv --> variance explained by each of the 20 gPCs
# - gPCs_assoc_heatmap_{mp,cp,m,c}.png --> heatmap of the associations

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")
library(patchwork)

# Define number of gPCs to test association with
gpcs <- c('gPC1', 'gPC2', 'gPC3', 'gPC4', 'gPC5')

# Define variables to test association with 
covars_to_check <- c("sex_0y_c", "hospital_delivery", "Meanlog2oddsContamination",
                     "covid_confinement_m_3cat", "gestage_0y_c_weeks",
                     "ethnicity_c_4cat", "array.pos", "Array", "quality_260_280")

#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----
# 1. Load data 
pheno_mp <- readRDS("db/mp/pheno_mp.rds") 
eigs_mp <- "db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp_pca.eigenval"
dir.create("results/1_Descr_Input_Data/mp", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_mp <- test_association(components = gpcs,
                             covariates = covars_to_check,
                             data = pheno_mp)
assoc_mp$FDR <- p.adjust(assoc_mp$P.Value, method = "fdr")
assoc_mp$sig <- assoc_mp$FDR < 0.05

# 3. Save associations into csv table 
write.table(assoc_mp, "results/1_Descr_Input_Data/mp/gPCs_assoc_table_mp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each gPC (relative to the 20 computed PCs)
eigenval_mp <- scan(eigs_mp)
gpc_variance_mp <- data.frame(
  PC = paste0("gPC", seq_along(eigenval_mp)),
  Eigenvalue = eigenval_mp,
  PropVar = eigenval_mp / sum(eigenval_mp),
  CumPropVar = cumsum(eigenval_mp) / sum(eigenval_mp)
)

# 5. Save variance table
write.table(gpc_variance_mp, "results/1_Descr_Input_Data/mp/gPCs_explvar_table_mp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6 . Prepare data heatmap: -log10(P), FDR stars, label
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
# Heatmap of gPC-covariate associations: gPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_mp <- plot_heatmap(heat_mp, "gPC–covariate associations, paired mothers", y_lab = "gPC")
save_plot(heatmap_mp, "results/1_Descr_Input_Data/mp/gPCs_assoc_heatmap_mp.png",
          width = 10, height = 5)

#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----
# 1. Load data
pheno_cp <- readRDS("db/cp/pheno_cp.rds")
eigs_cp <- "db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp_pca.eigenval"
dir.create("results/1_Descr_Input_Data/cp", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_cp <- test_association(components = gpcs,
                             covariates = covars_to_check,
                             data = pheno_cp)
assoc_cp$FDR <- p.adjust(assoc_cp$P.Value, method = "fdr")
assoc_cp$sig <- assoc_cp$FDR < 0.05

# 3. Save associations into csv table
write.table(assoc_cp, "results/1_Descr_Input_Data/cp/gPCs_assoc_table_cp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each gPC (relative to the 20 computed PCs)
eigenval_cp <- scan(eigs_cp)
gpc_variance_cp <- data.frame(
  PC = paste0("gPC", seq_along(eigenval_cp)),
  Eigenvalue = eigenval_cp,
  PropVar = eigenval_cp / sum(eigenval_cp),
  CumPropVar = cumsum(eigenval_cp) / sum(eigenval_cp)
)

# 5. Save variance table
write.table(gpc_variance_cp, "results/1_Descr_Input_Data/cp/gPCs_explvar_table_cp.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6. Prepare data heatmap: -log10(P), FDR stars, label
heat_cp <- assoc_cp
heat_cp$negLog10P <- -log10(heat_cp$P.Value)
heat_cp$Stars <- sapply(heat_cp$FDR, get_stars)
heat_cp$Label <- paste0("R²=", sprintf("%.2f", heat_cp$Radj2),
                        "\nP=", format(heat_cp$P.Value, scientific = TRUE, digits = 2),
                        "\n", heat_cp$Stars)

pct_cp <- round(100 * gpc_variance_cp$PropVar[1:5], 1)
heat_cp$Component <- factor(heat_cp$Component, levels = gpcs,
                            labels = paste0(gpcs, " (", pct_cp, "%)"))

# 7. Plot and save
# Heatmap of gPC-covariate associations: gPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_cp <- plot_heatmap(heat_cp, "gPC–covariate associations, paired children", y_lab = "gPC")
save_plot(heatmap_cp, "results/1_Descr_Input_Data/cp/gPCs_assoc_heatmap_cp.png",
          width = 10, height = 5)

#==============================================================================#----
# All Mothers (N=527)                                                          #----
#==============================================================================#----
# 1. Load data
pheno_m <- readRDS("db/m/pheno_m.rds")
eigs_m <- "db/m/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_m_pca.eigenval"
dir.create("results/1_Descr_Input_Data/m", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_m <- test_association(components = gpcs,
                            covariates = covars_to_check,
                            data = pheno_m)
assoc_m$FDR <- p.adjust(assoc_m$P.Value, method = "fdr")
assoc_m$sig <- assoc_m$FDR < 0.05

# 3. Save associations into csv table
write.table(assoc_m, "results/1_Descr_Input_Data/m/gPCs_assoc_table_m.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each gPC (relative to the 20 computed PCs)
eigenval_m <- scan(eigs_m)
gpc_variance_m <- data.frame(
  PC = paste0("gPC", seq_along(eigenval_m)),
  Eigenvalue = eigenval_m,
  PropVar = eigenval_m / sum(eigenval_m),
  CumPropVar = cumsum(eigenval_m) / sum(eigenval_m)
)

# 5. Save variance table
write.table(gpc_variance_m, "results/1_Descr_Input_Data/m/gPCs_explvar_table_m.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6. Prepare data heatmap: -log10(P), FDR stars, label
heat_m <- assoc_m
heat_m$negLog10P <- -log10(heat_m$P.Value)
heat_m$Stars <- sapply(heat_m$FDR, get_stars)
heat_m$Label <- paste0("R²=", sprintf("%.2f", heat_m$Radj2),
                           "\nP=", format(heat_m$P.Value, scientific = TRUE, digits = 2),
                           "\n", heat_m$Stars)

pct_m <- round(100 * gpc_variance_m$PropVar[1:5], 1)
heat_m$Component <- factor(heat_m$Component, levels = gpcs,
                           labels = paste0(gpcs, " (", pct_m, "%)"))

# 7. Plot and save
# Heatmap of gPC-covariate associations: gPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_m <- plot_heatmap(heat_m, "gPC–covariate associations, all mothers", y_lab = "gPC")
save_plot(heatmap_m, "results/1_Descr_Input_Data/m/gPCs_assoc_heatmap_m.png",
          width = 10, height = 5)

#==============================================================================#----
# All Children (N=463)                                                         #----
#==============================================================================#----
# 1. Load data
pheno_c <- readRDS("db/c/pheno_c.rds")
eigs_c <- "db/c/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_c_pca.eigenval"
dir.create("results/1_Descr_Input_Data/c", recursive = TRUE, showWarnings = FALSE)

# 2. Compute associations
assoc_c <- test_association(components = gpcs,
                            covariates = covars_to_check,
                            data = pheno_c)
assoc_c$FDR <- p.adjust(assoc_c$P.Value, method = "fdr")
assoc_c$sig <- assoc_c$FDR < 0.05

# 3. Save associations into csv table
write.table(assoc_c, "results/1_Descr_Input_Data/c/gPCs_assoc_table_c.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 4. Variance explained by each gPC (relative to the 20 computed PCs)
eigenval_c <- scan(eigs_c)
gpc_variance_c <- data.frame(
  PC = paste0("gPC", seq_along(eigenval_c)),
  Eigenvalue = eigenval_c,
  PropVar = eigenval_c / sum(eigenval_c),
  CumPropVar = cumsum(eigenval_c) / sum(eigenval_c)
)

# 5. Save variance table
write.table(gpc_variance_c, "results/1_Descr_Input_Data/c/gPCs_explvar_table_c.csv",
            sep = ";", dec = ",", row.names = FALSE)

# 6. Prepare data heatmap: -log10(P), FDR stars, label
heat_c <- assoc_c
heat_c$negLog10P <- -log10(heat_c$P.Value)
heat_c$Stars <- sapply(heat_c$FDR, get_stars)
heat_c$Label <- paste0("R²=", sprintf("%.2f", heat_c$Radj2),
                       "\nP=", format(heat_c$P.Value, scientific = TRUE, digits = 2),
                       "\n", heat_c$Stars)

pct_c <- round(100 * gpc_variance_c$PropVar[1:5], 1)
heat_c$Component <- factor(heat_c$Component, levels = gpcs,
                           labels = paste0(gpcs, " (", pct_c, "%)"))

# 7. Plot and save
# Heatmap of gPC-covariate associations: gPC1-5 on the y-axis (with % variance
# explained), covariates on the x-axis. Tile colour = -log10(P); text in each
# tile = adjusted R², P-value and FDR significance stars.
heatmap_c <- plot_heatmap(heat_c, "gPC–covariate associations, all children", y_lab = "gPC")
save_plot(heatmap_c, "results/1_Descr_Input_Data/c/gPCs_assoc_heatmap_c.png",
          width = 10, height = 5)



#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----



