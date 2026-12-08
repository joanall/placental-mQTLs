# ==============================================================================
# Script: 6_mqtl_venn_diagram.R
# Project: PACE - mQTLs Meta-analysis
# Description: Generates Venn diagrams to evaluate mQTL overlap across sub-cohorts
#              (Mothers All, Mothers Paired, Children Paired) for Suggestive and
#              Bonferroni significance thresholds.
#
# INPUTS:
#   - results/mqtl/mqtl_m/mqtl_m_sug.rds  / mqtl_m_bn.rds
#   - results/mqtl/mqtl_mp/mqtl_mp_sug.rds / mqtl_mp_bn.rds
#   - results/mqtl/mqtl_cp/mqtl_cp_sug.rds / mqtl_cp_bn.rds
#
# OUTPUTS:
#   - results/mqtl/Venn_Diagram_Suggestive_Subset.png
#   - results/mqtl/Venn_Diagram_Bonferroni_Subset.png
#   - results/mqtl/Venn_Diagram_Bn&Sug_Subset.png
# ==============================================================================

# 1. Setup and Libraries
# ------------------------------------------------------------------------------
library(ggVennDiagram)
library(ggplot2)
install.packages('venn')
library(venn)
library(venn)


# 2. Venn Diagrams: Suggestive Subsets (p < 5e-08)
# ------------------------------------------------------------------------------
# Load suggestive datasets
mqtl_mp_sug<-readRDS('results/mqtl/mqtl_mp/mqtl_mp_sug.rds')
mqtl_cp_sug<-readRDS('results/mqtl/mqtl_cp/mqtl_cp_sug.rds')
mqtl_m_sug<-readRDS('results/mqtl/mqtl_m/mqtl_m_sug.rds')

# Extract unique mQTL IDs for each group
list_mqtls_sug <- list(
  Mothers_All_Sug = unique(mqtl_m_sug$mqtl),
  Mothers_Paired_Sug = unique(mqtl_mp_sug$mqtl),
  Children_Paired_Sug = unique(mqtl_cp_sug$mqtl)
)

# Generate Suggestive Venn Diagram
venn_sug <- ggVennDiagram(list_mqtls_sug, label_alpha = 0) +
  scale_fill_distiller(palette = "Blues", direction = 1) +
  labs(
    title = "mQTL overlap Suggestive Subset (p < 5E-08)",
    subtitle = "Compare: All Mother, Mother Paired & Child "
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, color = "black"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

print(venn_sug)

#Save plot
ggsave(
  filename = "results/mqtl/Venn_Diagram_Suggestive_Subset.png", 
  plot = venn_sug, 
  width = 8, 
  height = 6, 
  dpi = 300
)

# 3. Venn Diagrams: Bonferroni Subsets (p < 1.2e-14)
# ------------------------------------------------------------------------------
# Load Bonferroni datasets
mqtl_mp_bn<-readRDS('results/mqtl/mqtl_mp/mqtl_mp_bn.rds')
mqtl_cp_bn<-readRDS('results/mqtl/mqtl_cp/mqtl_cp_bn.rds')
mqtl_m_bn<-readRDS('results/mqtl/mqtl_m/mqtl_m_bn.rds')

# Extract unique mQTL IDs for each group
list_mqtls_bn <- list(
  Mothers_All_Bn = unique(mqtl_m_bn$mqtl),
  Mothers_Paired_Bn = unique(mqtl_mp_bn$mqtl),
  Children_Paired_Bn = unique(mqtl_cp_bn$mqtl)
)

# Generate Bonferroni Venn Diagram
venn_bn <- ggVennDiagram(list_mqtls_bn, label_alpha = 0) +
  scale_fill_distiller(palette = "Blues", direction = 1) +
  labs(
    title = "mQTL overlap Bonferroni Subset (p < 1.2-14)",
    subtitle = "Compare: All Mother, Mother Paired & Child "
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, color = "black"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

print(venn_bn)

# Save plot
ggsave(
  filename = "results/mqtl/Venn_Diagram_Bonferroni_Subset.png", 
  plot = venn_bn, 
  width = 8, 
  height = 6, 
  dpi = 300
)

# 4. Combined 6-Way Venn Diagram (Suggestive & Bonferroni)
# ------------------------------------------------------------------------------
# Construct list for all 6 subsets
list_6_sets <- list(
  M_Sug  = unique(mqtl_m_sug$mqtl),
  M_Bn   = unique(mqtl_m_bn$mqtl),
  MP_Sug = unique(mqtl_mp_sug$mqtl),
  MP_Bn  = unique(mqtl_mp_bn$mqtl),
  CP_Sug = unique(mqtl_cp_sug$mqtl),
  CP_Bn  = unique(mqtl_cp_bn$mqtl)
)


# Open graphics device
png(
  filename = "results/mqtl/Venn_Diagram_Bn&Sug_Subset.png", 
  width = 2600, 
  height = 2600, 
  res = 300, 
  bg = "white"
)

# Plot 6-set Venn
venn(
  x = list_6_sets,
  zcolor = "style", 
  box = FALSE,      
  cexil = 0.8,      
  cexsn = 1.1       
)
# Close device
dev.off()
