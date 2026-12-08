#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted from: Abril Garrido, Chat GPT
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#
# [DESCRIPTION]: For each meta-analysis (mp, cp, m), box plots of the absolute
# effect size (|coef|) per mQTL type (cis_long, trans_s, trans_d), for all,
# suggestive (P <= 5e-8) and Bonferroni (P <= 1.2e-14) mQTLs. The number of
# mQTLs of each type is shown under its box.
# Colours: mothers (mp, m) col_mqtl_type_mp, children (cp) col_mqtl_type_cp.
#
# [INPUT]: characterised mQTLs per meta-analysis:
#   results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{mp,cp,m}.rds
#
# [OUTPUT]: in results/6_Charact_meta_mQTLs/4_effect_by_mqtl_type/:
# - effect_by_type_{all,sugg,bn}_{mp,cp,m}.png : one box plot per P-value set
# - effect_by_type_{mp,cp,m}.pdf               : all plots of the subset
#
# [TEXT FOR MANUSCRIPT]
# Figure. Distribution of mQTL effect sizes across mQTL types.
# Box plots of the absolute effect sizes (coefficients) for the three mQTL
# types (cis_long, trans_s and trans_d), for (A) suggestive and (B) Bonferroni
# mQTLs. Each box shows the median (line within the box) and the interquartile
# range (IQR, box limits); whiskers extend up to 1.5 times the IQR.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

dir_out <- "results/6_Charact_meta_mQTLs/4_effect_by_mqtl_type"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")

# 2. Box plots of |coef| per mQTL type, for all, suggestive and Bonferroni mQTLs
eff_all_mp  <- plot_effect_by_type(mqtl_mp, "Effect size by mQTL type, mp, all", col_mqtl_type_mp)
eff_sugg_mp <- plot_effect_by_type(mqtl_mp[mqtl_mp$pval_sug, ],
                                   "Effect size by mQTL type, mp, suggestive", col_mqtl_type_mp)
eff_bn_mp   <- plot_effect_by_type(mqtl_mp[mqtl_mp$pval_bn, ],
                                   "Effect size by mQTL type, mp, Bonferroni", col_mqtl_type_mp)

# 3. Save
save_plot(eff_all_mp,  file.path(dir_out, "effect_by_type_all_mp.png"),  width = 6, height = 4.5)
save_plot(eff_sugg_mp, file.path(dir_out, "effect_by_type_sugg_mp.png"), width = 6, height = 4.5)
save_plot(eff_bn_mp,   file.path(dir_out, "effect_by_type_bn_mp.png"),   width = 6, height = 4.5)

pdf(file.path(dir_out, "effect_by_type_mp.pdf"), width = 6, height = 4.5)
print(eff_all_mp); print(eff_sugg_mp); print(eff_bn_mp)
dev.off()

#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data
mqtl_cp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")

# 2. Box plots of |coef| per mQTL type, for all, suggestive and Bonferroni mQTLs
eff_all_cp  <- plot_effect_by_type(mqtl_cp, "Effect size by mQTL type, cp, all", col_mqtl_type_cp)
eff_sugg_cp <- plot_effect_by_type(mqtl_cp[mqtl_cp$pval_sug, ],
                                   "Effect size by mQTL type, cp, suggestive", col_mqtl_type_cp)
eff_bn_cp   <- plot_effect_by_type(mqtl_cp[mqtl_cp$pval_bn, ],
                                   "Effect size by mQTL type, cp, Bonferroni", col_mqtl_type_cp)

# 3. Save
save_plot(eff_all_cp,  file.path(dir_out, "effect_by_type_all_cp.png"),  width = 6, height = 4.5)
save_plot(eff_sugg_cp, file.path(dir_out, "effect_by_type_sugg_cp.png"), width = 6, height = 4.5)
save_plot(eff_bn_cp,   file.path(dir_out, "effect_by_type_bn_cp.png"),   width = 6, height = 4.5)

pdf(file.path(dir_out, "effect_by_type_cp.pdf"), width = 6, height = 4.5)
print(eff_all_cp); print(eff_sugg_cp); print(eff_bn_cp)
dev.off()

#==============================================================================#----
# All mothers (m)                                                              #----
#==============================================================================#----
# 1. Load data
mqtl_m <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_m.rds")

# 2. Box plots of |coef| per mQTL type, for all, suggestive and Bonferroni mQTLs (mothers' palette)
eff_all_m  <- plot_effect_by_type(mqtl_m, "Effect size by mQTL type, m, all", col_mqtl_type_mp)
eff_sugg_m <- plot_effect_by_type(mqtl_m[mqtl_m$pval_sug, ],
                                  "Effect size by mQTL type, m, suggestive", col_mqtl_type_mp)
eff_bn_m   <- plot_effect_by_type(mqtl_m[mqtl_m$pval_bn, ],
                                  "Effect size by mQTL type, m, Bonferroni", col_mqtl_type_mp)

# 3. Save
save_plot(eff_all_m,  file.path(dir_out, "effect_by_type_all_m.png"),  width = 6, height = 4.5)
save_plot(eff_sugg_m, file.path(dir_out, "effect_by_type_sugg_m.png"), width = 6, height = 4.5)
save_plot(eff_bn_m,   file.path(dir_out, "effect_by_type_bn_m.png"),   width = 6, height = 4.5)

pdf(file.path(dir_out, "effect_by_type_m.pdf"), width = 6, height = 4.5)
print(eff_all_m); print(eff_sugg_m); print(eff_bn_m)
dev.off()

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----