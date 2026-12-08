#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted from: Abril Garrido, Chat GPT 
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026
#==============================================================================#

# [DESCRIPTION]: For each meta-analysis (mp, cp, m), Manhattan plots of the
# mQTLs (-log10(P)), points coloured by mQTL type (cis_long, trans_s, trans_d),
# in two versions:
#   - by position: each SNP at its genomic position, chromosomes 1-22 laid end
#     to end with alternating background bands
#   - stacked: SNPs grouped by chromosome and spread horizontally
# Dashed lines mark the suggestive (P = 5e-8) and Bonferroni (P = 1.2e-14)
# thresholds. Plots for all, suggestive and Bonferroni mQTLs.

# Colours: mothers (mp, m) col_mqtl_type_mp, children (cp) col_mqtl_type_cp.
#
# [INPUT]: characterised mQTLs per meta-analysis:
#   results/6_Charact_Meta_mQTLs/{mp,cp,m}/mqtl_meta_charact_{mp,cp,m}.rds
#
# [OUTPUT]: in results/6_Charact_Meta_mqTLs/5_manhattan_by_mqtl_type/:
# - manhattan_pos_{all,sugg,bn}_{mp,cp,m}.png   : by position
# - manhattan_stack_{all,sugg,bn}_{mp,cp,m}.png : stacked per chromosome
# - manhattan_{mp,cp,m}.pdf                     : all plots of the subset


# [TEXT FOR MANUSCRIPT]
# Figure. Genomic distribution of mQTL SNPs by mQTL type.
# Manhattan plot of the -log10(P) of each mQTL at the genomic position of its
# SNP (chromosomes 1-22), coloured by mQTL type (cis_long, trans_s, trans_d).
# Dashed lines indicate the suggestive (P = 5e-8) and Bonferroni (P = 1.2e-14)
# significance thresholds.

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")
source("script/00_functions.R")

dir_out <- "results/6_Charact_Meta_mQTLs/5_manhattan_by_mqtl_type"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Paired mothers (mp)                                                          #----
#==============================================================================#----
# 1. Load data
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds")

# 2. Manhattan plots for all, suggestive and Bonferroni mQTLs
manh_pos_all_mp  <- plot_manhattan_by_type(mqtl_mp, "Manhattan plot, mp, all", col_mqtl_type_mp)
manh_pos_sugg_mp <- plot_manhattan_by_type(mqtl_mp[mqtl_mp$pval_sug, ],
                                       "Manhattan plot, mp, suggestive", col_mqtl_type_mp)
manh_pos_bn_mp   <- plot_manhattan_by_type(mqtl_mp[mqtl_mp$pval_bn, ],
                                       "Manhattan plot, mp, Bonferroni", col_mqtl_type_mp)

# 3. Manhattan plots stacked per chromosome, for all, suggestive and Bonferroni mQTLs
manh_stack_all_mp  <- plot_manhattan_stacked_by_type(mqtl_mp, "Manhattan plot, mp, all", col_mqtl_type_mp)
manh_stack_sugg_mp <- plot_manhattan_stacked_by_type(mqtl_mp[mqtl_mp$pval_sug, ],
                                                     "Manhattan plot, mp, suggestive", col_mqtl_type_mp)
manh_stack_bn_mp   <- plot_manhattan_stacked_by_type(mqtl_mp[mqtl_mp$pval_bn, ],
                                                     "Manhattan plot, mp, Bonferroni", col_mqtl_type_mp)

# 4. Save
save_plot(manh_pos_all_mp,    file.path(dir_out, "manhattan_pos_all_mp.png"),    width = 12, height = 5)
save_plot(manh_pos_sugg_mp,   file.path(dir_out, "manhattan_pos_sugg_mp.png"),   width = 12, height = 5)
save_plot(manh_pos_bn_mp,     file.path(dir_out, "manhattan_pos_bn_mp.png"),     width = 12, height = 5)
save_plot(manh_stack_all_mp,  file.path(dir_out, "manhattan_stack_all_mp.png"),  width = 12, height = 5)
save_plot(manh_stack_sugg_mp, file.path(dir_out, "manhattan_stack_sugg_mp.png"), width = 12, height = 5)
save_plot(manh_stack_bn_mp,   file.path(dir_out, "manhattan_stack_bn_mp.png"),   width = 12, height = 5)

pdf(file.path(dir_out, "manhattan_mp.pdf"), width = 12, height = 5)
print(manh_pos_all_mp); print(manh_pos_sugg_mp); print(manh_pos_bn_mp)
print(manh_stack_all_mp); print(manh_stack_sugg_mp); print(manh_stack_bn_mp)
dev.off()


#==============================================================================#----
# Paired children (cp)                                                         #----
#==============================================================================#----
# 1. Load data
mqtl_cp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_cp.rds")

# 2. Manhattan plots for all, suggestive and Bonferroni mQTLs
manh_pos_all_cp  <- plot_manhattan_by_type(mqtl_cp, "Manhattan plot, cp, all", col_mqtl_type_cp)
manh_pos_sugg_cp <- plot_manhattan_by_type(mqtl_cp[mqtl_cp$pval_sug, ],
                                       "Manhattan plot, cp, suggestive", col_mqtl_type_cp)
manh_pos_bn_cp   <- plot_manhattan_by_type(mqtl_cp[mqtl_cp$pval_bn, ],
                                       "Manhattan plot, cp, Bonferroni", col_mqtl_type_cp)

# 3. Manhattan plots stacked per chromosome, for all, suggestive and Bonferroni mQTLs
manh_stack_all_cp  <- plot_manhattan_stacked_by_type(mqtl_cp, "Manhattan plot, cp, all", col_mqtl_type_cp)
manh_stack_sugg_cp <- plot_manhattan_stacked_by_type(mqtl_cp[mqtl_cp$pval_sug, ],
                                                     "Manhattan plot, cp, suggestive", col_mqtl_type_cp)
manh_stack_bn_cp   <- plot_manhattan_stacked_by_type(mqtl_cp[mqtl_cp$pval_bn, ],
                                                     "Manhattan plot, cp, Bonferroni", col_mqtl_type_cp)

# 4. Save
save_plot(manh_pos_all_cp,    file.path(dir_out, "manhattan_pos_all_cp.png"),    width = 12, height = 5)
save_plot(manh_pos_sugg_cp,   file.path(dir_out, "manhattan_pos_sugg_cp.png"),   width = 12, height = 5)
save_plot(manh_pos_bn_cp,     file.path(dir_out, "manhattan_pos_bn_cp.png"),     width = 12, height = 5)
save_plot(manh_stack_all_cp,  file.path(dir_out, "manhattan_stack_all_cp.png"),  width = 12, height = 5)
save_plot(manh_stack_sugg_cp, file.path(dir_out, "manhattan_stack_sugg_cp.png"), width = 12, height = 5)
save_plot(manh_stack_bn_cp,   file.path(dir_out, "manhattan_stack_bn_cp.png"),   width = 12, height = 5)

pdf(file.path(dir_out, "manhattan_cp.pdf"), width = 12, height = 5)
print(manh_pos_all_cp); print(manh_pos_sugg_cp); print(manh_pos_bn_cp)
print(manh_stack_all_cp); print(manh_stack_sugg_cp); print(manh_stack_bn_cp)
dev.off()

#==============================================================================#----
# All mothers (m)                                                              #----
#==============================================================================#----
# 1. Load data
mqtl_m <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_m.rds")

# 2. Manhattan plots for all, suggestive and Bonferroni mQTLs (mothers' palette)
manh_pos_all_m  <- plot_manhattan_by_type(mqtl_m, "Manhattan plot, m, all", col_mqtl_type_mp)
manh_pos_sugg_m <- plot_manhattan_by_type(mqtl_m[mqtl_m$pval_sug, ],
                                      "Manhattan plot, m, suggestive", col_mqtl_type_mp)
manh_pos_bn_m   <- plot_manhattan_by_type(mqtl_m[mqtl_m$pval_bn, ],
                                      "Manhattan plot, m, Bonferroni", col_mqtl_type_mp)

# 3. Manhattan plots stacked per chromosome, for all, suggestive and Bonferroni mQTLs
manh_stack_all_m  <- plot_manhattan_stacked_by_type(mqtl_m, "Manhattan plot, m, all", col_mqtl_type_mp)
manh_stack_sugg_m <- plot_manhattan_stacked_by_type(mqtl_m[mqtl_m$pval_sug, ],
                                                     "Manhattan plot, m, suggestive", col_mqtl_type_mp)
manh_stack_bn_m   <- plot_manhattan_stacked_by_type(mqtl_m[mqtl_m$pval_bn, ],
                                                     "Manhattan plot, m, Bonferroni", col_mqtl_type_mp)

# 4. Save
save_plot(manh_pos_all_m,    file.path(dir_out, "manhattan_pos_all_m.png"),    width = 12, height = 5)
save_plot(manh_pos_sugg_m,   file.path(dir_out, "manhattan_pos_sugg_m.png"),   width = 12, height = 5)
save_plot(manh_pos_bn_m,     file.path(dir_out, "manhattan_pos_bn_m.png"),     width = 12, height = 5)
save_plot(manh_stack_all_m,  file.path(dir_out, "manhattan_stack_all_m.png"),  width = 12, height = 5)
save_plot(manh_stack_sugg_m, file.path(dir_out, "manhattan_stack_sugg_m.png"), width = 12, height = 5)
save_plot(manh_stack_bn_m,   file.path(dir_out, "manhattan_stack_bn_m.png"),   width = 12, height = 5)

pdf(file.path(dir_out, "manhattan_m.pdf"), width = 12, height = 5)
print(manh_pos_all_m); print(manh_pos_sugg_m); print(manh_pos_bn_m)
print(manh_stack_all_m); print(manh_stack_sugg_m); print(manh_stack_bn_m)
dev.off()

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

