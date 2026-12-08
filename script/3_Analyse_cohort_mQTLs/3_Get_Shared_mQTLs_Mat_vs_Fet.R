#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]:  From those mQTLs surpassing Bopnferroni threshold Unique and Share Between Trans
# ans Transgenome get different datasets based on 1) B value transgenome > trans, 2) P value transgnome < trans
# 3) paris Snp-CpGs (mQLTs) with both codnicitons or 4) with at least one condition
# Adapted from "07_unique_shared_trans_transgenome" from Nora&Itziar

# [INPUT]: (We do for paired and unpaired analysis x2)
# -  2 tsv Filtered mQTLs surpassing Bonferroni  with Bonferroni mQTLs (nocis)- one for trans and one for transgenome

# [OUTPUT]: 
# .csv File with IDs and statistic for shared unique mQTLs with B value higher in transgenome
# .csv File with IDs and statistic for shared unique mQTLs with P value smaller in transgenome

#   - mqtl (i.e. 2:1049867:G_A cg27333274)
#   - variant_id_transgenome   (i.e. 2:1049867:G_A)
#   - phenotype_id_transgenome (i.e. cg27333274)
#   - pval_transgenome (i.e.  7.53475e-19)
#   - b_transgenome (i.e. -0.796221)
#   - b_se_transgenome (i.e. 0.08545288)
#   - af_transgenome (i.e. 0.8517588)
#   - variant_id_trans (i.e. 2:1049867:G_A)
#   - phenotype_id_trans (i.e. cg27333274)       
#   - pval_trans (i.e. 1.624305e-16)               
#   - b_trans (i.e. -0.7275314)                 
#   - b_se_trans (i.e. 0.08451249)
#   - af_trans (i.e. 0.8580402)
#   - higher_beta_trans (i.e. TRUE)
#   - lower_pval_transgenome (i.e. TRUE)  

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
library(readr)

input_bf_mqtls <- c("results/files_chr_pos_refalt/paired_mum/paired_mum_transgenome_mqtls_nocis_bf.tsv",
                    "results/files_chr_pos_refalt/paired_child/paired_child_trans_mqtls_nocis_bf.tsv",
                    "results/files_chr_pos_refalt/all_mum/all_mum_transgenome_mqtls_nocis_bf.tsv",
                    "results/files_chr_pos_refalt/all_child/all_child_trans_mqtls_nocis_bf.tsv")

#==============================================================================#
#                        PAIRED SUBSET                                         #----
#==============================================================================#

#------------------------------------------------------------------------------#
#                     LOAD DATA & BUILT mQTLs                                  #----
#------------------------------------------------------------------------------#

# Load data- mother (transgenome) and child (trans) BF mQTLs 
paired_transgenome_mqtl_bonf <- fread(input_bf_mqtls[[1]], sep = "\t", header = TRUE)
paired_trans_mqtl_bonf <- fread(input_bf_mqtls[[2]], sep = "\t", header = TRUE)

# Built mQTLs (same as script before, and we don't use this in gwama it's just for this)
paired_trans_mqtl_bonf$mqtl = paste(paired_trans_mqtl_bonf$variant_id, paired_trans_mqtl_bonf$phenotype_id)
paired_transgenome_mqtl_bonf$mqtl = paste(paired_transgenome_mqtl_bonf$variant_id, paired_transgenome_mqtl_bonf$phenotype_id)

#------------------------------------------------------------------------------#
#                        Merge trans and transgenome                           #----
#------------------------------------------------------------------------------#

# Merge transgenome_mqtl_bonf and trans_mqtl_bonf database to search the mQTLs present in both datasets.
paired_dm_sig <- merge(x = paired_transgenome_mqtl_bonf,
                       y = paired_trans_mqtl_bonf,
                       by = "mqtl",
                       suffixes = c("_transgenome", "_trans"),
                       sort = FALSE)


dim(paired_dm_sig) # 23,646  -  OK, YES

#------------------------------------------------------------------------------#
#              Analyze mQTLs in both trans and transgenome                     #----
#------------------------------------------------------------------------------#

# DEFINITION 1: mQTLs SIGNIFICANCE BASED ON BETA (EFFECT)
# Create a column named "higher_beta_trans" to identify the mQTLs with higher beta-value in transgenome compared to trans
paired_dm_sig[, higher_beta_trans := abs(b_transgenome) > abs(b_trans)]

# Filter the data where 'higher_beta_trans' is TRUE
dm_sig_true <- paired_dm_sig[higher_beta_trans == TRUE] # 197
write_csv(dm_sig_true, "results/files_chr_pos_refalt/paired_dm_sig_true.csv")

# Show the dimensions
dm_sig_true_unique = unique(dm_sig_true$phenotype_id_trans)  # 16
dm_sig_true_SNP_unique = unique(dm_sig_true$variant_id_transgenome)  # 380
dm_sig_true_mQTL_unique = unique(dm_sig_true$mqtl)  # 809

# N pairs = 809 (16 CpGs significant)
# dm_sig_true_unique "cg27333274"
# dm_sig_true_SNP_unique "2:1049867:G_A"
# dm_sig_true_mQTL_unique "2:1049867:G_A cg27333274" 


# DEFINITION 2: mQTLs SIGNIFICANCE BASED ON PVALUE 
# Common mQTLs with lower pvalue in transgenome than in trans
paired_dm_sig[, lower_pval_transgenome := pval_trans > pval_transgenome]
# Filter the data where 'p value trans higher' is TRUE
dm_sig_p_true <- paired_dm_sig[lower_pval_transgenome == TRUE] #981
# Alternative: table(paired_dm_sig[, lower_pval_transgenome]) # FALSE = 10357, TRUE=221

write_csv(dm_sig_p_true, "results/files_chr_pos_refalt/paired_dm_sig_p_true.csv")

head(dm_sig_p_true)
# mqtl variant_id_transgenome phenotype_id_transgenome pval_transgenome b_transgenome b_se_transgenome af_transgenome variant_id_trans
# <char>                 <char>                   <char>            <num>         <num>            <num>          <num>           <char>
#   1: 2:1049867:G_A cg27333274          2:1049867:G_A               cg27333274     7.534750e-19     -0.796221       0.08545288      0.8517588    2:1049867:G_A
# 2: 2:1050007:C_G cg27333274          2:1050007:C_G               cg27333274     1.318552e-18     -0.792570       0.08572537      0.8526449    2:1050007:C_G
# 3: 2:1050109:G_A cg27333274          2:1050109:G_A               cg27333274     7.534750e-19     -0.796221       0.08545288      0.8517588    2:1050109:G_A
# 4: 2:1050181:C_T cg27333274          2:1050181:C_T               cg27333274     7.534750e-19     -0.796221       0.08545288      0.8517588    2:1050181:C_T
# 5: 2:1050399:A_G cg27333274          2:1050399:A_G               cg27333274     7.534750e-19     -0.796221       0.08545288      0.8517588    2:1050399:A_G
# 6: 2:1050654:T_C cg27333274          2:1050654:T_C               cg27333274     7.534750e-19     -0.796221       0.08545288      0.8517588    2:1050654:T_C
# phenotype_id_trans   pval_trans    b_trans b_se_trans  af_trans higher_beta_trans lower_pval_transgenome
# <char>        <num>      <num>      <num>     <num>            <lgcl>                 <lgcl>
#   1:         cg27333274 1.624305e-16 -0.7275314 0.08451249 0.8580402              TRUE                   TRUE
# 2:         cg27333274 1.624305e-16 -0.7275314 0.08451249 0.8580402              TRUE                   TRUE
# 3:         cg27333274 1.624305e-16 -0.7275314 0.08451249 0.8580402              TRUE                   TRUE
# 4:         cg27333274 1.624305e-16 -0.7275314 0.08451249 0.8580402              TRUE                   TRUE
# 5:         cg27333274 1.624305e-16 -0.7275314 0.08451249 0.8580402              TRUE                   TRUE
# 6:         cg27333274 1.008907e-16 -0.7315577 0.08434955 0.8583960              TRUE                   TRUE

# Show the dimensions
dm_sig_p_true_unique = unique(dm_sig_p_true$phenotype_id_trans) # 16
dm_sig_p_true_SNP_unique = unique(dm_sig_p_true$variant_id_trans) # 385
dm_sig_p_true_mQTL_unique = unique(dm_sig_p_true$mqtl) # 981

# N pairs p value = 981 (16 CpGs significant)



# DEFINITION 3: mQTLs SIGNIFICANCE BASED ON BOTH EFFECT (BETAT) AND PVALUE 
# Intersection - more strict
# Get mQTLs showing both conditions
paired_dm_sig[, both_conds := higher_beta_trans & lower_pval_transgenome]
# Alternative: table(paired_dm_sig[, both_conds]) 

# Show dimensions
both_conds_CpG =(paired_dm_sig[both_conds == TRUE, ]) # 771
print(length(unique(both_conds_CpG$variant_id_transgenome))) # 370
print(length(unique(both_conds_CpG$phenotype_id_transgenome))) # 15

# N pairs p value tg < trans AND B tg > trans = 370 SNP-CpG pairs (mQTLs) - 15 CpGs


# DEFFINITION 4: mQTLs where transgenome is stronger by at least one metric
# Union - more inlcusive
paired_dm_sig[, one_cond := higher_beta_trans | lower_pval_transgenome]
# Alternative: table(paired_dm_sig[, one_cond]) FALSE=10344 TRUE=234

# Show dimensions
one_cond_CpG=(paired_dm_sig[one_cond == TRUE, ]) # 1019
print(length(unique(one_cond_CpG$variant_id_transgenome))) # 395
print(length(unique(one_cond_CpG$phenotype_id_transgenome))) # 17

# N pairs p value tg < trans OR B tg > trans = 395 SNP-CpG pairs (mQTLs) - 17 CpGs

#==============================================================================#
#                        ALL  SUBSET                                           #----
#==============================================================================#
# Load data- mother (transgenome) and child (trans) BF mQTLs 
all_transgenome_mqtl_bonf <- fread(input_bf_mqtls[[3]], sep = "\t", header = TRUE)
all_trans_mqtl_bonf <- fread(input_bf_mqtls[[4]], sep = "\t", header = TRUE)

# Built mQTLs
all_trans_mqtl_bonf$mqtl = paste(all_trans_mqtl_bonf$variant_id, all_trans_mqtl_bonf$phenotype_id)
all_transgenome_mqtl_bonf$mqtl = paste(all_transgenome_mqtl_bonf$variant_id, all_transgenome_mqtl_bonf$phenotype_id)

#------------------------------------------------------------------------------#
#                        Merge trans and transgenome                           #----
#------------------------------------------------------------------------------#
# Merge transgenome_mqtl_bonf and trans_mqtl_bonf database to search the mQTLs present in both datasets.
all_dm_sig <- merge(x = all_transgenome_mqtl_bonf,
                y = all_trans_mqtl_bonf,
                by = "mqtl",
                suffixes = c("_transgenome", "_trans"),
                sort = FALSE)


dim(all_dm_sig) # 30,923 -  OK, YES

#------------------------------------------------------------------------------#
#              Analyze mQTLs in both trans and transgenome                     #----
#------------------------------------------------------------------------------#

# DEFINITION 1: mQTLs SIGNIFICANCE BASED ON BETA (EFFECT)
# Create a column named "higher_beta_trans" to identify the mQTLs with higher beta-value in transgenome compared to trans
all_dm_sig[, higher_beta_trans := abs(b_transgenome) > abs(b_trans)] # 30923

# Filter the data where 'higher_beta_trans' is TRUE
dm_sig_true <- all_dm_sig[higher_beta_trans == TRUE] # 440
write_csv(dm_sig_true, "results/files_chr_pos_refalt/all_dm_sig_true.csv")

# Show the dimensions
dm_sig_true_unique = unique(dm_sig_true$phenotype_id_trans)  # 15
dm_sig_true_SNP_unique = unique(dm_sig_true$variant_id_transgenome)  # 266 pairs
dm_sig_true_mQTL_unique = unique(dm_sig_true$mqtl)  # 440

# N pairs = 266 (15 CpGs significant)
# dm_sig_true_unique "cg27333274"
# dm_sig_true_SNP_unique "2:1049867:G_A"
# dm_sig_true_mQTL_unique "2:1049867:G_A cg27333274" 


# DEFINITION 2: mQTLs SIGNIFICANCE BASED ON PVALUE 
# Common mQTLs with lower pvalue in transgenome than in trans
all_dm_sig[, lower_pval_transgenome := pval_trans > pval_transgenome]
# Filter the data where 'p value trans higher' is TRUE
dm_sig_p_true <- all_dm_sig[lower_pval_transgenome == TRUE] # 1240
# Alternative: table(all_dm_sig[, lower_pval_transgenome]) # 
write_csv(dm_sig_p_true, "results/files_chr_pos_refalt/all_dm_sig_p_true.csv")

# Show the dimensions
dm_sig_p_true_unique = unique(dm_sig_p_true$phenotype_id_trans) # 24
dm_sig_p_true_SNP_unique = unique(dm_sig_p_true$variant_id_trans) # 425
dm_sig_p_true_mQTL_unique = unique(dm_sig_p_true$mqtl) # 1240

# N pairs p value = 425 (24 CpGs significant)

# DEFINITION 3: mQTLs SIGNIFICANCE BASED ON BOTH EFFECT (BETAT) AND PVALUE 
# Intersection - more strict
# Get mQTLs showing both conditions
all_dm_sig[, both_conds := higher_beta_trans & lower_pval_transgenome]
# Alternative: table(all_dm_sig[, both_conds]) 

# Show dimensions
both_conds_CpG =(all_dm_sig[both_conds == TRUE, ]) # 439
print(length(unique(both_conds_CpG$variant_id_transgenome))) # 265
print(length(unique(both_conds_CpG$phenotype_id_transgenome))) # 15

# N pairs p value tg < trans AND B tg > trans = 265 SNP-CpG pairs (mQTLs) - 15 CpGs

# DEFFINITION 4: mQTLs where transgenome is stronger by at least one metric
# Union - more inlcusive
all_dm_sig[, one_cond := higher_beta_trans | lower_pval_transgenome]
# Alternative: table(all_dm_sig[, one_cond]) 

# Show dimensions
one_cond_CpG=(all_dm_sig[one_cond == TRUE, ]) # 1241
print(length(unique(one_cond_CpG$variant_id_transgenome))) # 426
print(length(unique(one_cond_CpG$phenotype_id_transgenome))) # 24

# N pairs p value tg < trans OR B tg > trans = 426 SNP-CpG pairs (mQTLs) - 24 CpGs

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
