#==============================================================================#
#                                                                              #
#                 Maternal Genetic Effects on placental DNAm                   #
#                     Joana Llauradó , Mariona Bustamante                      #
#                      Itziar Gonzalez, Nora Fernandez                         #
#                              March 2026                                      #
#                                                                              #
#                     Get Shared mQTLs trans-transgenome                       #                                                                              
#==============================================================================#
# [PROJECT]: Go to README.md

# [DESCRIPTION]:  
# Adapted from 06_trans_transgenome_summary script by Itziar&Nora

# [INPUT]:
# - tsv with bonferroni mQTLs (nocis)

# [OUTPUT]: 
# - 2 csv with list mQTLs & statistics  of unique Bonferroni mQTLs - One csv for trans and another for transgenome 

#==============================================================================#
#                               SET UP                                         #----
#==============================================================================#
library(readr)

input_bf_mqtls <- c("results/files_chr_pos_refalt/paired_mum/paired_mum_transgenome_mqtls_nocis_bf.tsv",
                    "results/files_chr_pos_refalt/paired_child/paired_child_trans_mqtls_nocis_bf.tsv",
                    "results/files_chr_pos_refalt/all_mum/all_mum_transgenome_mqtls_nocis_bf.tsv",
                    "results/files_chr_pos_refalt/all_child/all_child_trans_mqtls_nocis_bf.tsv")

paired_output_summary_trans <- 'results/files_chr_pos_refalt/paired_trans_unique_mqtl.csv' 
paired_output_summary_transgenome <- 'results/files_chr_pos_refalt/paired_transgenome_unique_mqtl.csv'
all_output_summary_trans <- 'results/files_chr_pos_refalt/all_trans_unique_mqtl.csv' 
all_output_summary_transgenome <- 'results/files_chr_pos_refalt/all_transgenome_unique_mqtl.csv'

#==============================================================================#
#                     LOAD DATA & BUILT mQTL                                   #----
#==============================================================================#

# Load data- mother (transgenome) and child (trans) BF mQTLs 
paired_transgenome_mqtl_bonferroni <- fread(input_bf_mqtls[[1]], sep = "\t", header = TRUE) # 23,781
paired_trans_mqtl_bonferroni <- fread(input_bf_mqtls[[2]], sep = "\t", header = TRUE)   # 314,980
all_transgenome_mqtl_bonferroni <- fread(input_bf_mqtls[[3]], sep = "\t", header = TRUE) # 31,020
all_trans_mqtl_bonferroni <- fread(input_bf_mqtls[[4]], sep = "\t", header = TRUE)  # 350,842


# Built "mQTL" (we don't use this for the final gwama is only for now)
paired_transgenome_mqtl_bonferroni[, mqtl := paste0(variant_id, "_", phenotype_id)]
paired_trans_mqtl_bonferroni[, mqtl := paste0(variant_id, "_", phenotype_id)]
all_transgenome_mqtl_bonferroni[, mqtl := paste0(variant_id, "_", phenotype_id)]
all_trans_mqtl_bonferroni[, mqtl := paste0(variant_id, "_", phenotype_id)]

head(paired_transgenome_mqtl_bonferroni)
#        variant_id phenotype_id         pval          b       b_se         af                      mqtl
#             <char>       <char>        <num>      <num>      <num>      <num>                    <char>
# 1: 1:26555779:C_G   cg07461501 1.183452e-14 -0.8490694 0.10595536 0.09123223 1:26555779:C_G_cg07461501
# 2: 1:26560169:T_C   cg07461501 1.183452e-14 -0.8490694 0.10595536 0.09123223 1:26560169:T_C_cg07461501
# 3: 1:43095926:G_A   cg26842801 5.122523e-20 -0.7859763 0.08136545 0.14628297 1:43095926:G_A_cg26842801
# 4: 1:43102045:C_A   cg26842801 1.110750e-16 -0.7647666 0.08831067 0.12709832 1:43102045:C_A_cg26842801
# 5: 1:43107175:T_C   cg26842801 9.908644e-19 -0.7592320 0.08179295 0.15048543 1:43107175:T_C_cg26842801
# 6: 1:43123266:T_A   cg26842801 5.211875e-19 -0.7779726 0.08307211 0.14558472 1:43123266:T_A_cg26842801


#==============================================================================#
#                        PAIRED SUBSET                                         #----
#==============================================================================#
#------------------------------------------------------------------------------#
#                      SUMMARY TRANS (CHILD)                                   #----
#------------------------------------------------------------------------------#

# Paired - Unique IDs (SNPs and CpGs) exclusive to significant trans-mQTLs
# mQTLs detected in the child (trans) analysis but NOT detected in the mother (transgenome) 
paired_unique_trans_mqtl <- paired_trans_mqtl_bonferroni[!(mqtl %in% paired_transgenome_mqtl_bonferroni$mqtl), ]

length(paired_unique_trans_mqtl$mqtl) # 291,334
length(unique(paired_unique_trans_mqtl$variant_id)) # 113,290 (SNPs)
length(unique(paired_unique_trans_mqtl$phenotype_id)) # 3,956 (CpG)

write_csv(paired_unique_trans_mqtl, paired_output_summary_trans)


#------------------------------------------------------------------------------#
#                 SUMMARY TRANSGENOME (MUM)                                    #----
#------------------------------------------------------------------------------#

# Paired - Unique IDs (SNPs and CpGs) exclusive to significant transgenome-mqtls
# mQTLs detected in the mother (transgenome) analysis but NOT detected in the children (trans) 

paired_unique_transgenome_mqtl <- paired_transgenome_mqtl_bonferroni[!(mqtl %in% paired_trans_mqtl_bonferroni$mqtl), ]
#paired_unique_transgenome_CpGs = unique(paired_transgenome_mqtl_bonferroni$phenotype_id)

length(paired_unique_transgenome_mqtl$mqtl) # 135 
length(unique(paired_unique_transgenome_mqtl$variant_id)) # 121 
length(unique(paired_unique_transgenome_mqtl$phenotype_id)) # 12 

write_csv(paired_unique_transgenome_mqtl, paired_output_summary_transgenome)

#------------------------------------------------------------------------------#
#                 SUMMARY TRANS-TRANSGENOME                                    #----
#------------------------------------------------------------------------------#

# Paired - IDs in both trans-mqtls and transgenome-mqtls
# SNP–CpG pairs significant in both transgenome and trans 
paired_trans_and_transgenome_mqtl <- paired_transgenome_mqtl_bonferroni[(mqtl %in% paired_trans_mqtl_bonferroni$mqtl), ]

length(paired_trans_and_transgenome_mqtl$variant_id) #23,646 unique shared mQTLs (SNP-CPG pair)
length(unique(paired_trans_and_transgenome_mqtl$variant_id)) # 12,111 unique SNPs among this mQTLs
length(unique(paired_trans_and_transgenome_mqtl$phenotype_id)) # 376 unique CpGs among this mQTLs

# Info not saved. 
# Trans - Transgenome Paired      
# Paired : 23,646 Shared unique mQTLs - 12,111 SNPs and  376 CpGs



#==============================================================================#
#                        ALL  SUBSET                                           #----
#==============================================================================#

#------------------------------------------------------------------------------#
#                      SUMMARY TRANS (CHILD)                                   #----
#------------------------------------------------------------------------------#
# All - Unique IDs (SNPs and CpGs) exclusive to significant trans-mqtls
all_unique_trans_mqtl <- all_trans_mqtl_bonferroni[!(mqtl %in% all_transgenome_mqtl_bonferroni$mqtl), ]

length(all_unique_trans_mqtl$mqtl) # 319,919
length(unique(all_unique_trans_mqtl$variant_id)) # 121,946
length(unique(all_unique_trans_mqtl$phenotype_id)) # 4,375

write_csv(all_unique_trans_mqtl, all_output_summary_trans)

#------------------------------------------------------------------------------#
#                 SUMMARY TRANSGENOME (MUM)                                    #----
#------------------------------------------------------------------------------#

# All - Unique IDs (SNPs and CpGs) exclusive to significant transgenome-mqtls
all_unique_transgenome_mqtl <- all_transgenome_mqtl_bonferroni[!(mqtl %in% all_trans_mqtl_bonferroni$mqtl), ]
all_unique_transgenome_CpGs = unique(all_transgenome_mqtl_bonferroni$phenotype_id)

length(all_unique_transgenome_mqtl$mqtl) # 97 
length(unique(all_unique_transgenome_mqtl$variant_id)) # 73
length(unique(all_unique_transgenome_mqtl$phenotype_id)) # 12

write_csv(all_unique_transgenome_mqtl, all_output_summary_transgenome)

#------------------------------------------------------------------------------#
#                 SUMMARY TRANS-TRANSGENOME                                    #----
#------------------------------------------------------------------------------#

# All - IDs in both trans-mqtls and transgenome-mqtls
all_trans_and_transgenome_mqtl <- all_transgenome_mqtl_bonferroni[(mqtl %in% all_trans_mqtl_bonferroni$mqtl), ]

length(all_trans_and_transgenome_mqtl$variant_id) # 30,923
length(unique(all_trans_and_transgenome_mqtl$variant_id)) # 17,097
length(unique(all_trans_and_transgenome_mqtl$phenotype_id)) # 502


# Trans - Transgenome all      
# All  : 30,923 Shared unique mQTLs - 17,097 SNPs and  502 CpGs


# Load mother and paired mother 
all_m <- readRDS("file")
pm <- readRDS("file")

# get suggestive mqtl
mqtl_m <- all_m[all_m$mqtl < sugg,]


# look mqtl sggestive from all mothers present in paire cmothers 
shared  <- all_m[(mqtl %in% paired_children$mqtl), ]



