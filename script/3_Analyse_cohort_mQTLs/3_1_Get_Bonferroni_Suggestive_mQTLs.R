#==============================================================================#
#                                                                              #
#                 Maternal Genetic Effects on placental DNAm                   #
#                     Mariona Bustamante, Joana Llauradó                       #
#                             November 2025                                    #
#                                                                              #
#                     Get mQTLs with Bonferroni                                #
#                                                                              #
#==============================================================================#
  
# [PROJECT]: Go to README.md

# [DESCRIPTION]:  Get Filtered Files of mQTLs only surpassing Bonferroni and Suggestive Threshold.
# Adapted from "05_mother_bonferroni" and "05_children_bonferroni" script by Itziar&Nora
  
# [INPUT]:
# - tsv file (.gz compressed) with mQTLs after running TensorQTL. Colum names are: 
#   - variant_id (i.e. 1:752721:A_G  )
#   - phneotype_id (i.e cg22261987)
#   - pval (i.e. 2.496742e-15)
#   - b (i.e. -0.5733591)
#   - b_se (i.e 0.06964336)
#   - af (i.e. 0.8302107)

# [OUTPUT]: 
# - tsv with bonferroni mQTLs (nocis)
# - tsv with suggestive mQTLs (nocis)

#==============================================================================#
#                               SET UP                                         #----
#==============================================================================#
library(data.table)

i <- 1 

tensor_files <- c("results/files_chr_pos_refalt/paired_mum/paired_mum_transgenome_mqtls_nocis.tsv.gz",
                  "results/files_chr_pos_refalt/paired_child/paired_child_transgenome_mqtls_nocis.tsv.gz",
                  "results/files_chr_pos_refalt/all_mum/all_mum_transgenome_mqtls_nocis.tsv.gz",
                  "results/files_chr_pos_refalt/all_child/all_child_transgenome_mqtls_nocis.tsv.gz")

output_bf_mqtls <- c("results/files_chr_pos_refalt/paired_mum/paired_mum_transgenome_mqtls_nocis_bf.tsv",
                     "results/files_chr_pos_refalt/paired_child/paired_child_trans_mqtls_nocis_bf.tsv",
                     "results/files_chr_pos_refalt/all_mum/all_mum_transgenome_mqtls_nocis_bf.tsv",
                     "results/files_chr_pos_refalt/all_child/all_child_trans_mqtls_nocis_bf.tsv")

output_sugg_mqtls <- c("results/files_chr_pos_refalt/paired_mum/paired_mum_transgenome_mqtls_nocis_sugg.tsv",
                       "results/files_chr_pos_refalt/paired_child/paired_child_trans_mqtls_nocis_sugg.tsv",
                       "results/files_chr_pos_refalt/all_mum/all_mum_transgenome_mqtls_nocis_sugg.tsv",
                       "results/files_chr_pos_refalt/all_child/all_child_trans_mqtls_nocis_sugg.tsv")

# Load data 
mqtls  <- fread(tensor_files[[i]], sep = "\t", header = TRUE)

# Split snp (i.e "1:100002882:G_T") based on ":" into 2 fragments (i.e. "1" "100002882_G_T")
split_variant_id <- stringr::str_split_fixed(mqtls$variant_id, ":", 2) 
# Check no "chrX" in SNps/mqLTs
unique(split_variant_id[,1])
# [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10" "11" "12" "13" "14" "15" "16" "17" "18" "19" "20"
# [21] "21" "22"
# OK  

# Example data 
head(mqtls)
#      variant_id phenotype_id         pval          b       b_se        af
#          <char>       <char>        <num>      <num>      <num>     <num>
# 1: 1:752721:A_G   cg03654330 4.842272e-06  0.2046598 0.04428674 0.7855787
# 2: 1:752721:A_G   cg07194762 2.693817e-06 -0.3369415 0.07098609 0.7855787
# 3: 1:752721:A_G   cg08843001 7.953555e-06  0.3205744 0.07103518 0.7855787
# 4: 1:752721:A_G   cg10698635 6.446406e-06  0.3262638 0.07156426 0.7855787
# 5: 1:752721:A_G   cg10704534 3.981330e-06 -0.3542938 0.07597326 0.7855787
# 6: 1:752721:A_G   cg04459738 3.363710e-07  0.3594042 0.06951065 0.7855787

# Get N mQLTs and unique SNPs and CpGs
# Note: variant_id - SNP  //  phenotye_id - CpG 
cat("N mQTLs:" ,nrow(mqtls))
cat("N unique SNPs:", length(unique(mqtls$variant_id)))
cat("N unique CpGs:", length(unique(mqtls$phenotype_id)))

#==============================================================================#
#                      Get suggestive mQTLs                                    #----
#==============================================================================#

# Get suggestive mQLTs (5E-08) (in TensorQTL we already save only output surpassing sugg)
sugg_df <- mqtls[pval < 5E-08]

# Save the data in a .tsv file
fwrite(sugg_df , output_sugg_mqtls[[i]], sep = "\t")

# Get N mQLTs and unique SNPs and CpGs
# Note: variant_id - SNP  //  phenotye_id - CpG 
cat("N mQTLs:" ,nrow(sugg_df))
cat("N unique SNPs:", length(unique(sugg_df$variant_id)))
cat("N unique CpGs:", length(unique(sugg_df$phenotype_id)))

#==============================================================================#
#                      Get bonferroni mQTLs                                    #----
#==============================================================================#
# Define Bonferroni thresholds 
#  - 790664 phenotypes (CpGs)
#  - 5075839 variants

# Compute Bonferroni Threshold 
n_variants <- 5075839 # BiSC # in INMA: 4247371
n_cpgs <- 790664 # Bisc # in INMA: 747486
n_mqtls <- n_variants * n_cpgs 
bonf_thresh <- 0.05 / n_mqtls
cat('BF is', bonf_thresh) # BF is 1.245863e-14

# Filter the rows with a p-value below Bonferroni (bf) threshold
bf_df <- mqtls[pval < bonf_thresh]

# Save the data in a .tsv file
fwrite(bf_df, output_bf_mqtls[[i]], sep = "\t")

# Get N mQLTs and unique SNPs and CpGs
# Note: variant_id - SNP  //  phenotye_id - CpG 
cat("N mQTLs:" ,nrow(bf_df ))
cat("N unique SNPs:", length(unique(bf_df$variant_id)))
cat("N unique CpGs:", length(unique(bf_df$phenotype_id)))
    

# [SUMMARY] -------------------------------------------------------------------#
#                   BF mQTLs  //  All mQTLs   // Sugg mQTLs
# Paired Mothers:     23,781      34,276,286      299,968
# Paired Children :  314,980      35,667,801      1,001,211
# All Mothers:        31,020      34,186,526       315,053

#  unique             BF SNPs  //  All SNPs   // Sugg SNPs
# Paired Mothers:    12,168       4,202,022        200,149
# Paired Children :  118,800      4,206,127       408,855
# All Mothers:        17,140      4,201,118         208739

#  unique             BF CpG  //  All CpGs   // Sugg CpGs
# Paired Mothers:     381        790,649       51,108
# Paired Children :   3,969      790,642       60,774
# All Mothers:        503        790,649       52,093
