#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Runs the trans mQTL analysis with TensorQTL (map_trans) for each
# subset. For every SNP-CpG pair, placental DNAm (RNT1) is regressed on the SNP
# (ALT allele dosage), adjusted for sex, 6 cell type proportions, gPC1-5 and
# mPC1-5. To save space, only associations with P <= 1e-5 are kept. Pairs where
# the SNP is within 0.5 Mb of the CpG (cis) are then removed, since this analysis
# targets trans effects.
#
# Run on the cluster as an array job, one task per subset:
#   sbatch --array=0-3 script/Call_Run_mQTLs.sh
#   (0 = paired mothers, 1 = paired children, 2 = all mothers, 3 = all children)
#
# [INPUT]: For each subset (mp, cp, m, c):
# - DNAm (RNT1), BED format:db/{mp,cp,m,c}/rnt_pladnam_{mp,cp,m,c}.bed
# - Genotypes, PLINK 2: db/{mp,cp,m,c}/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_{mp,cp,m,c}
# - Covariates, tab-separated .txt:  db/{mp,cp,m,c}/pheno_{mp,cp,m,c}.txt
#
# [OUTPUT]: For each subset, compressed .tsv of trans associations (P <= 1e-5):
#   results/{mp,cp,m,c}/trans_mqtls_nocis_{mp,cp,m,c}.tsv.gz
# Columns:
#   - variant_id (i.e. 1:752721:A_G)
#   - phneotype_id (i.e cg22261987)
#   - pval (i.e. 2.496742e-15)
#   - b (i.e. -0.5733591)
#   - b_se (i.e 0.06964336)
#   - af (i.e. 0.8302107)

#==============================================================================#
# INSTALL CONDA AND TENSOR                                                     #----
#==============================================================================#

# [To Run the Script we'll create a conda enviornment and install TENSOR just ONCE]: 
# 1) Connect to cluster: ssh jllaurado@midori.isglobal.lan
# 2) run interactive session : srun --job-name "InteractiveJoana" --cpus-per-task 8 --mem 1G --pty bash
# 3) Load conda -> module load lang/Miniconda3/25.7.0-2
# 4) Create enviornment: conda create ---name mqtl_env -- then interactive (a) and (y) and done :) 
# 5) exit and init again shell
# 6) Activate env: conda activate mqtl_env
# 7) Install modules needed for the analysis: pandas, torch and tensorqtl 
# conda install anaconda::pandas
# pip install torch
# pip3 install tensorqtl
# conda install -c conda-forge r-base r-qvalue rpy2 
# sbatch --array=0-0 script/Call_Run_mQTLs.sh

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
import sys
import pandas as pd
import torch
import tensorqtl


from tensorqtl import genotypeio, cis, trans
from tensorqtl import pgen


# Set number of threads for tensorqtl
num_threads = 16
torch.set_num_threads(num_threads)


#==============================================================================#----
# DEFINE FILES                                                                 #----
#==============================================================================#----

# index passed from bash (0 = paired_mum, 1 = paired_child, 2 = all_mum, 3 = all_child)
# sbatch --array=0-3 script/Call_Run_mQTLs.sh
# Read the index directly from bash (0,1,2,3)
i = int(sys.argv[1])

# Methylation Data 
expression_bed = ['db/mp/rnt_pladnam_mp.bed', 
                  'db/cp/rnt_pladnam_cp.bed,
                  'db/m/rnt_pladnam_m.bed',
                  'db/c/rnt_pladnam_c.bed'
                  ]

# Pheno Data 
pheno_files = ['db/mp/pheno_mp.txt', 
               'db/cp/pheno_cp.txt', 
               'db/m/pheno_m.txt',
               'db/c/pheno_c.txt'
               ]

# Genotype Data 
plink_files = ["db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp", 
               "db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp",
               "db/m/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_m",
               "db/c/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_c" 
               ]

# Results folders
trans_mqtl = ["results/2_BiSC_mQTLs/mp/trans_mqtls_nocis_mp.tsv.gz",
              "results/2_BiSC_mQTLs/cp/trans_mqtls_nocis_cp.tsv.gz",
              "results/2_BiSC_mQTLs/m/trans_mqtls_nocis_m.tsv.gz",
              "results/2_BiSC_mQTLs/c/trans_mqtls_nocis_c.tsv.gz"
              ]

covariate_cols = ['sex_0y_c', 'Trophoblasts', 'Stromal', 'Hofbauer', 'Endothelial',
                  'nRBC', 'Syncytiotrophoblast',
                  'gPC1', 'gPC2', 'gPC3', 'gPC4', 'gPC5',
                  'mPC1', 'mPC2', 'mPC3', 'mPC4', 'mPC5'
                  ]         
                  
#==============================================================================#----
# RUN TRANS mQTLs                                                              #----
#==============================================================================#----

# 1. Load data 
methylation_df, methylation_pos_df = tensorqtl.read_phenotype_bed(expression_bed[i])
covariates_df = pd.read_csv(pheno_file[i], sep='\t', index_col=0)

pgr = pgen.PgenReader(plink_prefix_path[i])   # uses .pgen/.pvar/.psam
genotype_df = pgr.load_genotypes()        # variants x samples
variant_df = pgr.variant_df               # index = variant ID, cols typically ['chrom','pos',...]
variant_df = variant_df[['chrom', 'pos']] # keep what tensorQTL needs

# 2. Align samples: same set and same order in all three inputs
methylation_df = methylation_df.reindex(sorted(methylation_df.columns), axis=1)
genotype_df  = genotype_df.reindex(sorted(methylation_df.columns), axis=1)
covariates_subset = covariates_df[covariate_cols].loc[methylation_df.columns]

# 3. Run Tensor. To limit output size, only associations with p-value <= 1e-5 are returned
trans_df = trans.map_trans(genotype_df,
                           methylation_df,
                           covariates_subset,
                           batch_size=4000,
                           return_sparse=True,
                           pval_threshold=1e-5)



# 5. Remove cis-associations
trans_df = trans.filter_cis(trans_df,
                            methylation_pos_df,
                            variant_df,
                            window=500000) # window 0.5 Mb 
                                   
# 6. Save
trans_df.to_csv(trans_mqtl[i], header=True, index=False, sep="\t")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

