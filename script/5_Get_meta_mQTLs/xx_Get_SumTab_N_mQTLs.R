#==============================================================================#
#                    Get N mQTLS META shared & unique                          #
#==============================================================================#
# Pre Meta-analysis : Check N mQTLS common, unique BiSC & unique INMA 


# Get N All mother-------------------------------------------------------------- 
# Load data 
meta <- readRDS("results/GWAMA/all_mother/mqtl_meta_all_mother.rds")

# Get N mQTLs
n_common <- meta$rs_number[meta$n_samples == 800]
n_bisc <- meta$rs_number[meta$n_samples == 463]
n_inma <- meta$rs_number[meta$n_samples == 337]
# Alternative: tt <- meta[meta$n_samples == 463, "rs_number"] 

# Get N Paired Mothers ---------------------------------------------------------
meta <- readRDS("results/GWAMA/paired_mother/mqtl_meta_paired_mother.rds")

# Get Sample Size 
unique(meta$n_samples)

# Get N mQTLs
n_common <- meta$rs_number[meta$n_samples == 764]
n_bisc <- meta$rs_number[meta$n_samples == 427]
n_inma <- meta$rs_number[meta$n_samples == 337]
# Alternative: tt <- meta[meta$n_samples == 463, "rs_number"] 

rm(meta,n_bisc, n_inma, n_common)

# Get N Paired Children --------------------------------------------------------



# [SUMMARY] -------------------------------------------------------------------#

# N Sample Size
# All Mother : N both = 800 / N bisc = 463 / N inma = 337 
# Paired Mother:  N both = 764 / N bisc = 427 /  N inma = 337 
# Paired Children: N both = xxx / N bisc = 427 / N inma = 337 

# N mQTLs
# All Mothers: N both = 64,916 / N bisc = 34,121,610 /  N inma = 31,496,101
# Paired Mother: N both =  /  N bisc =  /  N inma =  
# Paired Children: N both =  / N bisc =  / N inma = 
