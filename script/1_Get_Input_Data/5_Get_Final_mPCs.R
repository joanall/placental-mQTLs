#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Tests the mPCs computed in the previous script for genetic
# associations, following the GoDMC2 protocol. An mPC associated with a SNP
# carries genetic signal, and adjusting the mQTL models for it would remove true
# mQTL effects. For each subset, a GWAS without covariates is run on each
# retained mPC (PLINK 2 --glm); any mPC with a SNP at P < 1e-7 is discarded,
# and the first 5 remaining mPCs are kept as covariates.

# Note. in this sepcfici case, all 5 mPCs surpassed and remaiendf or the nalysis 
# [INPUT]: 
# - mPCs explaining >= 1% of variance (PLINK phenotype files, #IID = FID_IID):
#   db/{mp,cp,m,c}/mpcs_{mp,cp,m,c}.txt
# - Filtered genotypes (PLINK 2): 
#   db/{mp,cp,m,c}/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_{mp,cp,m,c}

# [OUPUT]: 
# - GWAS results per mPC: 
#   db/{mp,cp,m,c}/gwas_mpcs_{mp,cp,m,c}_<mPC>.<mPC>.glm.linear
# - Final 5 mPCs per subset (#IID + 5 mPCs):
#   db/mp/final_mpcs_mp.rds 
#   db/cp/final_mpcs_cp.rds 
#   db/m/final_mpcs_m.rds  
#   db/c/final_mpcs_c.rds  

path_to_plink <- Sys.which("plink2") 

#==============================================================================#----
# Paired Mothers (N=427)                                                       #----
#==============================================================================#----

pcs_mp <- "db/mp/mpcs_mp.txt"
gwas_mp <- "db/mp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_mp"

# mPCs to test: all retained mPCs in the file (>= 1% variance)
mpcs_mp <- fread(pcs_mp)
pcs <- colnames(mpcs_mp)[-1]

# GWAS per mPC; flag mPCs with any SNP at P < 1e-7
bad_pcs <- character()

for (pc in pcs) {
  out <- paste0("db/mp/gwas_mpcs_mp_", pc)
  message("Running GWAS for ", pc, "...")
  
  system2(path_to_plink, args = c(
    "--pfile", gwas_mp,
    "--pheno", pcs_mp,
    "--pheno-name", pc,
    "--glm", "allow-no-covars",
    "--out", out
  ))
  
  # PLINK2 output: <out>.<pc>.glm.linear
  glm_file <- paste0(out, ".", pc, ".glm.linear")
  stopifnot(file.exists(glm_file))
  
  # Count SNPs with P < 1e-7
  cmd <- paste0(
    "awk 'NR==1 { for(i=1;i<=NF;i++) if($i==\"P\") pcol=i } ",
    "NR>1 && $pcol < 1e-7' ",
    glm_file,
    " | wc -l"
  )
  n_hits <- as.integer(system(cmd, intern = TRUE))
  message(pc, ": ", n_hits, " SNPs with P < 1e-7")
  
  if (n_hits > 0) {
    bad_pcs <- c(bad_pcs, pc)
  }
}

# Keep mPCs without genetic associations; first 5 are used as covariates
good_pcs <- setdiff(pcs, bad_pcs)
message("Excluded: ", paste(bad_pcs, collapse = ", "),
        " | Kept: ", paste(good_pcs, collapse = ", "))

stopifnot(length(good_pcs) >= 5)     # stop if fewer than 5 mPCs pass
good_pcs <- good_pcs[1:5]

final_mpcs_mp <- mpcs_mp[, c("#IID", good_pcs), with = FALSE]
saveRDS(final_mpcs_mp, "db/mp/final_mpcs_mp.rds")

#==============================================================================#----
# Paired Children (N=427)                                                      #----
#==============================================================================#----

pcs_cp <- "db/cp/mpcs_cp.txt"
gwas_cp <- "db/cp/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_cp"

# mPCs to test: all retained mPCs in the file (>= 1% variance)
mpcs_cp <- fread(pcs_cp)
pcs <- colnames(mpcs_cp)[-1]

# GWAS per mPC; flag mPCs with any SNP at P < 1e-7
bad_pcs <- character()

for (pc in pcs) {
  out <- paste0("db/cp/gwas_mpcs_cp_", pc)
  message("Running GWAS for ", pc, "...")
  
  system2(path_to_plink, args = c(
    "--pfile", gwas_cp,
    "--pheno", pcs_cp,
    "--pheno-name", pc,
    "--glm", "allow-no-covars",
    "--out", out
  ))
  
  # PLINK2 output: <out>.<pc>.glm.linear
  glm_file <- paste0(out, ".", pc, ".glm.linear")
  stopifnot(file.exists(glm_file))
  
  # Count SNPs with P < 1e-7
  cmd <- paste0(
    "awk 'NR==1 { for(i=1;i<=NF;i++) if($i==\"P\") pcol=i } ",
    "NR>1 && $pcol < 1e-7' ",
    glm_file,
    " | wc -l"
  )
  n_hits <- as.integer(system(cmd, intern = TRUE))
  message(pc, ": ", n_hits, " SNPs with P < 1e-7")
  
  if (n_hits > 0) {
    bad_pcs <- c(bad_pcs, pc)
  }
}

# Keep mPCs without genetic associations; first 5 are used as covariates
good_pcs <- setdiff(pcs, bad_pcs)
message("Excluded: ", paste(bad_pcs, collapse = ", "),
        " | Kept: ", paste(good_pcs, collapse = ", "))

stopifnot(length(good_pcs) >= 5)     # stop if fewer than 5 mPCs pass
good_pcs <- good_pcs[1:5]

final_mpcs_cp <- mpcs_cp[, c("#IID", good_pcs), with = FALSE]
saveRDS(final_mpcs_cp, "db/cp/final_mpcs_cp.rds")

#==============================================================================#----
# All Mothers (N=527)                                                          #----
#==============================================================================#----

pcs_m <- "db/m/mpcs_m.txt"
gwas_m <- "db/m/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_m"

# mPCs to test: all retained mPCs in the file (>= 1% variance)
mpcs_m <- fread(pcs_m)
pcs <- colnames(mpcs_m)[-1]

# GWAS per mPC; flag mPCs with any SNP at P < 1e-7
bad_pcs <- character()

for (pc in pcs) {
  out <- paste0("db/m/gwas_mpcs_m_", pc)
  message("Running GWAS for ", pc, "...")
  
  system2(path_to_plink, args = c(
    "--pfile", gwas_mp,
    "--pheno", pcs_mp,
    "--pheno-name", pc,
    "--glm", "allow-no-covars",
    "--out", out
  ))
  
  # PLINK2 output: <out>.<pc>.glm.linear
  glm_file <- paste0(out, ".", pc, ".glm.linear")
  stopifnot(file.exists(glm_file))
  
  # Count SNPs with P < 1e-7
  cmd <- paste0(
    "awk 'NR==1 { for(i=1;i<=NF;i++) if($i==\"P\") pcol=i } ",
    "NR>1 && $pcol < 1e-7' ",
    glm_file,
    " | wc -l"
  )
  n_hits <- as.integer(system(cmd, intern = TRUE))
  message(pc, ": ", n_hits, " SNPs with P < 1e-7")
  
  if (n_hits > 0) {
    bad_pcs <- c(bad_pcs, pc)
  }
}

# Keep mPCs without genetic associations; first 5 are used as covariates
good_pcs <- setdiff(pcs, bad_pcs)
message("Excluded: ", paste(bad_pcs, collapse = ", "),
        " | Kept: ", paste(good_pcs, collapse = ", "))

stopifnot(length(good_pcs) >= 5)     # stop if fewer than 5 mPCs pass
good_pcs <- good_pcs[1:5]

final_mpcs_m <- mpcs_m[, c("#IID", good_pcs), with = FALSE]
saveRDS(final_mpcs_m, "db/m/final_mpcs_m.rds")

#==============================================================================#----
# All Children (N=463)                                                         #----
#==============================================================================#----

pcs_c <- "db/c/mpcs_c.txt"
gwas_c <- "db/c/BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all_c"

# mPCs to test: all retained mPCs in the file (>= 1% variance)
mpcs_c <- fread(pcs_c)
pcs <- colnames(mpcs_cp)[-1]

# GWAS per mPC; flag mPCs with any SNP at P < 1e-7
bad_pcs <- character()

for (pc in pcs) {
  out <- paste0("db/c/gwas_mpcs_c_", pc)
  message("Running GWAS for ", pc, "...")
  
  system2(path_to_plink, args = c(
    "--pfile", gwas_c,
    "--pheno", pcs_c,
    "--pheno-name", pc,
    "--glm", "allow-no-covars",
    "--out", out
  ))
  
  # PLINK2 output: <out>.<pc>.glm.linear
  glm_file <- paste0(out, ".", pc, ".glm.linear")
  stopifnot(file.exists(glm_file))
  
  # Count SNPs with P < 1e-7
  cmd <- paste0(
    "awk 'NR==1 { for(i=1;i<=NF;i++) if($i==\"P\") pcol=i } ",
    "NR>1 && $pcol < 1e-7' ",
    glm_file,
    " | wc -l"
  )
  n_hits <- as.integer(system(cmd, intern = TRUE))
  message(pc, ": ", n_hits, " SNPs with P < 1e-7")
  
  if (n_hits > 0) {
    bad_pcs <- c(bad_pcs, pc)
  }
}

# Keep mPCs without genetic associations; first 5 are used as covariates
good_pcs <- setdiff(pcs, bad_pcs)
message("Excluded: ", paste(bad_pcs, collapse = ", "),
        " | Kept: ", paste(good_pcs, collapse = ", "))

stopifnot(length(good_pcs) >= 5)     # stop if fewer than 5 mPCs pass
good_pcs <- good_pcs[1:5]

final_mpcs_c <- mpcs_c[, c("#IID", good_pcs), with = FALSE]
saveRDS(final_mpcs_c, "db/c/final_mpcs_c.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----

