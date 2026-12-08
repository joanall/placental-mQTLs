#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Adapted Code From: Itziar Gonzalez, Nora Fernandez
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: Meta-analyses the BiSC and INMA mQTL results with GWAMA
# (Genome-Wide Association Meta Analysis), using fixed-effects inverse-variance
# weighting for quantitative traits (-qt). For each meta-analysis, a file list
# with the two study files is written first, then GWAMA is run.
#
# Meta-analyses (as in the analysis plan):
#   mp: BiSC paired mothers  + INMA paired mothers
#   cp: BiSC paired children + INMA paired children
#   m:  BiSC all mothers     + INMA paired mothers (all INMA mothers are paired)
#
# GWAMA: https://genomics.ut.ee/en/tools
# Citation: Magi R, Morris AP. GWAMA: software for genome-wide association
# meta-analysis. BMC Bioinformatics 2010, 11:288.
#
# [INPUT]: GWAMA study files from the formatting script, per meta-analysis:
#   results/5_Meta_mQTLs/{mp,cp,m}/bisc_mQTLs_gwamaf_{mp,cp,m}.txt
#   results/5_Meta_mQTLs/{mp,cp,m}/inma_mQTLs_gwamaf_{mp,cp,m}.txt
#
# [OUTPUT]: per meta-analysis, in results/5_Meta_mQTLs/{mp,cp,m}/:
# - gwama_filelist_*.txt -> list of the two study files (created here)
# - mqtl_meta_*.out -> meta-analysis results
# - mqtl_meta_*.rds -> meta-analysis results readable format as data.frame
# - mqtl_meta_*.log.out -> run log
# - mqtl_meta_*.err.out -> markers excluded, with reason
# - mqtl_meta_*.gc.out -> genomic control lambda per study
# - XXXXXX

# [HOW TO INSTALL GWAMA] (once, in bash):
#   conda activate mqtl_env
#   conda install -c bioconda -c conda-forge gwama
#   which GWAMA                      
# Additional it to .Renviron 
# PATH="/home/isglobal.lan/jllaurado/bin:/home/isglobal.lan/jllaurado/.conda/envs/mqtl_env/bin:${PATH}"
# Then use - Sys.which("GWAMA")
#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
path_to_gwama <- "/home/isglobal.lan/jllaurado/.conda/envs/mqtl_env/bin/GWAMA"
stopifnot(nzchar(path_to_gwama))     # GWAMA found in the active environment

#==============================================================================#----
# Paired mothers (mp): BiSC mp + INMA paired mothers                           #----
#==============================================================================#----

# 1. File list for GWAMA
study_files_mp <- c("results/5_Meta_mQTLs/mp/bisc_mQTLs_gwamaf_mp.txt",
                    "results/5_Meta_mQTLs/mp/inma_mQTLs_gwamaf_mp.txt")
stopifnot(file.exists(study_files_mp))
filelist_mp <- "results/5_Meta_mQTLs/mp/gwama_filelist_mp.txt"
writeLines(study_files_mp, filelist_mp)

# 2. Run GWAMA
system2(path_to_gwama, args = c(
  "--filelist", filelist_mp,
  "--output",   "results/5_Meta_mQTLs/mp/mqtl_meta_mp",
  "-qt"
))

# 3. Read GWAMA results and save as .rds
gwama_out_mp <- "results/5_Meta_mQTLs/mp/mqtl_meta_mp.out"
stopifnot(file.exists(gwama_out_mp))      
meta_mp <- as.data.frame(data.table::fread(gwama_out_mp)) # 65,777,226 
meta_mp <- meta_mp[meta_mp$n_studies == 2, ] # 60,077 
saveRDS(meta_mp, sub("\\.out$", ".rds", gwama_out_mp))

# Alternative: 
# 3. Compress GWAMA results (readable later with fread)
# system2("gzip", args = c("-k", "results/5_Meta_mQTLs/mp/mqtl_meta_mp.out"))


#==============================================================================#----
# Paired children (cp): BiSC cp + INMA paired children                         #----
#==============================================================================#----
# 1. File list for GWAMA
study_files_cp <- c("results/5_Meta_mQTLs/cp/bisc_mQTLs_gwamaf_cp.txt",
                    "results/5_Meta_mQTLs/cp/inma_mQTLs_gwamaf_cp.txt")
stopifnot(file.exists(study_files_cp))
filelist_cp <- "results/5_Meta_mQTLs/cp/gwama_filelist_cp.txt"
writeLines(study_files_cp, filelist_cp)

# 2. Run GWAMA
system2(path_to_gwama, args = c(
  "--filelist", filelist_cp,
  "--output",   "results/5_Meta_mQTLs/cp/mqtl_meta_cp",
  "-qt"
))

# 3. Read GWAMA results, keep only n_stuides = 2 and save as .rds
gwama_out_cp <- "results/5_Meta_mQTLs/cp/mqtl_meta_cp.out"
stopifnot(file.exists(gwama_out_cp))
meta_cp <- as.data.frame(data.table::fread(gwama_out_cp)) # 67,558,850
meta_cp <- meta_cp[meta_cp$n_studies == 2, ] # 483,495
saveRDS(meta_cp, sub("\\.out$", ".rds", gwama_out_cp))

#==============================================================================#----
# All mothers (m): BiSC m + INMA paired mothers (all INMA mothers are paired)  #----
#==============================================================================#----

# 1. File list for GWAMA
study_files_m <- c("results/5_Meta_mQTLs/m/bisc_mQTLs_gwamaf_m.txt",
                   "results/5_Meta_mQTLs/m/inma_mQTLs_gwamaf_m.txt")
stopifnot(file.exists(study_files_m))
filelist_m <- "results/5_Meta_mQTLs/m/gwama_filelist_m.txt"
writeLines(study_files_m, filelist_m)

# 2. Run GWAMA
system2(path_to_gwama, args = c(
  "--filelist", filelist_m,
  "--output",   "results/5_Meta_mQTLs/m/mqtl_meta_m",
  "-qt"
))

# 3. Read GWAMA results keep only meta-analyze mQTLs (n_studies = 2)and save as .rds
gwama_out_m <- "results/5_Meta_mQTLs/m/mqtl_meta_m.out"
stopifnot(file.exists(gwama_out_m))
meta_m <- as.data.frame(data.table::fread(gwama_out_m)) # 65,682,627
meta_m <- meta_m[meta_m$n_studies == 2, ] # 64,916
saveRDS(meta_m, sub("\\.out$", ".rds", gwama_out_m))

#==============================================================================#----
# To share files zip them .gz                                                  #----
#==============================================================================#----

# gzip -c results/GWAMA/paired_mother/mqtl_meta_paired_mother.rds > results/GWAMA/paired_mother/mqtl_meta_paired_mother.rds.gz
# gzip -c results/GWAMA/paired_children/mqtl_meta_paired_children.rds > results/GWAMA/paired_children/mqtl_meta_paired_children.rds.gz
# gzip -c results/GWAMA/all_mother/mqtl_meta_all_mother.rds > results/GWAMA/all_mother/mqtl_meta_all_mother.rds.gz
# 


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----