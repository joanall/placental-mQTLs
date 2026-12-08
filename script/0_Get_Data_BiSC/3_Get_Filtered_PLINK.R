#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: The BiSC PLINK 2 genotype files contain the whole study sample.
# This script filters them into the four subsets used in the mQTL analyses,
# using the ID lists created by 2_Get_IDs_to_filter_PLINK.R.
#
# Variant IDs are renamed with --set-all-var-ids "@:#:$r_$a" to
# chr:pos:REF_ALT (e.g. 1:752721:A_G). Keeping both alleles in the ID is
# needed to harmonize with the other cohort later: this format matches the
# TensorQTL output and the HRC CPAID used in EasyQC, where an alphabetically
# ordered ID is created for the cross-cohort merge.
#
# TensorQTL reads the filtered .pgen/.pvar/.psam directly (pgen.PgenReader),
# so no text export is needed. Genotypes are loaded as ALT allele dosages
# (0-2), so the effect allele in the mQTL results is ALT:
#   REF/REF = 0, REF/ALT = 1, ALT/ALT = 2 (imputed SNPs: values between 0 and 2)


# [INPUT]:
# - GWAS PLINK files (bed/bim/fam) in gwas_dir. PLINK2- pgen/psam/pvar (mine)
# - List IDs susbets to be filtered: 
#   - Paired mother (N=427): db/mp/id_list_pladnam_gwas_mp.txt
#   - Paired children (N=427): db/cp/id_list_pladnam_gwas_cp.txt
#   - All mother (N=427): db/m/id_list_pladnam_gwas_m.txt
#   - All children (N=427): db/c/id_list_pladnam_gwas_c.txt

# - Paired children (cp) (N = 427) - db/xp/id_list_pladnam_gwas_cp.txt
# - All mothers (m) (N = 527) - db/mp/id_list_pladnam_gwas_mp.txt
# - All children (c)(N = 463) -  db/c/ids_child_meth_gwas.txt

# [OUTPUT]: 
# Filtered PLINK subsets (PLINK1 - bed/bim/fam or PLINK2- pgen/psam/pvar (mine)) one for each "sample": 
#       1) paired_mum_meth_gwas
#       2) paired_child_meth_gwas
#       2) mum_meth_gwas
#       3) child_meth_gwas

#==============================================================================#----
# SET UP PLINK                                                                 #----
#==============================================================================#----
# To install PLINK follow this steps: 
# 1) Download zip file from: https://www.cog-genomics.org/plink/2.0/ --> Lunuz AVX2 Intel 
# 2) Manually move the zip file from Downloads to Desktop
# 3) Open Mobaxterm - it opens in Desktop (if ls we see plink.zip is there)
# 4) Unzip file : unzip plink2_linux_avx2_20251115.zip
# 5) Set permissions: chmod +x plink2
# 6) Create a bin folder: mkdir -p ~/bin
# 7) Move plink to bin folder: mv plink2 ~/bin
# 8) Open R.environ file with nano:  nano ~/.Renviron
# 9) It opens a file in which we write the path to bin to Renviron finds it: 
#PATH="/home/isglobal.lan/jllaurado/bin:${PATH}"
# Ctrl + O (save) + click enter + Ctrl + X (exit)
# 10) Check it's done: cat ~/.Renivron
# 11) Restart Rsession
# 12) In your Rsession console: system('which plink2') or 'system('plink2 --help')


# Now that we have PLINK installed we can run it and filter our data. To do so: 
# 1) Call PLINK and filter by IDs --> new plink files filtered
# 2) Export the filtered subsets into raw format
# 3) Transform raw format into tsv format

# We want the filtered GWAS data into a .tsv format, that is: 
# - rows = individuals
# - columns = SNP genotypes (0/1/2 dosage or similar)
# - FID/IID columns

# Note: We can 1-2 steps together, instead of "make pgen" we can directly put "export A". 
# But this way we have the pgen file if we need them for other analysis 

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

# Base GWAS folder (with gwas imputed data)
gwas_dir <-  "/PROJECTES/BISC_OMICS/data_final/gwas/mother_child_father/gsa_qc_all_20250710/imp_hrc1.1.s_yci_all/post_imp_r08_maf005_hwe005"
gwas_prefix <-  "BISC_GWAS_hrc1.1.s_r8_maf0.05_hwe0.05_yci_all"
plink_input <- file.path(gwas_dir, gwas_prefix)
working_dir <- getwd()
path_to_plink <- Sys.which("plink2") 

# ID lists from Script 2
subset_mp <- file.path(working_dir, "db/mp/id_list_pladnam_gwas_mp.txt")
subset_cp <- file.path(working_dir, "db/cp/id_list_pladnam_gwas_cp.txt")
subset_m  <- file.path(working_dir, "db/m/id_list_pladnam_gwas_m.txt")
subset_c  <- file.path(working_dir, "db/c/id_list_pladnam_gwas_c.txt")

# Output prefixes, one folder per subset
output_mp <- file.path(working_dir, "db/mp", paste0(gwas_prefix, "_mp"))
output_cp <- file.path(working_dir, "db/cp", paste0(gwas_prefix, "_cp"))
output_m  <- file.path(working_dir, "db/m",  paste0(gwas_prefix, "_m"))
output_c  <- file.path(working_dir, "db/c",  paste0(gwas_prefix, "_c"))

#==============================================================================#----
# Filter PLINK                                                                 #----
#==============================================================================#----
# Filter paired mums (N=427)
system2(path_to_plink, args = c(
  "--pfile", plink_input,
  "--keep", subset_mp,
  "--set-all-var-ids", "@:#:\\$r_\\$a",
  "--rm-dup", "exclude-all",
  "--make-pgen",
  "--out", output_mp
))

# Filter paired children (N=427)  
system2(path_to_plink, args = c(
  "--pfile", plink_input, 
  "--keep", subset_cp,
  "--set-all-var-ids", "@:#:\\$r_\\$a",
  "--rm-dup", "exclude-all",
  "--make-pgen", 
  "--out", output_cp
))


# Filter all mothers (N=527) 
system2(path_to_plink, args = c(
  "--pfile", plink_input, 
  "--keep", subset_m,
  "--set-all-var-ids", "@:#:\\$r_\\$a",
  "--rm-dup", "exclude-all",
  "--make-pgen", 
  "--out", output_m
))

# Filter all children (N=463) 
system2(path_to_plink, args = c(
  "--pfile", plink_input, 
  "--keep", subset_c,
  "--set-all-var-ids", "@:#:\\$r_\\$a",
  "--rm-dup", "exclude-all",
  "--make-pgen", 
  "--out", output_c
))

#==============================================================================#----
# Checks                                                                       #----
#==============================================================================#----
psam_mp <- read.table(paste0(output_mp, ".psam"), header = FALSE, comment.char = "#")
psam_cp <- read.table(paste0(output_cp, ".psam"), header = FALSE, comment.char = "#")
psam_m  <- read.table(paste0(output_m,  ".psam"), header = FALSE, comment.char = "#")
psam_c  <- read.table(paste0(output_c,  ".psam"), header = FALSE, comment.char = "#")


#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----