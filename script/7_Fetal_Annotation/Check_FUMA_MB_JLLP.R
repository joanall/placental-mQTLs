#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2026
#==============================================================================#

# [DESCRIPTION]: Checks why Mariona's FUMA job for the fetal mQTL SNPs (job
# 753784) finished, while Joana's (job 790580, same 159,047 SNPs, same
# settings) stopped with ERROR:timeout after 8 h of running time. The title of
# Mariona's job ("pace_mqtl_cp_sug_ex.chr6") suggested she had removed chr6 or
# MHC SNPs from her input.
#
# Checked:
#   1. Mariona's FUMA input: number of SNPs, chr6 SNPs, SNPs with P = 0
#   2. Mariona's FUMA output: whether chr6 SNPs, inside and outside the MHC,
#      were annotated
#
# CONCLUSION:
# - Mariona did not remove any SNPs: her input has all 159,047 SNPs, including
#   15,461 on chr6, and chr6 SNPs outside and inside the MHC were annotated.
#   "ex.chr6" in her job title refers to the MHC exclusion option (exMHC = 1,
#   MHCopt = annot), which Joana's job also used.
# - Same input and same settings, so the timeout is most likely due to server
#   load: FUMA's 8 h limit is on running time, and running time depends on
#   how busy the shared server is.
# - Decision: split Joana's (mine) fetal input into 4 jobs by chromosome
#   (1_Prepare_FUMA_Input_Fetal.R). LD, independent SNPs, lead SNPs and loci
#   are defined within chromosomes, so results are equivalent to one job,
#   except that locus numbers restart in each job (renumbered in script 3).
# - MHC SNPs are NOT removed from the input: 1,021 of Mariona's input SNPs in
#   chr6:28,477,797-33,448,354 were annotated, so FUMA's excluded region is
#   narrower and removing SNPs could lose annotation.
# - Both runs had 409 SNPs with P = 0 (P below what GWAMA can store), which
#   FUMA skips. In Joana's new input they are set to 1e-300. TO TELL MARIONA:
#   her fetal run lost these 409 SNPs, the most significant ones.

# # Difference with Mariona's run (job 753784, see Check_FUMA_Fetal_MB_JLLP.R):
#   - Same 159,047 SNPs and settings (1000G ALL). Her run lost the 409 SNPs with
#     P = 0 and did not cap the other P < 1e-300 (script 1)
#   - She merged FUMA to our SNPs by chr and pos, which duplicated 16 mQTLs at
#     positions with two SNPs; here SNPs are matched by uniqID (chr:pos:alleles)
#   - Counts (Joana / Mariona): annotated SNPs 154,412 / 154,003; independent SNPs
#     13,005 / 16,512; lead SNPs 3,303 / 3,863; loci 1,164 / 1,172; manual SNPs
#     4,635 / 5,044; manual loci 158 / 166
#   - Loci are almost the same; independent and lead SNPs differ because FUMA
#     selects them greedily from the smallest P, and the strongest SNPs (P = 0 /
#     < 1e-300) are missing in her input and capped in ours
# [INPUT]:
# - Mariona's fetal FUMA input:
#     /PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/fuma/mqtl_cp_sug_pre.fuma.txt.gz
# - Mariona's fetal FUMA output (job 753784), snps.txt:
#     /PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/fuma/FUMA_job753784/
#
# [OUTPUT]: none, checks printed to the console

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
fuma_input_fet_mb_file <- "/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/fuma/mqtl_cp_sug_pre.fuma.txt.gz"
dir_fuma_fet_mb        <- "/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/fuma/FUMA_job753784"

# chr6 window used to look at the MHC (wider than FUMA's excluded region,
# see conclusion)
mhc_start <- 28477797
mhc_end   <- 33448354

#==============================================================================#----
# 1. MARIONA'S FETAL FUMA INPUT                                               #----
#==============================================================================#----
fuma_input_fet_mb <- read.table(gzfile(fuma_input_fet_mb_file), header = TRUE, sep = "\t")

# All SNPs present?
nrow(fuma_input_fet_mb)                            # 159,047: nothing removed

# chr6 SNPs present?
sum(fuma_input_fet_mb$snp_chr == 6)                # 15,461: chr6 not removed
summary(fuma_input_fet_mb$snp_pos[fuma_input_fet_mb$snp_chr == 6])
#   Min.   1st Qu.    Median      Mean   3rd Qu.      Max.
# 408246  29759445  32760249  67990609 100082384 170832770
# (most chr6 SNPs are around the MHC, median 32.8 Mb)

# SNPs with P = 0, skipped by FUMA
sum(fuma_input_fet_mb$pval == 0)                   # 409: same as Joana's input

#==============================================================================#----
# 2. MARIONA'S FETAL FUMA OUTPUT (snps.txt)                                    #----
#==============================================================================#----
snps_all_fet_mb <- as.data.frame(data.table::fread(file.path(dir_fuma_fet_mb, "snps.txt")))
snps_fet_mb     <- snps_all_fet_mb[!is.na(snps_all_fet_mb$gwasP), ]   # input SNPs
nrow(snps_fet_mb)                                  # 154,003

# 2.1 chr6 input SNPs annotated, outside the MHC window
sum(snps_fet_mb$chr == 6)                          # 11,246
sum(snps_fet_mb$chr == 6 & (snps_fet_mb$pos < mhc_start | snps_fet_mb$pos > mhc_end))
# 10,225: chr6 was in her input and annotated

# 2.2 chr6 input SNPs annotated, inside the MHC window
sum(snps_fet_mb$chr == 6 & snps_fet_mb$pos >= mhc_start & snps_fet_mb$pos <= mhc_end)
# 1,021: FUMA's excluded MHC region is narrower than this window

# 2.3 All candidate SNPs (input + reference panel) inside the MHC window
sum(snps_all_fet_mb$chr == 6 & snps_all_fet_mb$pos >= mhc_start & snps_all_fet_mb$pos <= mhc_end)
# 1,966



#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----