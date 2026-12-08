#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026                              
#==============================================================================#

# [DESCRIPTION]: : Using the ID dictionary created by 1_Get_IDs.R, which links the
# genotype and placental DNAm data, this script creates, for each analysis
# subset, (1) a list of sample IDs to filter the PLINK genotype files and
# (2) a filtered dictionary linking each genotyped sample to its placental
# DNAm sample.

# PLINK identifies samples in the .psam file as "FID"_"IID" (also known as
# "bisc_family"_"id_bisc", e.g. 120177_12017711), so all lists are written in
# that format: one ID per line, no header.

# The dictionary FID is missing when the child is not genotyped, so FID2 is
# built from the first 6 digits of id_child (hospital + family), which are
# shared by mother and child. BiSC IDs have 8 digits:
#   2 digits hospital + 4 digits family + 2 digits family member
#   member: 11-13 mother, 21-23 mother's partner, 31 child, 32-33 siblings
#   e.g. 12017711 = mother and 12017731 = child of family 120177

# The filtered dictionaries keep all columns, so each genotyped sample
# (FID_IID) stays linked to the placental DNAm sample (Basename) used as the
# outcome in the models. For mothers, Basename is their child's placenta:
# maternal mQTL models use the child's placental DNAm as outcome.

# [INPUT]:
# -  db/id_dict_pladnam_gwas.rds : ID dictionary from 1_Get_IDs.R
#   (one row per placenta with methylation; id_mother, id_child, CID, MID, MID2, FID, Basename)


# [OUTPUT PLINK FILTERING]: 
# List 1 - Paired mothers (mp): mother-child pairs, both genotyped, child with
#          placental DNAm (N = 427)
#          db/mp/id_list_pladnam_gwas_mp.txt
#
# List 2 - Paired children (cp): same pairs as List 1 (N = 427)
#          db/cp/id_list_pladnam_gwas_cp.txt
#
#
# List 3 - All mothers (m): genotyped mothers whose child has placental DNAm,
#          whether or not the child is genotyped; includes List 1 (N = 527)
#          db/m/id_list_pladnam_gwas_m.txt

#
# List 4 - All genotyped children with placental DNAm, whether or not the
#          mother is genotyped; includes List 2 (N = 463)
#          db/c/id_list_pladnam_gwas_c.txt

# [OUTPUT DNAm FILTERING]: 
# Filtered dictionaries, all dictionary columns plus FID2 and FID_IID:
# Dict 1 - Paired mothers (N = 427):  db/mp/id_dict_pladnam_gwas_mp.txt
# Dict 2 - Paired children (N = 427): db/cp/id_dict_pladnam_gwas_cp.txt
# Dict 3 - All mothers (N = 527):     db/m/id_dict_pladnam_gwas_m.txt
# Dict 4 - All children (N = 463):    db/c/id_dict_pladnam_gwas_c.txt


#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

# Create folders if they don't exist
dir.create("db/mp", recursive = TRUE, showWarnings = FALSE)
dir.create("db/cp", recursive = TRUE, showWarnings = FALSE)
dir.create("db/m",  recursive = TRUE, showWarnings = FALSE)
dir.create("db/c",  recursive = TRUE, showWarnings = FALSE)

# Load IDs dictionary 
ids_dict <- readRDS("db/id_dict_pladnam_gwas.rds")

# Create FID2 (iether form id_child or id_mother)
ids_dict$FID2 <- substr(ids_dict$id_child, 1, 6)

#==============================================================================#----
# Paired mother (mp) (N=427)                                                   #----
#==============================================================================#----

# Get ID mother for mothers with GWAS data and their children with GWAs data too
paired_mums <- ids_dict[!is.na(ids_dict$MID) & !is.na(ids_dict$CID),  ]

# Create a ID for GWAS PLINK (FID_IID)
paired_mums$FID_IID <- paste0(paired_mums$FID2, "_", paired_mums$MID)

# Save as list 
write.table(paired_mums["FID_IID"], 
            "db/mp/id_list_pladnam_gwas_mp.txt", 
            quote=FALSE, 
            row.names=FALSE, 
            col.names=FALSE) 

# Save as dict 
saveRDS(paired_mums, "db/mp/id_dict_pladnam_gwas_mp.rds")

#==============================================================================#----
# Paired children (cp) (N=427)                                                 #----
#==============================================================================#----

# Get ID child for children with GWAS data and their mother with GWAS data too
paired_child <- ids_dict[!is.na(ids_dict$CID) & !is.na(ids_dict$MID),]

# Create a ID for GWAS PLINK (FID_IID)
paired_child$FID_IID <- paste0(paired_child$FID2, "_", paired_child$CID)

# Save as list
write.table(paired_child["FID_IID"], 
            "db/cp/id_list_pladnam_gwas_cp.txt", 
            quote=FALSE, 
            row.names=FALSE, 
            col.names=FALSE) 

# Save as dict  
saveRDS(paired_child, "db/cp/id_dict_pladnam_gwas_cp.rds")


#==============================================================================#----
# All mothers (m) (N=527)                                                      #----
#==============================================================================#----

# Get ID mothers with GWAS data including those mother for whcih children we don't have
# gwas data but we have methylation data 

all_mothers <- ids_dict[!is.na(ids_dict$MID2),] # 527

# Create a ID for GWAS PLINK (FID_IID)
all_mothers$FID_IID <- paste0(all_mothers$FID2, "_", all_mothers$MID2)


# Save as list
write.table(all_mothers['FID_IID'], 
            "db/m/id_list_pladnam_gwas_m.txt", 
            quote=FALSE, 
            row.names=FALSE, 
            col.names=FALSE) 

# Save as dict 
saveRDS(all_mothers, "db/m/id_dict_pladnam_gwas_m.rds")

#==============================================================================#----
# All children (c) (N=463)                                                     #----
#==============================================================================#----

# Get ID children with GWAS data including those children for which we don't
# have maternal genetics 

all_children <- ids_dict[!is.na(ids_dict$CID), ] # 463

# Create a ID for GWAS PLINK (FID_IID)
all_children$FID_IID <- paste0(all_children$FID2, "_", all_children$CID)

# Save as list
write.table(all_children['FID_IID'], 
            "db/c/id_list_pladnam_gwas_c.txt", 
            quote=FALSE, 
            row.names=FALSE, 
            col.names=FALSE) 

# Save as dict 
saveRDS(all_children, "db/c/id_dict_pladnam_gwas_c.rds")

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----