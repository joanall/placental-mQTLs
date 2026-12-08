#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Code Author: Joana Llauradó, Mariona Bustamante
# Contact: joana.llaurado@isglobal.org
# Created: November 2025, Updated September 2026c                              
#==============================================================================#

# [DESCRIPTION]:  BiSC uses different identifiers for genotype data, placental
# DNAm data and questionnaire data. This script builds a dictionary linking them. 
# The dictionary is matched on children with placental DNAm, since placental DNAm 
# is the outcome of every mQTL model. Three data sources are linked:
# - Maternal genotypes, from blood.
# - Child genotypes, from cord blood.
# - Child DNAm, from placenta.


# [INPUT]: 
#  - "/PROJECTES/BISC_OMICS/data_final/gwas/mother_child_father/gsa_qc_all_20250710/BISC_GWAS_metadata_final_20250910.xlsx"
#     - Tibble dataframe with 1645 x 104 vars. 
#     - Rows: Each row is a participant (child, mother, father). 
#     - Columns have information on IDs, family relations-ships or general covariables. 
#  - "/PROJECTES/BISC_OMICS/data_final/methyl/child/0y/placenta_EPIC_QCPACE_20220823/BISC_Pla_MethylEPIC_Preprocessed_20231115.RData"
#     - missMethyl ProcessedObecjt with differnt slots dataframes stored

# [OUTPUT]:
# - "db/ids_dict_meth_short_version.rds" 
#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----

# Load libraries
library(data.table)
library(readxl)
library(minfi)


#==============================================================================#----
# PHENOTYPE DATA                                                               #----
#==============================================================================#----

pheno_path <- "/PROJECTES/BISC_OMICS/data_final/gwas/mother_child_father/gsa_qc_all_20250710/BISC_GWAS_metadata_final_20250910.xlsx"
pheno_data <- readxl::read_excel(pheno_path)

head(pheno_data) # 1645 x 104 vars 
# A tibble: 6 × 104
#   IID      FID    id_lab2     PID     MID fam_member fam_subject sex   sample_type 
#   <chr>    <chr>  <chr>     <dbl>   <dbl> <chr>      <chr>       <chr> <chr>         
# 1 10000111 100001 BISC_114…    NA NA      11         mother      Girl  DNA_blood   
# 2 10000131 100001 BISC_0373    NA  1.00e7 31         child       Boy   DNA_cord.b…   
# 3 10000211 100002 BISC_0703    NA NA      11         mother      Girl  DNA_blood     
# 4 10000311 100003 BISC_0953    NA NA      11         mother      Girl  DNA_blood   
# 5 10000331 100003 BISC_0095    NA  1.00e7 31         child       Girl  DNA_cord.b… 
# 6 10000511 100005 BISC_1519    NA NA      11         mother      Girl  DNA_blood   

# "IID" - individual ID, each invidiual either child, mother or father has an IID                     
# "FID" - all individuals will have a family ID, it is based on questionaire
# "PID" - father ID - those children for which we the father has gwas data and are biologically related will have a PID assigned
# "MID" - mother ID - those children for which we the mother has gwas data and are biologically related will have a MID assigned                      

# Get Sample Size Pheno data----------------------------------------------------

# Note: this is just a check for me, we already know this filters from Esther (she made the GWAS QC)
# Count total samples with GWAS data
nrow(pheno_data) # 1,645
# Pheno data (from gwas qc) = 1,645 / 944 mothers / 662 children / 39 children 
n_mother <- sum(pheno_data$fam_subject == "mother") # 944
n_child <- sum(pheno_data$fam_subject == "child") # 662
n_father <- sum(pheno_data$fam_subject == "father") # 39
cat("N total:", nrow(pheno_data), "N mothers:", n_mother, 
    "N child:", n_child, "N fathers:", n_father) 

# Get pairing - gwas -----------------------------------------------------------
# Pairs: mother-child, father-child, mother-father-child
# A mother is anyone whose IID appears in someone else’s MID.
# A father is anyone whose IID appears in someone else’s PID.
# A child is anyone who has a non-missing MID or PID. (trio)

n_mother_child <- sum(!is.na(pheno_data$IID) & pheno_data$IID %in% pheno_data$MID) # 614
n_father_child <- sum(!is.na(pheno_data$IID) & pheno_data$IID %in% pheno_data$PID) # 36
n_mother_father_child <- sum(!is.na(pheno_data$MID) & !is.na(pheno_data$PID) &
                               pheno_data$MID %in% pheno_data$IID &
                               pheno_data$PID %in% pheno_data$IID, 
                             na.rm = TRUE) # 34
cat("GWAS PAIRS\n", 
    "N mother-child:", n_mother_child, 
    "N father-child:", n_father_child, 
    "N mother-father-child:", n_mother_father_child) 
# Pairs 614 mother-child pairs, 36 father-child pairs, and 34 mother-father-child pairs

#==============================================================================#----
# METHYLATION DATA                                                             #----
#==============================================================================#---
meth_path <- "/PROJECTES/BISC_OMICS/data_final/methyl/child/0y/placenta_EPIC_QCPACE_20220823/BISC_Pla_MethylEPIC_Preprocessed_20231115.RData"
load(meth_path) #named object processedOut

#==============================================================================#----
# INTERSECTION METHYLATION  & GWAS DATA                                        #----
#==============================================================================#----
# IID = individual IID / FID = family ID / PID = father ID / MID = mother ID
# IID and MID comes from GWAS, therefore we may have a mother or child for which we don't have
# GWAS or are not biological, so we might have mother with gwas and "dnam" but the children 
# not having plaDNAm 

#  Get methylation IDs  
ids_meth <- data.frame(processedOut$mset@colData@listData)
ids_meth <- ids_meth[,c('id_child', 'Basename', 'id_participant.c', 'id_lab', 'id_mother')]

# Add child id - if child has gwas data id_child will appear in IID column
ids_meth$CID <- pheno_data$IID[match(ids_meth$id_child, pheno_data$IID)]

# Add mother id - we can have 2 ids, MID derives from gwas data, then mothers and child with gwas
# or MID2, which comes from IID, so mother may have gwas but not child 
ids_meth$MID <- pheno_data$MID[match(ids_meth$id_child, pheno_data$IID)] # 428
ids_meth$MID2 <- pheno_data$IID[match(ids_meth$id_mother, pheno_data$IID)] # 528 
# Add ID family
ids_meth$FID <- pheno_data$FID[match(ids_meth$id_child, pheno_data$IID)]
# Add ID father 
ids_meth$PID <- pheno_data$PID[match(ids_meth$id_child, pheno_data$IID)]
# Add Fam_subject 
ids_meth$fam_subject <- pheno_data$fam_subject[match(ids_meth$id_child, pheno_data$IID)]
ids_meth[1:10,]
#saveRDS(ids_meth, "db/ids_dict_meth.rds")

#==============================================================================#----
# BUILT DICTIONARY IDs                                                         #----
#==============================================================================#----
# Building up dictionary 
# Subset IDs of interest 
ids_dict <- ids_meth[,c('id_child', 'id_mother', 'CID', 'MID', 'MID2', 'FID','PID', 'fam_subject', 'Basename')]

# 12017711 = 2 dig = hospital + 4 dig family + 2 dig mother 
# 11, 12, 13 mother
# 31 one child, 32, 33 more than one child 
# 21,22,23 partner of the mother 

# EXAMPLE CASES:
# id_child            Basename id_participant.c   id_lab id_mother      CID      MID     MID2    FID PID fam_subject
# 12017731 206116800107_R07C01    BISC_12017731 FV11_168  12017711 12017731 12017711 12017711 120177  NA       child -> child and mother with both gwas and meth data
# 12014131 206116800144_R02C01    BISC_12014131  FV11_22  12014111     <NA>       NA 12014111   <NA>  NA        <NA> -> child gwas + DNAm, mum DNAm not gwas 
# 10017131 206116790112_R01C01    BISC_10017131 FV11_195  10017111 10017131       NA 10017111 100171  NA       child -> child DNAm, moter DNAm and gwas 
# 12015531 206119350019_R05C01    BISC_12015531 FV11_332  12015511     <NA>       NA     <NA>   <NA>  NA        <NA> -> child with DNAm, mother DNAm, none gwas


# Total Child with methylation N = 565
sum(is.na(ids_dict$CID))    # 102  (children with meth but NO GWAS)
565 - sum(is.na(ids_dict$CID)) # 463  (children with meth + GWAS)

sum(is.na(ids_dict$MID))    # 138  (child has meth, mother has NO GWAS)
565 - sum(is.na(ids_dict$MID)) # 427  (child and mother have DNAm and GWAS)

sum(is.na(ids_dict$MID2)) # 38
565 - sum(is.na(ids_dict$MID2)) # 527 child has meth not gwas, mom has both 

# GWAS Samples: 1,645 samples / 662 children / 944 mothers / 39 fathers 
# GWAS Pairs 614 mother-child pairs, 36 father-child pairs, and 34 mother-father-child pairs.
# METH Samples: 565 samples / 463 children / 527 "mothers"  
# METH Pairs: 427 mother-child pairs 

# SUMMARY TABLE: 
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- -- --- 
# Case                        child       mother       father     total     
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- -- --- 
# N GWAS                  |   662          944          39        1645   
# N Meth                  |   565          565                     565
#                         |             (from child)
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- -- ---  
# Child with meth + gwas  |   463                                         collected coord blood + placenta   
# Mom with meth + not gwas|               138                             not blood from mother
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- -- --- 
# Child  meth + not gwas  |   102                                         collected  placenta (not coord blood)
# Mom with meth + gwas    |               527                             collected blood from mother
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- -- --- 
# Child with meth + gwas  |   427                                         collected coord blood + placenta
# Mom with meth + gwas    |               427                             collected blood from mother
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- -- --- 

saveRDS(ids_dict, "db/id_dict_pladnam_gwas.rds")



#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
