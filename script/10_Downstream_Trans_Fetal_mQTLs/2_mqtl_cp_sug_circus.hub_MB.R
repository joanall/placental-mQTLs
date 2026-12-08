##########################
# script characterization fetal mQTLs
# Abril Garrido + Mariona Bustamante
# 20260702
#########################

# run in midori
# srun --job-name "mqtl" --partition=short --mem-per-cpu 100GB --pty bash
# module load lang/R/4.5.2-gfbf-2025b
# R

##########################
# libraries

library(dplyr)
library(tidyr)
library(stringr)
library(data.table)
#install.packages("circlize")
library(circlize)

#########################
# read data for plots

setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")

# suggestive fetal mqtls annotated with fuma and manually
# write.table(x2 , "mqtl_cp_sug_snp.ano.txt", quote=F, sep="\t", row.names=F)
x2<-fread("mqtl_cp_sug_snp.ano.txt")

# bonferroni fetal mqtls annotated with fuma and manually
# write.table(x2.bn, "mqtl_cp_bn_snp.ano.txt", quote=F, sep="\t", row.names=F)
x2_bn<-fread("mqtl_cp_bn_snp.ano.txt")

# indepependent SNPs for suggestive fetal mqtls annotated with fuma 
# write.table(x2.fum_ind , "mqtl_cp_sug_snp.ano.ind.txt", quote=F, sep="\t", row.names=F)
x2.fum_ind<-fread("mqtl_cp_sug_snp.ano.ind.txt")

# indepependent SNPs for bonferroni fetal mqtls annotated with fuma 
# write.table(x2.fum_ind.bn , "mqtl_cp_bn_snp.ano.ind.txt", quote=F, sep="\t", row.names=F)
x2.fum_ind.bn<-fread("mqtl_cp_bn_snp.ano.ind.txt")

# lead SNPs for suggestive fetal mqtls annotated with fuma 
# write.table(x2.fum_lead , "mqtl_cp_sug_snp.ano.lead.txt", quote=F, sep="\t", row.names=F)
x2.fum_lead<-fread("mqtl_cp_sug_snp.ano.lead.txt")

# lead SNPs for bonferroni fetal mqtls annotated with fuma 
# write.table(x2.fum_lead.bn , "mqtl_cp_bn_snp.ano.lead.txt", quote=F, sep="\t", row.names=F)
x2.fum_lead.bn<-fread("mqtl_cp_bn_snp.ano.lead.txt")

# top SNPs (1 single snp per locus_cpg) for suggestive fetal mqtls annotated with fuma and manually
#write.table(x2_top_rep , "mqtl_cp_sug_snp.ano.top.txt", quote=F, sep="\t", row.names=F)
x2_top_rep<-fread("mqtl_cp_sug_snp.ano.top.txt")

# top SNPs (1 single snp per locus_cpg) for bonferroni fetal mqtls annotated with fuma and manually
#write.table(x2_top_rep.bn , "mqtl_cp_bn_snp.ano.top.txt", quote=F, sep="\t", row.names=F)
x2_top_rep.bn<-fread("mqtl_cp_bn_snp.ano.top.txt")



#############################################
# circus plots
###############################################


##########################################
# circus plot at the snp.locus level 
# using BN lead snp (otherwise too many lines)

#setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")

#library(data.table)
#x2.fum_lead.bn<-fread("mqtl_cp_bn_snp.ano.ind.txt")
#dim(x2.fum_lead.bn)#6602
#head(x2.fum_lead.bn)


setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/plots/circus")

# 1. Netejar dades, filtrar autosomes i col·lapsar per 'snp_locus'
plot_df <- x2.fum_lead.bn %>%
  mutate(
    # Convertir coordenades a numèriques
    locus_pos = as.numeric(snp_pos), # Utilitza la posició associada al locus/SNP
    cpg_pos   = as.numeric(cpg_pos),
    
    # Normalitzar noms de cromosomes (afegir 'chr' si cal)
    snp_chr   = ifelse(!startsWith(as.character(snp_chr), "chr"), paste0("chr", snp_chr), as.character(snp_chr)),
    cpg_chr   = ifelse(!startsWith(as.character(cpg_chr), "chr"), paste0("chr", cpg_chr), as.character(cpg_chr)),
    
    # Netejar espais en blanc a mqtl_type
    mqtl_type = trimws(as.character(mqtl_type))
  ) %>%
  # Excloure cromosomes sexuals (X i Y) i mantenir només autosomes 1 a 22
  filter(
    snp_chr %in% paste0("chr", 1:22),
    cpg_chr %in% paste0("chr", 1:22),
    !is.na(locus_pos), 
    !is.na(cpg_pos)
  ) %>%
  # OPCIÓ B: Mantenir un sol registre per cada parella (snp_locus, cpg)
  #distinct(snp_locus, cpg, .keep_all = TRUE) %>%
  
  # Ordenar capes de dibuix: fons -> trans.d, mig -> trans.s, davant -> cis_long
  arrange(factor(mqtl_type, levels = c("trans_d", "trans_s","cis_long")))

# 2. Funció per assignar color segons mqtl_type
get_color <- function(type) {
  switch(type,
         "cis_long" = adjustcolor("dodgerblue3", alpha.f = 0.7), # Blau
         "trans_s"  = adjustcolor("forestgreen", alpha.f = 0.6), # Verd (same chr)
         "trans_d"  = adjustcolor("firebrick2", alpha.f = 0.12), # Vermell transparent (diff chr)
         adjustcolor("grey50", alpha.f = 0.2)
  )
}

# 3. Configurar el motor gràfic sense X11 i guardar en PNG
options(bitmapType = "cairo")
png("Circos_mQTL_bn_lead.fuma.png", width = 3000, height = 3000, res = 300, type = "cairo")

# 4. Inicialitzar paràmetres del Circos Plot
circos.clear()
circos.par(
  gap.after = c(rep(1, 21), 5), # Espaiat per a 22 autosomes
  start.degree = 90
)

# Inicialitzar l'ideograma humà (només autosomes 1-22)
circos.initializeWithIdeogram(
  species = "hg19", 
  chromosome.index = paste0("chr", 1:22)
)

# 5. Dibuixar els enllaços (links)
for (i in 1:nrow(plot_df)) {
  chr_snp <- plot_df$snp_chr[i]
  pos_snp <- plot_df$locus_pos[i]
  
  chr_cpg <- plot_df$cpg_chr[i]
  pos_cpg <- plot_df$cpg_pos[i]
  
  type_val <- plot_df$mqtl_type[i]
  
  link_col <- get_color(type_val)
  link_lwd <- if (type_val == "cis_long") 0.2 else 0.4
  
  circos.link(
    sector.index1 = chr_snp, point1 = pos_snp,
    sector.index2 = chr_cpg, point2 = pos_cpg,
    col = link_col, 
    lwd = link_lwd
  )
}

# 6. Afegir Títol i Llegenda
title("Circos Plot de mQTLs per SNP Locus")

legend(
  "bottomleft", 
  legend = c("cis_long", "trans_s (same chr)", "trans_d (diff chr)"), 
  fill = c(
    adjustcolor("dodgerblue3", alpha.f = 0.8),
    adjustcolor("forestgreen", alpha.f = 0.8),
    adjustcolor("firebrick2", alpha.f = 0.8)
  ), 
  bty = "n", 
  cex = 0.9
)

# Tancar el dispositiu gràfic
circos.clear()
dev.off()



##########################################
# circus plot at the snp.locus level 
# using BN lead snp only trans (otherwise too many lines)

#setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")

#library(data.table)
#x2_lead.bn<-fread("mqtl_cp_bn_snp.ano.ind.txt")
#dim(x2_lead.bn)#56531
#head(x2_lead.bn)

# only trans
x4<-x2.fum_lead.bn[x2.fum_lead.bn$mqtl_type!="cis_long",]
dim(x4)

setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/plots/circus")


# 1. Netejar dades, filtrar autosomes i col·lapsar per 'snp_locus'
plot_df <- x4 %>%
  mutate(
    # Convertir coordenades a numèriques
    locus_pos = as.numeric(snp_pos), # Utilitza la posició associada al locus/SNP
    cpg_pos   = as.numeric(cpg_pos),
    
    # Normalitzar noms de cromosomes (afegir 'chr' si cal)
    snp_chr   = ifelse(!startsWith(as.character(snp_chr), "chr"), paste0("chr", snp_chr), as.character(snp_chr)),
    cpg_chr   = ifelse(!startsWith(as.character(cpg_chr), "chr"), paste0("chr", cpg_chr), as.character(cpg_chr)),
    
    # Netejar espais en blanc a mqtl_type
    mqtl_type = trimws(as.character(mqtl_type))
  ) %>%
  # Excloure cromosomes sexuals (X i Y) i mantenir només autosomes 1 a 22
  filter(
    snp_chr %in% paste0("chr", 1:22),
    cpg_chr %in% paste0("chr", 1:22),
    !is.na(locus_pos), 
    !is.na(cpg_pos)
  ) %>%
  # OPCIÓ B: Mantenir un sol registre per cada parella (snp_locus, cpg)
  #distinct(snp_locus, cpg, .keep_all = TRUE) %>%
  
  # Ordenar capes de dibuix: fons -> trans.d, mig -> trans.s, davant -> cis_long
  arrange(factor(mqtl_type, levels = c("trans_d", "trans_s")))

# 2. Funció per assignar color segons mqtl_type
get_color <- function(type) {
  switch(type,
         #"cis_long" = adjustcolor("dodgerblue3", alpha.f = 0.7), # Blau
         "trans_s"  = adjustcolor("forestgreen", alpha.f = 0.6), # Verd (same chr)
         "trans_d"  = adjustcolor("firebrick2", alpha.f = 0.12), # Vermell transparent (diff chr)
         adjustcolor("grey50", alpha.f = 0.2)
  )
}

# 3. Configurar el motor gràfic sense X11 i guardar en PNG
options(bitmapType = "cairo")
png("Circos_mQTL_bn_lead.fuma_trans.png", width = 3000, height = 3000, res = 300, type = "cairo")

# 4. Inicialitzar paràmetres del Circos Plot
circos.clear()
circos.par(
  gap.after = c(rep(1, 21), 5), # Espaiat per a 22 autosomes
  start.degree = 90
)

# Inicialitzar l'ideograma humà (només autosomes 1-22)
circos.initializeWithIdeogram(
  species = "hg19", 
  chromosome.index = paste0("chr", 1:22)
)

# 5. Dibuixar els enllaços (links)
for (i in 1:nrow(plot_df)) {
  chr_snp <- plot_df$snp_chr[i]
  pos_snp <- plot_df$locus_pos[i]
  
  chr_cpg <- plot_df$cpg_chr[i]
  pos_cpg <- plot_df$cpg_pos[i]
  
  type_val <- plot_df$mqtl_type[i]
  
  link_col <- get_color(type_val)
  link_lwd <- 0.4
  
  circos.link(
    sector.index1 = chr_snp, point1 = pos_snp,
    sector.index2 = chr_cpg, point2 = pos_cpg,
    col = link_col, 
    lwd = link_lwd
  )
}

# 6. Afegir Títol i Llegenda
title("Circos Plot de mQTLs per SNP Locus")

legend(
  "bottomleft", 
  legend = c("cis_long", "trans_s (same chr)", "trans_d (diff chr)"), 
  fill = c(
    #adjustcolor("dodgerblue3", alpha.f = 0.8),
    adjustcolor("forestgreen", alpha.f = 0.8),
    adjustcolor("firebrick2", alpha.f = 0.8)
  ), 
  bty = "n", 
  cex = 0.9
)

# Tancar el dispositiu gràfic
circos.clear()
dev.off()



##########################################
# circus plot at the snp.locus level 
# using BN top snp trans (otherwise too many lines)
# since top snps, this means one snp per locus
# consdierant només els anotats per FUMA

#setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")

#library(data.table)
#x2_top_rep.bn<-fread("mqtl_cp_bn_snp.ano.top.txt")
#dim(x2_top_rep.bn)#19004
#head(x2_top_rep.bn)

x5<-x2_top_rep.bn[x2_top_rep.bn$mqtl_type!="cis_long",]
dim(x5)#16130
head(x5)

length(unique(x5$mqtl))#3788
length(unique(x5$snp))#2125
length(unique(x5$snp_top))#2125
length(unique(x5$snp_locus))#897
length(unique(x5$locus_cpg))#3788


x5$type[x5$mqtl_type=="trans_s"&x5$ano_type=="fuma"]<-"trans_s_f"
x5$type[x5$mqtl_type=="trans_s"&x5$ano_type=="manual"]<-"trans_s_m"
x5$type[x5$mqtl_type=="trans_d"&x5$ano_type=="fuma"]<-"trans_d_f"
x5$type[x5$mqtl_type=="trans_d"&x5$ano_type=="manual"]<-"trans_d_m"
table(x5$type)
#trans_d_f trans_d_m trans_s_f trans_s_m
# 2703       602       414        69


setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/plots/circus")

# 1. Netejar dades, filtrar autosomes i col·lapsar per 'snp_locus'
plot_df <- x5 %>%
  mutate(
    # Convertir coordenades a numèriques
    locus_pos = as.numeric(snp_pos),
    cpg_pos   = as.numeric(cpg_pos),
    
    # Normalitzar noms de cromosomes (afegir 'chr' si cal)
    snp_chr   = ifelse(!startsWith(as.character(snp_chr), "chr"), paste0("chr", snp_chr), as.character(snp_chr)),
    cpg_chr   = ifelse(!startsWith(as.character(cpg_chr), "chr"), paste0("chr", cpg_chr), as.character(cpg_chr)),
    
    # Netejar espais en blanc a type
    type      = trimws(as.character(type))
  ) %>%
  # Excloure cromosomes sexuals (X i Y) i mantenir només autosomes 1 a 22
  filter(
    snp_chr %in% paste0("chr", 1:22),
    cpg_chr %in% paste0("chr", 1:22),
    !is.na(locus_pos), 
    !is.na(cpg_pos)
  ) %>%
  # OPCIÓ B: Mantenir un sol registre per cada parella (snp_locus, cpg)
  # distinct(snp_locus, cpg, .keep_all = TRUE) %>%
  
  # Ordenar capes de dibuix
  arrange(factor(type, levels = c("trans_d_f", "trans_d_m", "trans_s_f", "trans_s_m")))

# 2. Funció per assignar color segons type
get_color <- function(type) {
  switch(type,
         # Trans mateix cromosoma (Verds)
         "trans_s_m" = adjustcolor("palegreen3",  alpha.f = 0.7), # Verd clar (manual)
         "trans_s_f" = adjustcolor("forestgreen", alpha.f = 0.7), # Verd fosc (FUMA)
         
         # Trans diferent cromosoma (Vermells)
         "trans_d_m" = adjustcolor("coral1",     alpha.f = 0.12), # Vermell/Ataronjat clar (manual)
         "trans_d_f" = adjustcolor("firebrick2", alpha.f = 0.12), # Vermell vibrant (FUMA)
         
         # Color per defecte
         adjustcolor("grey50", alpha.f = 0.2)
  )
}

# 3. Configurar el motor gràfic sense X11 i guardar en PNG
options(bitmapType = "cairo")
png("Circos_mQTL_bn_top_trans.png", width = 3000, height = 3000, res = 300, type = "cairo")

# 4. Inicialitzar paràmetres del Circos Plot
circos.clear()
circos.par(
  gap.after = c(rep(1, 21), 5), # Espaiat per a 22 autosomes
  start.degree = 90
)

# Inicialitzar l'ideograma humà (només autosomes 1-22)
circos.initializeWithIdeogram(
  species = "hg19", 
  chromosome.index = paste0("chr", 1:22)
)

# 5. Dibuixar els enllaços (links)
for (i in 1:nrow(plot_df)) {
  chr_snp <- plot_df$snp_chr[i]
  pos_snp <- plot_df$locus_pos[i]
  
  chr_cpg <- plot_df$cpg_chr[i]
  pos_cpg <- plot_df$cpg_pos[i]
  
  type_val <- plot_df$type[i] # ERROR 1 CORREGIT: mqtl_type -> type
  
  link_col <- get_color(type_val)
  link_lwd <- 0.4
  
  circos.link(
    sector.index1 = chr_snp, point1 = pos_snp,
    sector.index2 = chr_cpg, point2 = pos_cpg,
    col = link_col, 
    lwd = link_lwd
  )
}

# 6. Afegir Títol i Llegenda
title("Circos Plot de mQTLs per SNP Locus")

legend(
  "bottomleft", 
  legend = c("trans_s_m (manual)", "trans_s_f (FUMA)", "trans_d_m (manual)", "trans_d_f (FUMA)"), 
  fill = c(
    adjustcolor("palegreen3", alpha.f = 0.8),
    adjustcolor("forestgreen", alpha.f = 0.8),
    adjustcolor("coral1", alpha.f = 0.8),
    adjustcolor("firebrick2", alpha.f = 0.8)
  ), 
  bty = "n", 
  cex = 0.9
)

# ERROR 3 CORREGIT: Tancar netament el gràfic (circos.clear() sobrant eliminat)
dev.off()



#########################################
# identificar master regulators
# among Bonferroni

x2_bn<-x2[x2$pval_bn=="yes",]
dim(x2_bn)

# 1. Obtenir el rànquing de SNPs/Loci amb més CpGs associades
top_hub_snps <- x2_bn %>%
  filter(!is.na(snp_locus)) %>% 
  group_by(snp_locus) %>% 
  summarise(
    n_cpgs = n_distinct(cpg),
    # Guardem també el nom del SNP o SNP lead per identificació ràpida
    snp_lead_id = first(snp_lead), 
    .groups = "drop"
  ) %>% 
  arrange(desc(n_cpgs))

# Visualitzar els SNPs amb més connexions
head(top_hub_snps, 10)


# Identificar top 10
top_10_loci <- head(top_hub_snps$snp_locus, 10)

# Subest de x2 només per a aquests SNPs
x2_hub10 <- x2_bn %>%
  filter(snp_locus %in% top_10_loci)

length(unique(x2_hub10$mqtl))#129833
length(unique(x2_hub10$cpg))#1247
length(unique(x2_hub10$snp))#13000
length(unique(x2_hub10$snp_locus))#10
length(unique(x2_hub10$locus_cpg))#1782
length(unique(x2_hub10$snp_lead))#120
length(unique(x2_hub10$snp_lead))#120
length(unique(x2_hub10$snp_top))#425
table(x2_hub10$ano_type)
#fuma    manual
#119631  10202
table(x2_hub10$mqtl_type)
#cis_long  trans_d  trans_s
# 79833    28999    21001

# Taula resum ampliada per als 10 snp_locus
hub_10_table <- x2_hub10 %>%
  # Assegurar que les coordenades són numèriques per calcular la mida
  mutate(snp_pos = as.numeric(snp_pos)) %>%
  group_by(snp_locus) %>%
  summarise(
    # 1. Informació genòmica del Locus (Cromosoma i Mida en bp)
    snp_chr  = first(snp_chr),
    locus_size_bp = max(snp_pos, na.rm = TRUE) - min(snp_pos, na.rm = TRUE) + 1,
    
    # 2. Nombre de CpGs i loci CpG únics associats
    n_cpgs     = n_distinct(cpg),
    n_cpg_loci = n_distinct(locus_cpg),
    
    # 3. Informació de les variants associades al locus
    n_snps      = n_distinct(snp),
    n_snps_lead = n_distinct(snp_lead),
    n_snps_ind  = n_distinct(snp_ind),
    n_snps_top  = n_distinct(snp_top),
    
    # 4. Desglossament per mqtl_type (CpGs únics per tipus)
    cpgs_cis_long = n_distinct(cpg[mqtl_type == "cis_long"]),
    cpgs_trans_s  = n_distinct(cpg[mqtl_type == "trans_s"]),
    cpgs_trans_d  = n_distinct(cpg[mqtl_type == "trans_d"]),
    
    # 5. Font d'annotació
    n_fuma   = sum(ano_type == "fuma", na.rm = TRUE),
    n_manual = sum(ano_type == "manual", na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  arrange(desc(n_cpgs))

# Convertir i visualitzar com a data.table
hub_10_dt <- as.data.table(hub_10_table)
print(hub_10_dt)

# A tibble: 10 × 9
#snp_locus n_cpgs n_snps snp_leads     cpgs_cis_long cpgs_trans_s cpgs_trans_d
#<chr>      <int>  <int> <chr>                 <int>        <int>        <int>
#1 401          427    749 "rs10478932;…            24           13          390
#2 m131         378     16 ""                        9           13          356
#3 436          199   2161 "rs75865451;…           191            5            7
#4 m139         168   3034 ""                      157            1           10
#5 999          142   3064 "rs7209501; …           126           11            5
#6 m60          121     45 ""                      107            9            5
#7 491           91    355 "rs7778032; …            91            0            0
#8 511           88   3280 "rs4422672; …            69           10           10
#9 525           85    252 "rs6465852; …             0            5           80
#10 644           83     44 "rs10901181;…             0            9          74


# interesting ones:
# 401
# m131
# 525
# 644


setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")
write.table(x2_hub10 , "mqtl_cp_bn_snp.ano_hub10.txt", quote=F, sep="\t", row.names=F)

#######################################
# pathway analysis of cpG genes linked to top hub (snp_locus 401)

# 1. Install & load packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("missMethyl", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"))

library(missMethyl)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

# 2. Define your inputs
# sig_cpgs: Vector of significant CpG IDs (e.g., c("cg00000029", "cg00000292", ...))
# all_cpgs: Vector of ALL CpGs tested after quality control filtering (background)

sig_cpgs<-x2_hub10[x2_hub10$snp_locus=="401", "cpg"]
length(sig_cpgs)#10640
length(unique(sig_cpgs))#427
sig_cpgs.f<-unique(sig_cpgs)
length(unique(sig_cpgs.f))#427

# Retrieve annotation table
anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
# See which genes your CpGs map to
anno[sig_cpgs.f, c("Name", "UCSC_RefGene_Name", "UCSC_RefGene_Group")]


# Run gometh using all EPIC array CpGs as the background universe
go_results <- gometh(
  sig.cpg = sig_cpgs.f,
  collection = "GO",
  array.type = "EPIC",
  plot.bias = FALSE
)

# Display top results
topGSA(go_results, number = 20)

# 4. KEGG Pathway Enrichment Analysis
kegg_results <- gometh(
  sig.cpg = sig_cpgs.f,
  collection = "KEGG",
  array.type = "EPIC",
  plot.bias = FALSE
)

top_kegg <- topGSA(kegg_results, number = 20)




#######################################
# pathway analysis of cpG genes linked to top hub (snp_locus 525)

# 1. Install & load packages

# 2. Define your inputs
# sig_cpgs: Vector of significant CpG IDs (e.g., c("cg00000029", "cg00000292", ...))
# all_cpgs: Vector of ALL CpGs tested after quality control filtering (background)

sig_cpgs<-x2_hub10[x2_hub10$snp_locus=="525", "cpg"]
length(sig_cpgs)#5366
length(unique(sig_cpgs))#85
sig_cpgs.f<-unique(sig_cpgs)
length(unique(sig_cpgs.f))#85

# Retrieve annotation table
anno <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
# See which genes your CpGs map to
anno[sig_cpgs.f, c("Name", "UCSC_RefGene_Name", "UCSC_RefGene_Group")]


# Run gometh using all EPIC array CpGs as the background universe
go_results <- gometh(
  sig.cpg = sig_mapped,
  collection = "GO",
  array.type = "EPIC",
  plot.bias = FALSE
)

# Display top results
topGSA(go_results, number = 20)

# 4. KEGG Pathway Enrichment Analysis
kegg_results <- gometh(
  sig.cpg = sig_cpgs.f,
  collection = "KEGG",
  array.type = "EPIC",
  plot.bias = FALSE
)

top_kegg <- topGSA(kegg_results, number = 20)

########################################################
# get list of CpG-genes for mQTL 401 all

cpg_gene<-x2_hub10[x2_hub10$snp_locus=="401", "cpg_gene"]
length(cpg_gene)

# Crea un nou data.table amb els gens únics
df_gens <- data.table(gene = unique(cpg_gene[, unlist(strsplit(cpg_gene, ";"))]))
head(df_gens)

setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")
write.table(df_gens, "locus.401_cpg.genes.txt", sep="\t", quote=F, row.names=F)

########################################################
# get list of CpG-genes for mQTL 401 without cis_long

cpg_gene<-x2_hub10[x2_hub10$snp_locus=="401" & x2_hub10$mqtl_type!="cis_long", "cpg_gene"]
length(cpg_gene)

# Crea un nou data.table amb els gens únics
df_gens <- data.table(gene = unique(cpg_gene[, unlist(strsplit(cpg_gene, ";"))]))
head(df_gens)

setwd("/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_AG/results/mqtl/mqtl_cp/")
write.table(df_gens, "locus.401_cpg.genes_no.cis.long.txt", sep="\t", quote=F, row.names=F)