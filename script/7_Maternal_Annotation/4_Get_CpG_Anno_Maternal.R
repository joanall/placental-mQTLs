#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Adapted Code From: Itziar Gonzalez (CpG annotation resources and original script)
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: CpG annotation of the suggestive maternal mQTLs (P <= 5e-8 in
# all mothers, m, or paired mothers, mp): the same 66,735 mQTLs whose SNPs were
# annotated with FUMA (scripts 1-3). Each unique CpG is annotated once:
#   1. EPIC annotation (IlluminaHumanMethylationEPICanno.ilm10b4.hg19):
#      position, UCSC RefGene name and group (deduplicated), relation to
#      CpG island (and grouped: Island, Shore, Shelf, OpenSea)
#   2. Overlap with placental genomic features (hg19):
#      - Chromatin states, 15-state model, Roadmap E091 (fetal placenta)
#      - Placental partially methylated domains (PMDs)
#      - Placental imprinted gDMRs (lifted over from hg38 to hg19)
#   3. Flags: CpG in the suggestive m and / or mp mQTLs
# No feature overlap = NA. Plots of these annotations: script 6_Descr_Anno_Maternal.

# [INPUT]:
#   - Characterised mQTLs per meta-analysis (Step 6):
#       results/6_Charact_Meta_mQTLs/mqtl_meta_charact_{m,mp}.rds
#   - Annotation resources (from Itziar), in db/cpg_anno/:
#       FP_15_E091.RData, PMD_placenta.RData, IR_Placenta.RData
#   - liftOver chain db/cpg_anno/hg38ToHg19.over.chain (downloaded if missing)

# [OUTPUT]: results/7_Maternal_Annotation/4_cpg_annot_maternal/cpg_annot_maternal_sug.rds
#   One row per CpG:
#   - cpg: CpG probe ID
#   - cpg_chr, cpg_pos: chromosome and position (hg19)
#   - cpg_gene: UCSC RefGene name(s), deduplicated, separated by ";" ("" = intergenic)
#   - cpg_gene_group: UCSC RefGene group(s) (TSS1500, TSS200, 5'UTR, 1stExon, Body, ExonBnd, 3'UTR)
#   - cpg_island: relation to CpG island (Island, N/S_Shore, N/S_Shelf, OpenSea)
#   - cpg_island_grp: grouped (Island, Shore, Shelf, OpenSea)
#   - cpg_chr_state: chromatin state in fetal placenta (E091, 15-state model)
#   - cpg_pmd: placental PMD overlapped (chr:start:end), NA if none
#   - cpg_gdmr: placental imprinted gDMR overlapped (hg38 chr:start:end), NA if none
#   - cpg_in_m, cpg_in_mp: CpG in the suggestive m / mp mQTLs

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(R.utils)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})

annot_dir <- "db/cpg_anno"
dir_out   <- "results/7_Maternal_Annotation/4_cpg_annot_maternal"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#==============================================================================#----
# Load data                                                                    #----
#==============================================================================#----
mqtl_m  <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_m.rds") # 64,916
mqtl_mp <- readRDS("results/6_Charact_Meta_mQTLs/mqtl_meta_charact_mp.rds") # 60,077

# CpGs of the suggestive maternal mQTLs (same mQTLs as script 1)
cpg_m  <- unique(mqtl_m$cpg[mqtl_m$pval_sug]) # 1,324
cpg_mp <- unique(mqtl_mp$cpg[mqtl_mp$pval_sug]) # 1,195
cpg_all <- sort(union(cpg_m, cpg_mp)) # 1,390
length(cpg_m); length(cpg_mp); length(cpg_all)

# Check: same mQTLs as the FUMA input (script 1)
length(union(mqtl_m$mqtl[mqtl_m$pval_sug], mqtl_mp$mqtl[mqtl_mp$pval_sug]))   # 66,735
stopifnot(!anyNA(cpg_all), all(grepl("^c[gh]", cpg_all)))
sum(grepl("^ch", cpg_all))                         # non-CpG probes (ch.)

#==============================================================================#----
# 1. EPIC annotation                                                           #----
#==============================================================================#----
epic <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
stopifnot(all(cpg_all %in% epic$Name))             # every CpG on the array
epic <- epic[match(cpg_all, epic$Name), ]

# Deduplicate ";"-separated lists ("SULF2;SULF2;SULF2" -> "SULF2")
uniq_list <- function(x) {
  sapply(strsplit(x, ";"), function(v) paste(unique(v[v != ""]), collapse = ";"))
}

cpg_annot <- data.frame(cpg            = cpg_all,
                        cpg_chr        = sub("^chr", "", epic$chr),
                        cpg_pos        = epic$pos,
                        cpg_gene       = uniq_list(epic$UCSC_RefGene_Name),
                        cpg_gene_group = uniq_list(epic$UCSC_RefGene_Group),
                        cpg_island     = epic$Relation_to_Island,
                        stringsAsFactors = FALSE)

cpg_annot$cpg_island_grp <- cpg_annot$cpg_island
cpg_annot$cpg_island_grp[cpg_annot$cpg_island %in% c("N_Shore", "S_Shore")] <- "Shore"
cpg_annot$cpg_island_grp[cpg_annot$cpg_island %in% c("N_Shelf", "S_Shelf")] <- "Shelf"

table(cpg_annot$cpg_island_grp)
# Island OpenSea   Shelf   Shore 
# 423     709      83     175

sum(cpg_annot$cpg_gene == "")                      # 326 intergenic CpGs

#==============================================================================#----
# 2. Overlap with placental genomic features                                   #----
#==============================================================================#----
cpg_gr <- GRanges(seqnames = paste0("chr", cpg_annot$cpg_chr),
                  ranges   = IRanges(start = cpg_annot$cpg_pos, width = 1))

# Label(s) of the features each CpG overlaps (NA if none), aligned with gr
annotate_overlap <- function(gr, ref, labels) {
  seqlevelsStyle(gr) <- seqlevelsStyle(ref)[1]
  hits <- findOverlaps(gr, ref)
  out  <- rep(NA_character_, length(gr))
  if (length(hits) > 0) {
    val <- tapply(labels[subjectHits(hits)], queryHits(hits),
                  function(x) paste(unique(x), collapse = ";"))
    out[as.integer(names(val))] <- val
  }
  out
}

# 2.1 Chromatin states (E091, fetal placenta; hg19): state = names(FP_15_E091)
load(file.path(annot_dir, "FP_15_E091.RData"))
cpg_annot$cpg_chr_state <- annotate_overlap(cpg_gr, FP_15_E091, names(FP_15_E091))

# 2.2 Placental PMDs (hg19)
load(file.path(annot_dir, "PMD_placenta.RData"))
pmd_gr  <- GRanges(seqnames = PMD_placenta$Chr_PMD,
                   ranges   = IRanges(start = PMD_placenta$Start_PMD, end = PMD_placenta$End_PMD))
pmd_lab <- paste(PMD_placenta$Chr_PMD, PMD_placenta$Start_PMD, PMD_placenta$End_PMD, sep = ":")
cpg_annot$cpg_pmd <- annotate_overlap(cpg_gr, pmd_gr, pmd_lab)

# 2.3 Placental imprinted gDMRs (hg38 -> hg19)
load(file.path(annot_dir, "IR_Placenta.RData"))
ir_gr <- GRanges(seqnames = IR_Placenta$Chr_DMR,
                 ranges   = IRanges(start = IR_Placenta$Start_DMR, end = IR_Placenta$End_DMR))
ir_gr$label <- paste(IR_Placenta$Chr_DMR, IR_Placenta$Start_DMR, IR_Placenta$End_DMR, sep = ":")  # hg38 coordinates
seqlevelsStyle(ir_gr) <- "UCSC"

chain_file <- file.path(annot_dir, "hg38ToHg19.over.chain")
if (!file.exists(chain_file)) {
  chain_gz <- paste0(chain_file, ".gz")
  download.file("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz",
                destfile = chain_gz, quiet = TRUE)
  R.utils::gunzip(chain_gz, overwrite = TRUE)
}
ir_gr19 <- unlist(liftOver(ir_gr, import.chain(chain_file)))
length(ir_gr); length(ir_gr19)                     # 4,985 gDMRs before / 4,971 after liftOver (pieces)
cpg_annot$cpg_gdmr <- annotate_overlap(cpg_gr, ir_gr19, ir_gr19$label)

# Summary
mean(!is.na(cpg_annot$cpg_chr_state))              # should be ~1 (states cover the genome)
head(sort(table(cpg_annot$cpg_chr_state), decreasing = TRUE), 5)
# 1_TssA 15_Quies    7_Enh   5_TxWk     4_Tx 
# 309      288      169      151      113 
sum(!is.na(cpg_annot$cpg_pmd))                     # 247 CpGs in a PMD
sum(!is.na(cpg_annot$cpg_gdmr))                    # 1 CpGs in an imprinted gDMR

#==============================================================================#----
# 3. Set flags and save                                                        #----
#==============================================================================#----
cpg_annot$cpg_in_m  <- cpg_annot$cpg %in% cpg_m
cpg_annot$cpg_in_mp <- cpg_annot$cpg %in% cpg_mp
table(m = cpg_annot$cpg_in_m, mp = cpg_annot$cpg_in_mp)
#           mp
# m       FALSE TRUE
# FALSE     0   66
# TRUE    195 1129
stopifnot(!anyDuplicated(cpg_annot$cpg), nrow(cpg_annot) == length(cpg_all))
saveRDS(cpg_annot, file.path(dir_out, "cpg_annot_maternal_sug.rds"))

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----