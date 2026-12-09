#==============================================================================#
# Title: Fetal trans and maternal placental DNA methylation quantitative trait loci (mQTLs)
# Maintainer: Joana Llauradó
# Contact: joana.llaurado@isglobal.org
# Created: December 2026
#==============================================================================#

# [DESCRIPTION]: Published EWAS associations of the CpGs of the true maternal
# mQTLs, from the EWAS Catalog (http://www.ewascatalog.org).
#   - CpGs: true maternal in S0 (the largest set, which contains the CpGs of
#     S1-S4), with one TRUE/FALSE column per scenario (final = S4)
#   - Query: one CpG at a time with the ewascatalog R package (MRCIEU), or the
#     full catalog download if the website cannot be reached (ewascat_source)
#   - The catalog stores associations with P < 1e-4; associations with
#     P < 1e-7 are flagged as strong (p_ewas)
#   - Keyword flags on the trait: pregnancy / birth outcomes, maternal
#     exposures, body size / metabolism; and tissue flags (placenta, cord blood)
# A CpG listed for a trait does not mean the trait acts through the maternal
# genotype: these CpGs are also influenced by maternal genetics, which can
# confound EWAS of maternal exposures.

# [INPUT]:
#   - results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds (step 8, script 9)
#   - EWAS Catalog: ewascatalog R package (devtools::install_github("MRCIEU/ewascatalog-r"))
#     or, with ewascat_source = "download", the files from the catalog website
#     (Download page) saved in db/ewascatalog/: ewascatalog-results.txt.gz and
#     ewascatalog-studies.txt.gz

# [OUTPUT]: in results/9_Downstream_True_Maternal/5_ewas_catalog/:
#   - ewas_catalog_true_maternal.xlsx, sheets:
#       assoc  : one row per CpG x published association
#       cpg    : one row per CpG (N associations, N strong, traits, flags, scenarios)
#       trait  : one row per trait (N CpGs, CpGs, tissues)
#   - ewas_catalog_cpg_traits.png : N strong associations per CpG and trait group

#==============================================================================#----
# SET UP                                                                       #----
#==============================================================================#----
source("script/00_template_plot.R")                # col_mat, save_plot()
suppressPackageStartupMessages(library(ggplot2))

dir_out <- "results/9_Downstream_True_Maternal/5_ewas_catalog"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

ewascat_source <- "api"     # "api" (ewascatalog package) or "download" (files in db/ewascatalog/)
p_ewas         <- 1e-7      # strong association

#==============================================================================#----
# Load data: CpGs per scenario                                                 #----
#==============================================================================#----
res <- readRDS("results/8_Maternal_mQTLs/meta_lm_cand_mat_mQTLs_scenarios.rds")
scen_cols  <- grep("^origin_S[0-9]", colnames(res), value = TRUE)
scen_names <- sub("^origin_", "", scen_cols)

cpg_tab <- data.frame(CpG = sort(unique(res$CpG[res[[scen_cols[1]]] == "maternal"])))   # S0
for (i in seq_along(scen_cols)) {
  cpg_tab[[scen_names[i]]] <- cpg_tab$CpG %in% res$CpG[res[[scen_cols[i]]] == "maternal"]
}
# Check: S0 contains the CpGs of every other scenario
stopifnot(all(sapply(scen_cols, function(cl) all(res$CpG[res[[cl]] == "maternal"] %in% cpg_tab$CpG))))
colSums(cpg_tab[, scen_names])                     # CpGs per scenario

# CpG gene (EPIC annotation, from step 8)
cpg_tab$cpg_gene <- res$cpg_gene[match(cpg_tab$CpG, res$CpG)]

#==============================================================================#----
# 1. Query the EWAS Catalog                                                    #----
#==============================================================================#----
# Standard columns, whatever the source: names are matched case-insensitively
pick_col <- function(df, pattern) {
  hit <- grep(pattern, colnames(df), ignore.case = TRUE, value = TRUE)
  if (length(hit) == 0) NA_character_ else hit[1]
}
standardise <- function(df) {
  cols <- c(cpg = "^cpg$", trait = "^trait$", tissue = "^tissue$", p = "^p$",
            beta = "^beta$", n = "^n$", pmid = "^pmid$", author = "^author$", study = "^studyid$")
  out <- as.data.frame(lapply(cols, function(pt) {
    cl <- pick_col(df, pt)
    if (is.na(cl)) rep(NA, nrow(df)) else df[[cl]]
  }), stringsAsFactors = FALSE)
  if (all(is.na(out$cpg)) || all(is.na(out$trait)) || all(is.na(out$p))) {
    stop("Unexpected EWAS Catalog columns: ", paste(colnames(df), collapse = ", "))
  }
  out$p <- as.numeric(out$p)
  out
}

if (ewascat_source == "api") {
  if (!requireNamespace("ewascatalog", quietly = TRUE)) {
    stop('Install the package: devtools::install_github("MRCIEU/ewascatalog-r"), ',
         'or set ewascat_source <- "download"')
  }
  assoc_list <- vector("list", nrow(cpg_tab))
  for (i in seq_len(nrow(cpg_tab))) {
    r <- tryCatch(ewascatalog::ewascatalog(cpg_tab$CpG[i], "cpg"), error = function(e) NULL)
    if (!is.null(r) && nrow(r) > 0) assoc_list[[i]] <- standardise(r)
    Sys.sleep(0.2)                                 # be gentle with the server
  }
  assoc <- do.call(rbind, assoc_list)
} else {
  ewas_res   <- read.delim(gzfile("db/ewascatalog/ewascatalog-results.txt.gz"), check.names = FALSE)
  ewas_study <- read.delim(gzfile("db/ewascatalog/ewascatalog-studies.txt.gz"), check.names = FALSE)
  ewas_res   <- ewas_res[ewas_res[[pick_col(ewas_res, "^cpg$")]] %in% cpg_tab$CpG, ]
  sid_res    <- pick_col(ewas_res, "^studyid$"); sid_study <- pick_col(ewas_study, "^studyid$")
  ewas_res   <- merge(ewas_res, ewas_study, by.x = sid_res, by.y = sid_study, all.x = TRUE,
                      suffixes = c("", "_study"))
  assoc <- standardise(ewas_res)
}

if (is.null(assoc) || nrow(assoc) == 0) stop("No EWAS Catalog associations returned: check the connection")
assoc <- assoc[assoc$cpg %in% cpg_tab$CpG, ]
nrow(assoc)                                        # CpG x association rows
length(unique(assoc$cpg))                          # CpGs with at least one association
setdiff(cpg_tab$CpG, assoc$cpg)                    # CpGs without published associations

#==============================================================================#----
# 2. Flags                                                                     #----
#==============================================================================#----
kw_birth    <- "pregnan|gestation|birth|preterm|preeclampsia|pre-eclampsia|fetal|foetal|neonat|placent|newborn"
kw_maternal <- "maternal|prenatal|in utero|smok|alcohol|folate|folic|diet|pollut"
kw_body     <- "body mass|bmi|obes|weight|adipos|waist|glucose|insulin|diabetes|lipid|cholesterol|triglycer"
trait_l <- tolower(assoc$trait)
assoc$flag_birth    <- grepl(kw_birth,    trait_l)
assoc$flag_maternal <- grepl(kw_maternal, trait_l)
assoc$flag_body     <- grepl(kw_body,     trait_l)
assoc$tissue_placenta  <- grepl("placent", tolower(assoc$tissue))
assoc$tissue_cordblood <- grepl("cord",    tolower(assoc$tissue))
assoc$strong <- assoc$p < p_ewas
# Maternal exposures first, so "maternal smoking in pregnancy" is an exposure
assoc$trait_group <- ifelse(assoc$flag_maternal, "Maternal exposure",
                     ifelse(assoc$flag_birth, "Pregnancy / birth",
                     ifelse(assoc$flag_body, "Body size / metabolism", "Other")))
assoc <- assoc[order(assoc$cpg, assoc$p), ]
table(assoc$trait_group, strong = assoc$strong)

#==============================================================================#----
# 3. Summaries per CpG and per trait                                           #----
#==============================================================================#----
collapse <- function(x) paste(sort(unique(x[!is.na(x) & x != ""])), collapse = "; ")

cpg_sum <- do.call(rbind, lapply(cpg_tab$CpG, function(cg) {
  a <- assoc[assoc$cpg == cg, ]
  data.frame(CpG = cg,
             n_assoc       = nrow(a),
             n_strong      = sum(a$strong),
             n_traits      = length(unique(a$trait)),
             traits_strong = collapse(a$trait[a$strong]),
             any_birth     = any(a$flag_birth),
             any_maternal  = any(a$flag_maternal),
             any_body      = any(a$flag_body),
             any_placenta  = any(a$tissue_placenta),
             any_cordblood = any(a$tissue_cordblood),
             min_p         = if (nrow(a) > 0) min(a$p) else NA)
}))
cpg_sum <- merge(cpg_tab, cpg_sum, by = "CpG")
cpg_sum <- cpg_sum[order(-cpg_sum[[scen_names[length(scen_names)]]], -cpg_sum$n_strong), ]   # final scenario first
cpg_sum

trait_sum <- do.call(rbind, lapply(split(assoc, assoc$trait), function(a) {
  data.frame(trait = a$trait[1], trait_group = a$trait_group[1],
             n_cpg = length(unique(a$cpg)), n_cpg_strong = length(unique(a$cpg[a$strong])),
             cpgs = collapse(a$cpg), tissues = collapse(a$tissue), min_p = min(a$p))
}))
rownames(trait_sum) <- NULL
trait_sum <- trait_sum[order(-trait_sum$n_cpg, trait_sum$min_p), ]
head(trait_sum, 20)

writexl::write_xlsx(list(assoc = assoc, cpg = cpg_sum, trait = trait_sum),
                    file.path(dir_out, "ewas_catalog_true_maternal.xlsx"))

#==============================================================================#----
# 4. Plot: strong associations per CpG and trait group                         #----
#==============================================================================#----
d <- assoc[assoc$strong, ]
if (nrow(d) > 0) {
  d$cpg_lab <- ifelse(d$cpg %in% cpg_tab$CpG[cpg_tab[[scen_names[length(scen_names)]]]],
                      paste0(d$cpg, " *"), d$cpg)           # * = CpG of the final scenario
  d$trait_group <- factor(d$trait_group, levels = c("Maternal exposure", "Pregnancy / birth",
                                                    "Body size / metabolism", "Other"))
  p <- ggplot(d, aes(y = reorder(cpg_lab, cpg_lab, length), fill = trait_group)) +
    geom_bar(width = 0.7) +
    scale_fill_manual(values = c("Pregnancy / birth" = col_mat, "Maternal exposure" = "#FB9A29",
                                 "Body size / metabolism" = col_fet, "Other" = "grey70"), name = NULL) +
    labs(x = paste0("EWAS Catalog associations (P < ", p_ewas, ")"), y = NULL,
         title = "Published EWAS associations of the true maternal CpGs",
         subtitle = "* CpG of the final definition (S4)") +
    theme_classic() +
    theme(legend.position = "bottom")
  save_plot(p, file.path(dir_out, "ewas_catalog_cpg_traits.png"), width = 8, height = 8)
}

#==============================================================================#----
# END OF SCRIPT                                                                #----
#==============================================================================#----
