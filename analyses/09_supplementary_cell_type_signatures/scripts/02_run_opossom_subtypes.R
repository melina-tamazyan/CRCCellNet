#!/usr/bin/env Rscript
# run_opossom_subtypes.R
#
# Runs the oposSOM package on wang_subtypes_umap_filtered.rds (41 subtypes).
# Each subtype becomes ONE group (mean log-normalised expression of all cells
# in that subtype) → 41 samples total, no pseudosampling.
#
# Parameters:
#   dim.1stLvlSom = 60, dim.2ndLvlSom = 20, training.extension = 1
#   database.id.type = "ensembl_gene_id"
#
# Runtime: several hours. Run in background.
#
# Output: results/SOM/wang_som_subtypes_grouped - Results/

suppressPackageStartupMessages({
  library(Seurat)
  library(oposSOM)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

set.seed(42)

# Increase HTTP timeout — Ensembl archive can be slow
options(timeout = 3600)
httr::set_config(httr::timeout(3600))

crc_base    <- Sys.getenv("CRC_ROOT", ".")
SOM_NAME    <- "wang_som_subtypes_grouped"
SOM_1ST     <- 60
SOM_2ND     <- 20

# ── 1. Load filtered Seurat object ────────────────────────────────────────────
cat("Loading filtered Seurat object...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds"))
cat(sprintf("  %d cells, %d genes, %d subtypes\n",
            ncol(sc), nrow(sc),
            length(unique(as.character(sc[["subtype_final"]][, 1])))))

# ── 2. Extract log-normalised counts ──────────────────────────────────────────
cat("Extracting log-normalised counts...\n")
mat <- GetAssayData(sc, assay = "RNA", layer = "data")  # genes x cells
cat(sprintf("  Matrix: %d genes x %d cells\n", nrow(mat), ncol(mat)))

# ── 3. Convert gene symbols → Ensembl IDs ────────────────────────────────────
cat("Converting gene symbols to Ensembl IDs...\n")
syms  <- rownames(mat)
ensg  <- suppressMessages(
  mapIds(org.Hs.eg.db, keys = syms,
         column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first")
)
keep_genes <- !is.na(ensg) & !duplicated(ensg)
mat        <- mat[keep_genes, ]
rownames(mat) <- ensg[keep_genes]
cat(sprintf("  %d / %d genes mapped to Ensembl IDs\n", sum(keep_genes), length(syms)))

# ── 4. Build grouped mean matrix (one column per subtype) ────────────────────
cat("Building grouped mean matrix (1 sample per subtype)...\n")

subtype_vec <- as.character(sc[["subtype_final"]][, 1])

# Canonical short→full name mapping (inverted from manuscript_figure_utils.R SUBTYPE_RENAME)
SUBTYPE_RENAME <- c(
  "Epi Stem-like KRT4+"      = "Epi_1",
  "Plasma JCHAIN+"           = "Plasma",
  "Epi Progenitor NETO2+"    = "Epi_2",
  "T CD4+/CD40LG+"           = "T_CD4",
  "mCAF COL4A1+"             = "mCAF_1",
  "Treg FOXP3+"              = "Treg",
  "Epi Metabolic IFI44L+"    = "Epi_3",
  "DC cDC2 CD1C+"            = "cDC2",
  "mCAF LRRC15+"             = "mCAF_2",
  "Mac C1QC+"                = "Mac_1",
  "ssCAF CXCL14+"            = "ssCAF_1",
  "T CD8+/GZMK+"             = "T_CD8_1",
  "Pericyte CD248+"           = "Pericyte_1",
  "Epi Invasive IGF2+"       = "Epi_4",
  "SMC vascular WFDC1+"      = "SMC_vascular_1",
  "Mono CD14+"               = "Mono_1",
  "Mac SPP1+"                = "Mac_2",
  "Tip ESM1+"                = "Tip",
  "Mast CPA3+"               = "Mast",
  "Tex CD8+/PDCD1+"          = "T_CD8_2",
  "ssCAF PI16+"              = "ssCAF_2",
  "Fibroblasts_Proliferating" = "Fib_Prolif",
  "Vein ACKR1+"              = "Vein",
  "Myeloid_Proliferating"    = "Mye_Prolif",
  "iCAF CXCL8+"              = "iCAF_1",
  "Endothelial_Proliferating" = "Endo_Prolif",
  "B mem BANK1+"             = "B_mem",
  "SMC vascular RERGL+"      = "SMC_vascular_2",
  "NK CD56+"                 = "NK_1",
  "Mac ISG15+"               = "Mac_3",
  "B_Proliferating"          = "B_Prolif",
  "Mac MARCO+"               = "Mac_4",
  "Tfh NR3C1+"               = "Tfh",
  "DC pDC TCF4+"             = "pDC",
  "Artery GJA5+"             = "Artery",
  "DC mregDC LAMP3+"         = "mregDC",
  "Mono CD16+"               = "Mono_2",
  "NK CD16+"                 = "NK_2",
  "B naive AFF3+"            = "B_naive",
  "Mast_Proliferating"       = "Mast_Prolif",
  "Epi Hepatocyte-like ALB+" = "Epi_5",
  "Capillary CA4+"           = "Capillary",
  "T CD8+/ISG15+"            = "T_CD8_3",
  "Pericyte CCL2+"           = "Pericyte_2",
  "DC cDC1 CLEC9A+"          = "cDC1",
  "SMC visceral DES+"        = "SMC_visceral",
  "T_NK_Proliferating"       = "T_NK_Prolif",
  "Osteoclast CTSK+"         = "Osteoclast",
  "B germinal RGS13+"        = "B_germinal",
  "Pericyte ISG15+"          = "Pericyte_3",
  "Lymphatic PROX1+"         = "Lymphatic",
  "iCAF ISG15+"              = "iCAF_2",
  "apCAF CD74+"              = "apCAF",
  "T CD8+/MT+"               = "T_CD8_4"
)
# Invert: short → full
SHORT_TO_FULL <- setNames(names(SUBTYPE_RENAME), SUBTYPE_RENAME)

ORDERED_DISPLAY <- c(
  "Epi_1", "Epi_2", "Epi_3", "Epi_4", "Epi_5",
  "T_CD4", "Treg", "Tfh", "T_CD8_1", "T_CD8_2", "T_CD8_3", "T_CD8_4",
  "NK_1", "NK_2", "T_NK_Prolif",
  "Mac_1", "Mac_2", "Mac_3", "Mac_4", "Mono_1", "Mono_2",
  "cDC1", "cDC2", "pDC", "mregDC", "Mye_Prolif", "Osteoclast",
  "mCAF_1", "mCAF_2", "ssCAF_1", "ssCAF_2", "iCAF_1", "iCAF_2", "apCAF", "Fib_Prolif",
  "Pericyte_1", "Pericyte_2", "Pericyte_3",
  "SMC_vascular_1", "SMC_vascular_2", "SMC_visceral",
  "Artery", "Capillary", "Vein", "Tip", "Lymphatic", "Endo_Prolif",
  "B_mem", "B_naive", "B_germinal", "B_Prolif", "Plasma",
  "Mast", "Mast_Prolif"
)

# Map ORDERED_DISPLAY short names → full names present in data
present       <- unique(subtype_vec)
ordered_full  <- na.omit(SHORT_TO_FULL[intersect(ORDERED_DISPLAY, names(SHORT_TO_FULL))])
ordered_full  <- ordered_full[ordered_full %in% present]
subtypes      <- c(ordered_full, sort(setdiff(present, ordered_full)))  # unknowns appended
cat(sprintf("Subtype order: %d subtypes (%d from ORDERED_DISPLAY, %d unlisted)\n",
            length(subtypes),
            sum(subtypes %in% ordered_full),
            sum(!subtypes %in% ordered_full)))

group_cols      <- list()
group_label_vec <- character(0)

for (st in subtypes) {
  cell_idx <- which(subtype_vec == st)
  n_cells  <- length(cell_idx)
  # Mean expression of ALL cells in this subtype → one column
  group_cols[[st]] <- Matrix::rowMeans(mat[, cell_idx, drop = FALSE])
  group_label_vec  <- c(group_label_vec, st)
  cat(sprintf("  %-40s  %d cells\n", st, n_cells))
}

indata <- do.call(cbind, group_cols)
cat(sprintf("\nGrouped matrix: %d genes x %d groups (one per subtype)\n",
            nrow(indata), ncol(indata)))

# ── 5. Initialise oposSOM environment ─────────────────────────────────────────
cat("Initialising oposSOM...\n")

out_path <- file.path(crc_base, "results/SOM")

env <- opossom.new(list(
  dataset.name               = SOM_NAME,
  dim.1stLvlSom              = SOM_1ST,
  dim.2ndLvlSom              = SOM_2ND,
  training.extension         = 1,
  rotate.SOM.portraits       = FALSE,
  flip.SOM.portraits         = FALSE,
  activated.modules          = list(
    "Primary Analysis"       = TRUE,
    "Sample Similarities"    = TRUE,
    "Geneset Analysis"       = TRUE,
    "Patients Analysis"      = FALSE,
    "Chromosome Analysis"    = FALSE,
    "Correlation Analysis"   = FALSE,
    "Grouplabels Analysis"   = TRUE,
    "DiffEx Analysis"        = TRUE
  ),
  database.biomart           = "ENSEMBL_MART_ENSEMBL",
  database.host              = "https://useast.ensembl.org",
  database.dataset           = "hsapiens_gene_ensembl",
  database.id.type           = "ensembl_gene_id",
  feature.centralization     = TRUE,
  sample.quantile.normalization = TRUE,
  pairwise.comparison.list   = NULL
))

env$indata        <- indata
env$group.labels  <- group_label_vec
env$group.colors  <- setNames(
  colorRampPalette(c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd",
                     "#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"))(length(subtypes)),
  subtypes
)

# Set output path inside results/SOM
old_wd <- getwd()
setwd(out_path)

# ── 6. Run oposSOM ────────────────────────────────────────────────────────────
cat("\nStarting oposSOM run — this will take several hours.\n")
cat(sprintf("  SOM: %dx%d first-level, %dx%d second-level\n",
            SOM_1ST, SOM_1ST, SOM_2ND, SOM_2ND))
cat(sprintf("  Input: %d genes x %d groups\n", nrow(indata), ncol(indata)))
cat("  Output directory:", file.path(out_path, paste0(SOM_NAME, " - Results")), "\n\n")

env <- opossom.run(env)

setwd(old_wd)

# ── 7. Extract and save GSZ scores ────────────────────────────────────────────
cat("\nExtracting GSZ scores...\n")
gsz_dir <- file.path(crc_base, "results/tables/opossom_gsz")
dir.create(gsz_dir, recursive = TRUE, showWarnings = FALSE)

if (!is.null(env$samples.GSZ.scores)) {
  for (nm in names(env$samples.GSZ.scores)) {
    gsz_mat  <- env$samples.GSZ.scores[[nm]]
    safe_nm  <- gsub("[^A-Za-z0-9_]", "_", nm)
    csv_path <- file.path(gsz_dir, paste0("gsz_", safe_nm, ".csv"))
    write.csv(gsz_mat, csv_path)
    cat(sprintf("  Saved: gsz_%s.csv (%d x %d)\n", safe_nm, nrow(gsz_mat), ncol(gsz_mat)))
  }
} else {
  cat("  samples.GSZ.scores is NULL — computing from psf.results.groups...\n")
  if (!is.null(env$psf.results.groups)) {
    write.csv(env$psf.results.groups,
              file.path(gsz_dir, "gsz_groups.csv"))
    cat("  Saved gsz_groups.csv\n")
  }
}

# Also save the full env object
env_rds <- file.path(crc_base, "results/SOM",
                     paste0(SOM_NAME, " - Results/rds"),
                     paste0(SOM_NAME, ".RData"))
cat(sprintf("\nFull environment already saved by opossom.run() to:\n  %s\n", env_rds))
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_run_opossom_subtypes.sessionInfo.txt"))
})
