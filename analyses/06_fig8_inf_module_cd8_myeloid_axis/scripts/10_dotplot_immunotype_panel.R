#!/usr/bin/env Rscript
# Immunotype marker panel dot plot on the 41-subtype filtered object, "the protocol" house style (subtypes/cell
# types as COLUMNS at the TOP, genes as ROWS on the RIGHT) — same make_dotplot()
# used for D modules / on-vs-pre DEGs / SE ecotypes / Module J metagenes
# (see scr/regen_dotplots_renamed.R).
#
# Unlike those scripts, genes here are plotted INDIVIDUALLY (native Seurat
# DotPlot per-gene avg.exp.scaled/pct.exp) rather than collapsed into one
# AddModuleScore composite per group. The 6 groups below only set row order.
#
# Groups 1-2 (APOBEC3-C/D/F/G/H, CD74/IFNG) are the "Immunotyping (IT)" axis
# from papers/summaries/konecny-2026_mss-mcrc-immunotherapy-som.md (C-800-01
# trial). Groups 3-6 are checkpoint / Fc-gamma receptor / IFN-chemokine /
# immunosuppressive-macrophage marker panels supplied directly by the user.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "immunotype_panel", "single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Gene panel — edit this block to add more genes/groups later ──────────
GENE_GROUPS <- list(
  APOBEC3         = c("APOBEC3C", "APOBEC3F", "APOBEC3D", "APOBEC3H", "APOBEC3G"),
  IFN             = c("IFNG", "TGFB1"),
  Checkpoint      = c("CTLA4", "PDCD1", "LAG3", "FOXP3"),
  MHC_I           = c("HLA-A", "HLA-B", "HLA-C", "HLA-E", "B2M"),
  MHC_II          = c("HLA-DRA", "HLA-DRB1", "HLA-DMA", "HLA-DMB", "HLA-DQA1", "CD74"),
  FcgR            = c("FCGR1A", "FCGR1B", "FCGR2A", "FCGR2B"),
  IFN_Chemokine   = c("CXCL9", "CXCL10"),
  Immunosuppr_TAM = c("IL10", "TREM2", "APOE", "AIM2")
)
genes_ordered <- unlist(GENE_GROUPS, use.names = FALSE)
cat(sprintf("Gene panel: %d genes across %d groups\n", length(genes_ordered), length(GENE_GROUPS)))

# ── 2. Load single-cell object, apply canonical subtype/cell-type order ──────
cat("Loading wang_subtypes_umap_filtered.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap_filtered.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
disp_levels <- c(ORDERED_DISPLAY[ORDERED_DISPLAY %in% unique(renamed)],
                 setdiff(unique(renamed), ORDERED_DISPLAY))
sc$subtype_display <- factor(renamed, levels = disp_levels)

if ("cell_type" %in% colnames(sc@meta.data)) {
  ct_present <- unique(as.character(sc$cell_type))
  ct_levels  <- c(CELLTYPE_ORDER[CELLTYPE_ORDER %in% ct_present],
                  setdiff(ct_present, CELLTYPE_ORDER))
  sc$cell_type <- factor(as.character(sc$cell_type), levels = ct_levels)
}

# ── 3. Gene availability check ────────────────────────────────────────────────
genes_found   <- intersect(genes_ordered, rownames(sc))
genes_found   <- genes_found[order(match(genes_found, genes_ordered))]  # keep group order
genes_missing <- setdiff(genes_ordered, genes_found)
cat(sprintf("  %d/%d genes found in object\n", length(genes_found), length(genes_ordered)))
if (length(genes_missing)) {
  cat("  Missing:", paste(genes_missing, collapse = ", "), "\n")
}

# ── 4. Protocol dot plots — genes plotted individually, no module scoring ────
cat("Generating protocol dot plots ...\n")
make_dotplot(sc, genes_found, genes_found,
             "Immunotype marker panel x cell subtypes (41 subtypes)",
             file.path(out_dir, "dotplot_immunotype_panel_x_subtypes.png"),
             group_col = "subtype_display",
             width = 20, height = 13)

make_dotplot(sc, genes_found, genes_found,
             "Immunotype marker panel x cell types",
             file.path(out_dir, "dotplot_immunotype_panel_x_celltypes.png"),
             group_col = "cell_type",
             width = 9, height = 13)

cat("\nDone. Figures:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "10_dotplot_immunotype_panel.sessionInfo.txt"))
})
