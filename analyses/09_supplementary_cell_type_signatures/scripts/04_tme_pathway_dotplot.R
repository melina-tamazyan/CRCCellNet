#!/usr/bin/env Rscript
# tme_pathway_dotplot.R
#
# Dot plots: Tirosh/Cybersort/Bagaev pathway scores × 54 Wang CRC subtypes
# Three separate plots: Fibroblasts, T/NK cells, Macrophages
# Follows exact pattern of epi_geneset_dotplot.R:
#   - Gene sets from opossom.genesets$hsapiens (Ensembl IDs → symbols via org.Hs.eg.db)
#   - score_set() + make_dotplot() from manuscript_figure_utils.R
#   - Subtypes as COLUMNS at TOP, pathways as ROWS on RIGHT
#
# Output: results/figures/opossom_pathways/tme_pathway_dotplot_{fibroblasts,tnk,macrophages}.{png,pdf}

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr/manuscript_figure_utils.R"))

out_dir <- file.path(crc_base, "results/figures/opossom_pathways")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load oposSOM gene sets & build Ensembl → symbol converter ──────────────
cat("Loading opossom.genesets...\n")
load(file.path(Sys.getenv("CRC_ROOT", "."), "data/external/opossom.genesets.RData"))
gs_hs <- opossom.genesets$hsapiens
rm(opossom.genesets); gc()

ensg_to_symbol <- function(gs_entry) {
  ensg <- gs_entry$genes
  syms <- suppressMessages(
    mapIds(org.Hs.eg.db, keys = ensg,
           column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  )
  unique(na.omit(as.character(syms)))
}

# ── 2. Define pathway panels ───────────────────────────────────────────────────
FIBROBLAST_PATHWAYS <- c(
  "Bagaev_Cancer_associated_fibroblasts",
  "Tirosh Fibroblasts_CAF1", "Tirosh Fibroblasts_CAF2", "Tirosh Fibroblasts_CAF3",
  "Tirosh Fibroblasts_CAF4", "Tirosh Fibroblasts_CAF5", "Tirosh Fibroblasts_CAF6",
  "Tirosh Fibroblasts_CAF7", "Tirosh Fibroblasts_CAF8", "Tirosh Fibroblasts_CAF9",
  "Tirosh Fibroblasts_CAF10", "Tirosh Fibroblasts_Complement",
  "Tirosh Fibroblasts_Stress", "Tirosh Fibroblasts_Hypoxia",
  "Tirosh Fibroblasts_Cell-cycle", "Tirosh Fibroblasts_Interferon",
  "Tirosh Fibroblasts_Myofibroblasts", "Tirosh Fibroblasts_PI16+",
  "Tirosh Fibroblasts_Metal-response", "Tirosh Fibroblasts_MHC-II/Cytokine",
  "Tirosh Fibroblasts_MHC-II", "Tirosh Fibroblasts_Lipid-metabolism",
  "Tirosh Fibroblasts_Pericyte-like"
)

TNK_PATHWAYS <- c(
  "Cybersort_Neutrophils", "Cybersort_NK cells active", "Cybersort_NK cells resting",
  "Cybersort_T-cells CD4 memory active", "Cybersort_T-cells CD4 memory resting",
  "Cybersort_T-cells CD4 naive", "Cybersort_T-cells CD8",
  "Cybersort_T-cells follicular helper", "Cybersort_T-cells gamma delta",
  "Cybersort_T-cells regulatory",
  "Tirosh CD4-Tcells_T_reg", "Tirosh CD4-Tcells_Naive1", "Tirosh CD4-Tcells_Naive2",
  "Tirosh CD4-Tcells_Cell_cycle", "Tirosh CD4-Tcells_Cytotoxic",
  "Tirosh CD4-Tcells_Dysfunction", "Tirosh CD4-Tcells_Interferon",
  "Tirosh CD4-Tcells_Glycolysis/MYC", "Tirosh CD4-Tcells_Stress/HSP",
  "Tirosh CD8-Tcells_Cytotoxic", "Tirosh CD8-Tcells_Cell_cycle",
  "Tirosh CD8-Tcells_Memory/Naive1", "Tirosh CD8-Tcells_Naive2",
  "Tirosh CD8-Tcells_Naive3", "Tirosh CD8-Tcells_Interferon",
  "Tirosh CD8-Tcells_Glycolysis/MYC", "Tirosh CD8-Tcells_Chromatin",
  "Tirosh CD8-Tcells_Dysfunction"
)

MAC_PATHWAYS <- c(
  "Cybersort_Macrophages M0", "Cybersort_Macrophages M1", "Cybersort_Macrophages M2",
  "Tirosh Macrophages_Lipid-associated", "Tirosh Macrophages_Monocyte/Secreted",
  "Tirosh Macrophages_Interferon", "Tirosh Macrophages_MES/Glycolysis",
  "Tirosh Macrophages_MAC1", "Tirosh Macrophages_MAC2", "Tirosh Macrophages_MAC3",
  "Tirosh Macrophages_Proteasomal-degradation", "Tirosh Macrophages_Stress/HSP",
  "Tirosh Macrophages_MYC/Mitochondria"
)

# Resolve gene symbols for all pathways
cat("Resolving gene symbols from Ensembl IDs...\n")
all_pathways <- c(FIBROBLAST_PATHWAYS, TNK_PATHWAYS, MAC_PATHWAYS)
gene_sets <- list()
for (pw in all_pathways) {
  if (!pw %in% names(gs_hs)) { cat(sprintf("  MISSING: %s\n", pw)); next }
  syms <- ensg_to_symbol(gs_hs[[pw]])
  gene_sets[[pw]] <- syms
  cat(sprintf("  %-50s %d symbols\n", pw, length(syms)))
}
cat(sprintf("  %d / %d pathways resolved\n", length(gene_sets), length(all_pathways)))

# ── 3. Load Wang CRC object ────────────────────────────────────────────────────
cat("\nLoading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

# Add subtype_display column (short names, ordered by ORDERED_DISPLAY)
display_vals <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
unmapped     <- is.na(display_vals)
display_vals[unmapped] <- as.character(sc$subtype_final)[unmapped]
sc$subtype_display <- factor(display_vals, levels = ORDERED_DISPLAY)

# ── 4. Score all pathways via score_set() ─────────────────────────────────────
cat("Scoring pathways...\n")
score_cols   <- character(0)
score_labels <- character(0)

for (pw in names(gene_sets)) {
  pfx <- paste0("PW_", gsub("[^A-Za-z0-9]", "_", pw))
  r   <- score_set(sc, gene_sets[[pw]], pfx)
  n_in <- length(intersect(gene_sets[[pw]], rownames(sc)))
  cat(sprintf("  %-50s %d/%d genes", pw, n_in, length(gene_sets[[pw]])))
  if (is.na(r$col)) { cat("  !! Skipped (<5 genes)\n"); next }
  sc           <- r$sc
  score_cols   <- c(score_cols,  setNames(r$col, pw))
  score_labels <- c(score_labels, setNames(pw, r$col))
  cat("\n")
}
cat(sprintf("  %d / %d pathways scored\n", length(score_cols), length(gene_sets)))

# Explicit subtype lists per compartment — avoids celltype label leakage
FIB_SUBTYPES <- c("mCAF_1", "mCAF_2", "ssCAF_1", "ssCAF_2",
                  "iCAF_1", "Fib_Prolif",
                  "Pericyte_1", "SMC_vascular_1", "SMC_vascular_2")

TNK_SUBTYPES <- c("T_CD4", "Treg", "Tfh",
                  "T_CD8_1", "T_CD8_2",
                  "NK_1", "NK_2")

MYE_SUBTYPES <- c("Mac_1", "Mac_2", "Mac_3", "Mac_4",
                  "Mono_1", "Mono_2",
                  "cDC2", "pDC", "mregDC",
                  "Mye_Prolif")

# Desired pathway orderings for diagonal pattern (set NULL to keep original order)
FIB_PW_ORDER <- c(
  "Tirosh Fibroblasts_CAF8",
  "Tirosh Fibroblasts_CAF1",
  "Tirosh Fibroblasts_CAF10",
  "Tirosh Fibroblasts_CAF7",
  "Tirosh Fibroblasts_Complement",
  "Tirosh Fibroblasts_CAF3",
  "Tirosh Fibroblasts_PI16+",
  "Tirosh Fibroblasts_MHC-II/Cytokine",
  "Tirosh Fibroblasts_CAF6",
  "Tirosh Fibroblasts_CAF9",
  "Tirosh Fibroblasts_Hypoxia",
  "Tirosh Fibroblasts_Stress",
  "Tirosh Fibroblasts_CAF4",
  "Tirosh Fibroblasts_CAF2",
  "Bagaev_Cancer_associated_fibroblasts",
  "Tirosh Fibroblasts_Interferon",
  "Tirosh Fibroblasts_Metal-response",
  "Tirosh Fibroblasts_Cell-cycle",
  "Tirosh Fibroblasts_Lipid-metabolism",
  "Tirosh Fibroblasts_MHC-II",
  "Tirosh Fibroblasts_CAF5",
  "Tirosh Fibroblasts_Pericyte-like",
  "Tirosh Fibroblasts_Myofibroblasts"
)

TNK_PW_ORDER <- c(
  "Cybersort_T-cells CD4 memory resting",
  "Cybersort_T-cells CD4 naive",
  "Tirosh CD8-Tcells_Naive2",
  "Tirosh CD4-Tcells_T_reg",
  "Cybersort_T-cells regulatory",
  "Tirosh CD4-Tcells_Glycolysis/MYC",
  "Tirosh CD8-Tcells_Dysfunction",
  "Tirosh CD4-Tcells_Dysfunction",
  "Cybersort_T-cells follicular helper",
  "Tirosh CD8-Tcells_Glycolysis/MYC",
  "Tirosh CD8-Tcells_Chromatin",
  "Tirosh CD4-Tcells_Cytotoxic",
  "Tirosh CD8-Tcells_Cytotoxic",
  "Tirosh CD4-Tcells_Stress/HSP",
  "Cybersort_T-cells CD4 memory active",
  "Tirosh CD8-Tcells_Cell_cycle",
  "Tirosh CD4-Tcells_Cell_cycle",
  "Tirosh CD4-Tcells_Interferon",
  "Tirosh CD8-Tcells_Interferon",
  "Tirosh CD4-Tcells_Naive1",
  "Tirosh CD8-Tcells_Naive3",
  "Tirosh CD4-Tcells_Naive2",
  "Cybersort_NK cells active",
  "Cybersort_NK cells resting",
  "Cybersort_T-cells CD8",
  "Cybersort_T-cells gamma delta",
  "Cybersort_Neutrophils",
  "Tirosh CD8-Tcells_Memory/Naive1"
)

MAC_PW_ORDER <- c(
  "Tirosh Macrophages_Lipid-associated",
  "Tirosh Macrophages_MAC3",
  "Cybersort_Macrophages M2",
  "Tirosh Macrophages_Interferon",
  "Cybersort_Macrophages M1",
  "Tirosh Macrophages_MES/Glycolysis",
  "Tirosh Macrophages_Proteasomal-degradation",
  "Cybersort_Macrophages M0",
  "Tirosh Macrophages_MAC2",
  "Tirosh Macrophages_Monocyte/Secreted",
  "Tirosh Macrophages_Stress/HSP",
  "Tirosh Macrophages_MAC1",
  "Tirosh Macrophages_MYC/Mitochondria"
)

# Helper: filter to explicit subtype list, optionally reorder pathways, then plot
draw_compartment <- function(pw_set, subtype_keep, title, fname, pw_order = NULL) {
  cols_use   <- score_cols[names(score_cols) %in% pw_set]
  if (length(cols_use) == 0) { cat("  No scored pathways for", title, "\n"); return() }

  # Reorder pathways if an ordering is supplied
  if (!is.null(pw_order)) {
    ordered_pws <- pw_order[pw_order %in% names(cols_use)]
    remaining   <- names(cols_use)[!names(cols_use) %in% ordered_pws]
    cols_use    <- cols_use[c(ordered_pws, remaining)]
  }
  labels_use <- names(cols_use)

  # Keep only cells whose subtype_display is in the explicit list
  keep_levels <- intersect(ORDERED_DISPLAY, subtype_keep)
  cells_keep  <- which(as.character(sc$subtype_display) %in% keep_levels)
  sc_sub      <- sc[, cells_keep]
  sc_sub$subtype_display <- factor(as.character(sc_sub$subtype_display),
                                   levels = keep_levels)

  n_pw  <- length(cols_use)
  n_sub <- nlevels(sc_sub$subtype_display)
  cat(sprintf("  %s: %d cells, %d subtypes\n", title, ncol(sc_sub), n_sub))

  make_dotplot(
    sc_sub, unname(cols_use), labels_use,
    title,
    file.path(out_dir, fname),
    group_col  = "subtype_display",
    width      = max(8, n_sub * 0.65),
    height     = max(5, n_pw  * 0.42),
    label_size = 11
  )
}

# ── 5. Draw three compartment plots ───────────────────────────────────────────
cat("\nDrawing dot plots...\n")

draw_compartment(
  FIBROBLAST_PATHWAYS, FIB_SUBTYPES,
  "Fibroblast pathway scores — fibroblast subtypes",
  "tme_pathway_dotplot_fibroblasts.png",
  pw_order = FIB_PW_ORDER
)

draw_compartment(
  TNK_PATHWAYS, TNK_SUBTYPES,
  "T / NK cell pathway scores — T & NK subtypes",
  "tme_pathway_dotplot_tnk.png",
  pw_order = TNK_PW_ORDER
)

draw_compartment(
  MAC_PATHWAYS, MYE_SUBTYPES,
  "Macrophage pathway scores — myeloid subtypes",
  "tme_pathway_dotplot_macrophages.png",
  pw_order = MAC_PW_ORDER
)

cat("\nDone. Output:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_tme_pathway_dotplot.sessionInfo.txt"))
})
