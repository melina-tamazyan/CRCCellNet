#!/usr/bin/env Rscript
# plot_se_d_spearman_heatmap.R
#
# Direct cell-level Spearman correlation between D-module scores and SE scores.
# All 61,566 cells are scored; no SE-positive cell threshold applied.
# Each heatmap cell = Spearman r(D_m_score, SE_e_score) across all cells.
#
# Outputs: results/figures/se_d_explanation/
#   spearman_heatmap_dmod_x_se.png/.pdf
# Tables: results/tables/
#   se_d_spearman_dmod_x_se.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(pheatmap)
  library(ggplot2)
  library(RColorBrewer)
  library(readxl)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
raw_dir  <- file.path(crc_base, "papers", "raw")
out_dir  <- file.path(crc_base, "results", "figures", "se_d_explanation")
tbl_dir  <- file.path(crc_base, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

RDBU         <- rev(brewer.pal(11, "RdBu"))
SE_ICI_ORDER <- c("SE8","SE7","SE2","SE1","SE6","SE3","SE5","SE9","SE4")
ICI_LABEL    <- c(
  SE8 = "ICI Response", SE7 = "ICI Response",
  SE2 = "Intermediate", SE1 = "Intermediate",
  SE6 = "Intermediate", SE3 = "Intermediate",
  SE5 = "Resistance",   SE9 = "Resistance",
  SE4 = "Resistance"
)

# ── 1. Load object ─────────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
DefaultAssay(sc) <- "RNA"
all_feats <- rownames(sc)

# ── 2. D module gene lists + scoring ─────────────────────────────────────────
cat("Loading D module gene lists ...\n")
raw_d   <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S2_D_modules.xlsx"), sheet = "Genes"))
mod_ids <- sub(" .*", "", colnames(raw_d))
gene_sets_d <- setNames(lapply(seq_along(colnames(raw_d)), function(i) {
  g <- trimws(as.character(raw_d[[i]]))
  unique(g[!is.na(g) & nzchar(g) & g != "NA"])
}), mod_ids)

cat("Scoring D modules ...\n")
valid_d <- character(0)
d_score_cols <- character(0)
for (mid in mod_ids) {
  genes_in <- intersect(gene_sets_d[[mid]], all_feats)
  if (length(genes_in) < 5) next
  pfx   <- paste0("DM_", mid, "_tmp")
  sc    <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  final <- paste0("DM_", mid, "_score")
  sc@meta.data[[final]]             <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_d      <- c(valid_d, mid)
  d_score_cols <- c(d_score_cols, final)
}
cat(sprintf("  %d D modules scored.\n", length(valid_d)))

# ── 3. SE ecotype gene lists + scoring ────────────────────────────────────────
cat("Loading SE consensus marker lists ...\n")
se_markers <- readRDS(file.path(raw_dir, "SE_consensus_markers.rds"))
se_names   <- SE_ICI_ORDER[SE_ICI_ORDER %in% names(se_markers)]

cat("Scoring SE ecotypes ...\n")
valid_se <- character(0)
se_score_cols <- character(0)
for (se in se_names) {
  genes_in <- intersect(se_markers[[se]], all_feats)
  if (length(genes_in) < 5) next
  pfx   <- paste0("SE_", se, "_tmp")
  sc    <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  final <- paste0("SE_", se, "_score")
  sc@meta.data[[final]]             <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_se      <- c(valid_se, se)
  se_score_cols <- c(se_score_cols, final)
}
cat(sprintf("  %d SEs scored.\n", length(valid_se)))

# ── 4. Cell-level Spearman correlation ────────────────────────────────────────
cat("\nComputing cell-level Spearman correlation (", ncol(sc), "cells) ...\n")
md <- sc@meta.data

d_mat  <- as.matrix(md[, d_score_cols])
se_mat <- as.matrix(md[, se_score_cols])
colnames(d_mat)  <- valid_d
colnames(se_mat) <- valid_se

# Rank once, then Pearson on ranks == Spearman
rank_d  <- apply(d_mat,  2, rank, na.last = "keep")
rank_se <- apply(se_mat, 2, rank, na.last = "keep")

cor_mat <- cor(rank_d, rank_se, method = "pearson", use = "pairwise.complete.obs")
# cor_mat is valid_d (rows) × valid_se (cols)

cat(sprintf("  Spearman r range: [%.3f, %.3f]\n", min(cor_mat), max(cor_mat)))

# ── 5. Order and save CSV ──────────────────────────────────────────────────────
se_order <- SE_ICI_ORDER[SE_ICI_ORDER %in% valid_se]
d_order  <- paste0("D", 1:28)
d_order  <- d_order[d_order %in% rownames(cor_mat)]

cor_mat <- cor_mat[d_order, se_order]

csv_out <- file.path(tbl_dir, "se_d_spearman_dmod_x_se.csv")
write.csv(round(cor_mat, 6), csv_out)
cat("  CSV saved:", csv_out, "\n")

# ── 6. Column annotation ───────────────────────────────────────────────────────
SE_COLORS <- c(
  SE1="#D53E4F", SE2="#F46D43", SE3="#FDAE61", SE4="#FEE08B",
  SE5="#E6F598", SE6="#ABDDA4", SE7="#66C2A5", SE8="#3288BD", SE9="#5E4FA2"
)

col_ann <- data.frame(
  SE          = se_order,
  ICIGradient = ICI_LABEL[se_order],
  row.names   = se_order,
  stringsAsFactors = FALSE
)
ann_colors <- list(
  SE          = setNames(SE_COLORS[se_order], se_order),
  ICIGradient = c("ICI Response" = "#2166AC",
                  "Intermediate"  = "#92C5DE",
                  "Resistance"    = "#B2182B")
)

# Symmetric color breaks
lim    <- max(abs(cor_mat))
breaks <- seq(-lim, lim, length.out = 101)

h_w <- max(6, length(se_order) * 0.75 + 4)
h_h <- max(7, length(d_order)  * 0.3  + 4)

# ── 7. Plot ───────────────────────────────────────────────────────────────────
for (out_path in c(
  file.path(out_dir, "spearman_heatmap_dmod_x_se.png"),
  file.path(out_dir, "spearman_heatmap_dmod_x_se.pdf")
)) {
  if (grepl("\\.pdf$", out_path)) pdf(out_path, width = h_w, height = h_h)
  else png(out_path, width = h_w, height = h_h, units = "in", res = 200, bg = "white")
  pheatmap(
    cor_mat,
    scale             = "none",
    color             = colorRampPalette(RDBU)(100),
    breaks            = breaks,
    cluster_rows      = FALSE,
    cluster_cols      = FALSE,
    treeheight_row    = 0,
    treeheight_col    = 0,
    annotation_col    = col_ann,
    annotation_colors = ann_colors,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize          = 9,
    fontsize_row      = 9,
    fontsize_col      = 10,
    border_color      = NA,
    main = paste0(
      "D Module x SE — Cell-level Spearman r  (n = ", ncol(sc), " cells)\n",
      "No SE-positive threshold  |  D1-D28 order  |  SE in ICI-response order"
    )
  )
  dev.off()
}
cat("Saved: spearman_heatmap_dmod_x_se.{png,pdf} ->", out_dir, "\n")
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_plot_se_d_spearman_heatmap.sessionInfo.txt"))
})
