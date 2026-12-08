#!/usr/bin/env Rscript
# oldham_results_plots.R
#
# Three outputs from the Oldham FcγR label transfer results:
#
#   1. Dot plot — Oldham condition scores × 54 subtypes (ORDERED_DISPLAY)
#   2. Dot plot — Oldham condition scores × 7 cell types (CELLTYPE_ORDER)
#   3. Spearman heatmap — D-modules × Oldham conditions
#      (mirrors plot_se_d_spearman_heatmap.R; conditions replace SEs on x-axis)
#
# Inputs:
#   data/rds/wang_subtypes_umap.rds
#   data/rds/oldham_wang_predictions.csv  (barcodes × prediction scores)
#   papers/raw/Table_S2_D_modules.xlsx
# Output dir: results/figures/oldham_validation/

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(readxl)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr/manuscript_figure_utils.R"))

out_dir <- file.path(crc_base, "results/figures/oldham_validation")
tbl_dir <- file.path(crc_base, "results/tables/oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

RDBU <- rev(brewer.pal(11, "RdBu"))

# Condition display order and labels
COND_ORDER  <- c("ctrl", "aFcRIIB", "ipi", "combo")
COND_LABELS <- c(ctrl = "Control", aFcRIIB = "anti-FcgRIIB",
                 ipi  = "Ipilimumab", combo = "Combo")
COND_COLS_IN_CSV <- paste0("prediction.score.", COND_ORDER)
COND_META_COLS   <- paste0("oldham_", COND_ORDER, "_score")

COND_COLORS <- c(ctrl = "#AAAAAA", aFcRIIB = "#4393C3",
                 ipi  = "#D6604D", combo   = "#762A83")

# ── 1. Load Seurat object + add condition scores ───────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
DefaultAssay(sc) <- "RNA"

cat("Loading Oldham predictions...\n")
pred <- read.csv(file.path(crc_base, "data/rds/oldham_wang_predictions.csv"),
                 row.names = 1, check.names = FALSE)
cat(sprintf("  %d cells in prediction table\n", nrow(pred)))

# Add condition scores to metadata (cells in sc that have predictions)
shared <- intersect(colnames(sc), rownames(pred))
cat(sprintf("  %d shared cells\n", length(shared)))

for (i in seq_along(COND_ORDER)) {
  col_src  <- COND_COLS_IN_CSV[i]
  col_dest <- COND_META_COLS[i]
  vals <- rep(NA_real_, ncol(sc))
  names(vals) <- colnames(sc)
  vals[shared] <- pred[shared, col_src]
  sc[[col_dest]] <- vals
}

# ── 2. subtype_display column ──────────────────────────────────────────────────
display_vals <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
unmapped     <- is.na(display_vals)
display_vals[unmapped] <- as.character(sc$subtype_final)[unmapped]
sc$subtype_display <- factor(display_vals, levels = ORDERED_DISPLAY)

# celltype factor with canonical order — drop cells whose celltype is not in CELLTYPE_ORDER
sc$celltype_ordered <- factor(as.character(sc$celltype), levels = CELLTYPE_ORDER)

# ── 3. Dot plot — subtypes ─────────────────────────────────────────────────────
cat("\nDot plot: condition scores × subtypes...\n")
make_dotplot(
  sc, COND_META_COLS, unname(COND_LABELS[COND_ORDER]),
  "Oldham condition scores across CRC subtypes",
  file.path(out_dir, "oldham_dotplot_subtypes.png"),
  group_col  = "subtype_display",
  width      = max(14, length(ORDERED_DISPLAY) * 0.55),
  height     = 4.5,
  label_size = 12
)

# ── 4. Dot plot — cell types ───────────────────────────────────────────────────
cat("Dot plot: condition scores × cell types...\n")
# Subset to cells with a valid celltype_ordered label before plotting
sc_ct <- sc[, !is.na(sc$celltype_ordered)]
sc_ct$celltype_ordered <- droplevels(sc_ct$celltype_ordered)
make_dotplot(
  sc_ct, COND_META_COLS, unname(COND_LABELS[COND_ORDER]),
  "Oldham condition scores across CRC cell types",
  file.path(out_dir, "oldham_dotplot_celltypes.png"),
  group_col  = "celltype_ordered",
  width      = 7,
  height     = 4.0,
  label_size = 13
)
rm(sc_ct)

# ── 5. Spearman heatmap — D-modules × Oldham conditions ───────────────────────
cat("\nLoading D module gene lists...\n")
raw_d   <- as.data.frame(read_excel(
  file.path(crc_base, "papers/raw/Table_S2_D_modules.xlsx"), sheet = "Genes"))
mod_ids <- sub(" .*", "", colnames(raw_d))
gene_sets_d <- setNames(lapply(seq_along(colnames(raw_d)), function(i) {
  g <- trimws(as.character(raw_d[[i]]))
  unique(g[!is.na(g) & nzchar(g) & g != "NA"])
}), mod_ids)

cat("Scoring D modules...\n")
all_feats    <- rownames(sc)
valid_d      <- character(0)
d_score_cols <- character(0)
for (mid in mod_ids) {
  genes_in <- intersect(gene_sets_d[[mid]], all_feats)
  if (length(genes_in) < 5) next
  pfx   <- paste0("DM_", mid, "_tmp")
  sc    <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  final <- paste0("DM_", mid, "_score")
  sc@meta.data[[final]]            <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_d      <- c(valid_d, mid)
  d_score_cols <- c(d_score_cols, final)
}
cat(sprintf("  %d D modules scored\n", length(valid_d)))

# Spearman r: D-modules × conditions (cells with non-NA condition scores)
cat("Computing Spearman correlations...\n")
md        <- sc@meta.data
cells_ok  <- !is.na(md[[COND_META_COLS[1]]])   # cells with predictions
cat(sprintf("  Using %d cells with Oldham predictions\n", sum(cells_ok)))

d_mat    <- as.matrix(md[cells_ok, d_score_cols])
cond_mat <- as.matrix(md[cells_ok, COND_META_COLS])
colnames(d_mat)    <- valid_d
colnames(cond_mat) <- COND_ORDER

rank_d    <- apply(d_mat,    2, rank, na.last = "keep")
rank_cond <- apply(cond_mat, 2, rank, na.last = "keep")

cor_mat <- cor(rank_d, rank_cond, method = "pearson",
               use = "pairwise.complete.obs")
# rows = D-modules, cols = conditions

d_order   <- paste0("D", 1:28)
d_order   <- d_order[d_order %in% rownames(cor_mat)]
cor_mat   <- cor_mat[d_order, COND_ORDER]
colnames(cor_mat) <- unname(COND_LABELS[COND_ORDER])

cat(sprintf("  Spearman r range: [%.3f, %.3f]\n", min(cor_mat), max(cor_mat)))

csv_out <- file.path(tbl_dir, "oldham_spearman_dmod_x_condition.csv")
write.csv(round(cor_mat, 6), csv_out)
cat("  CSV saved:", basename(csv_out), "\n")

# Column annotation
col_ann <- data.frame(
  Condition = COND_ORDER,
  row.names = unname(COND_LABELS[COND_ORDER]),
  stringsAsFactors = FALSE
)
ann_colors <- list(
  Condition = setNames(COND_COLORS[COND_ORDER], COND_ORDER)
)

lim    <- max(abs(cor_mat))
breaks <- seq(-lim, lim, length.out = 101)
h_w    <- 6
h_h    <- max(7, length(d_order) * 0.3 + 4)

for (out_path in c(
  file.path(out_dir, "oldham_spearman_dmod_x_condition.png"),
  file.path(out_dir, "oldham_spearman_dmod_x_condition.pdf")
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
      "D Module × Oldham condition — Cell-level Spearman r\n",
      sprintf("n = %d cells with Oldham predictions", sum(cells_ok))
    )
  )
  dev.off()
}
cat("Saved: oldham_spearman_dmod_x_condition.{png,pdf}\n")
cat("Done. Output:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "11_oldham_results_plots.sessionInfo.txt"))
})
