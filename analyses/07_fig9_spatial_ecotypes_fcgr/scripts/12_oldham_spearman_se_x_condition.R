#!/usr/bin/env Rscript
# oldham_spearman_se_x_condition.R
#
# Spearman correlation heatmap: SE1–SE9 × 4 Oldham condition scores
# Mirrors plot_se_d_spearman_heatmap.R pattern (SE in ICI-response order).
# Restricted to cells with Oldham predictions (all 61,566 cells matched).
#
# Inputs:
#   data/rds/wang_subtypes_umap.rds
#   data/rds/oldham_wang_predictions.csv
#   papers/raw/SE_consensus_markers.rds
# Outputs:
#   results/figures/oldham_validation/oldham_spearman_se_x_condition.{png,pdf}
#   results/tables/oldham_validation/oldham_spearman_se_x_condition.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(pheatmap)
  library(RColorBrewer)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr/manuscript_figure_utils.R"))

out_dir <- file.path(crc_base, "results/figures/oldham_validation")
tbl_dir <- file.path(crc_base, "results/tables/oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

RDBU <- rev(brewer.pal(11, "RdBu"))

SE_ICI_ORDER <- c("SE8","SE7","SE2","SE1","SE6","SE3","SE5","SE9","SE4")
ICI_LABEL    <- c(
  SE8 = "ICI Response", SE7 = "ICI Response",
  SE2 = "Intermediate", SE1 = "Intermediate",
  SE6 = "Intermediate", SE3 = "Intermediate",
  SE5 = "Resistance",   SE9 = "Resistance",
  SE4 = "Resistance"
)
SE_COLORS <- c(
  SE1="#D53E4F", SE2="#F46D43", SE3="#FDAE61", SE4="#FEE08B",
  SE5="#E6F598", SE6="#ABDDA4", SE7="#66C2A5", SE8="#3288BD", SE9="#5E4FA2"
)

COND_ORDER  <- c("ctrl", "aFcRIIB", "ipi", "combo")
COND_LABELS <- c(ctrl = "Control", aFcRIIB = "anti-FcgRIIB",
                 ipi  = "Ipilimumab", combo = "Combo")
COND_COLS_IN_CSV <- paste0("prediction.score.", COND_ORDER)
COND_META_COLS   <- paste0("oldham_", COND_ORDER, "_score")
COND_COLORS <- c(ctrl = "#AAAAAA", aFcRIIB = "#4393C3",
                 ipi  = "#D6604D", combo   = "#762A83")

# ── 1. Load Seurat + add Oldham condition scores ───────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
DefaultAssay(sc) <- "RNA"

cat("Loading Oldham predictions...\n")
pred   <- read.csv(file.path(crc_base, "data/rds/oldham_wang_predictions.csv"),
                   row.names = 1, check.names = FALSE)
shared <- intersect(colnames(sc), rownames(pred))
cat(sprintf("  %d shared cells\n", length(shared)))

for (i in seq_along(COND_ORDER)) {
  vals <- rep(NA_real_, ncol(sc))
  names(vals) <- colnames(sc)
  vals[shared] <- pred[shared, COND_COLS_IN_CSV[i]]
  sc[[COND_META_COLS[i]]] <- vals
}

# ── 2. Score SE ecotypes ───────────────────────────────────────────────────────
cat("Loading SE consensus markers...\n")
se_markers <- readRDS(file.path(crc_base, "papers/raw/SE_consensus_markers.rds"))
se_names   <- SE_ICI_ORDER[SE_ICI_ORDER %in% names(se_markers)]
all_feats  <- rownames(sc)

cat("Scoring SE ecotypes...\n")
valid_se     <- character(0)
se_score_cols <- character(0)
for (se in se_names) {
  genes_in <- intersect(se_markers[[se]], all_feats)
  if (length(genes_in) < 5) { cat(sprintf("  %s: <5 genes, skipped\n", se)); next }
  pfx   <- paste0("SE_", se, "_tmp")
  sc    <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  final <- paste0("SE_", se, "_score")
  sc@meta.data[[final]]            <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_se      <- c(valid_se, se)
  se_score_cols <- c(se_score_cols, final)
  cat(sprintf("  %s: %d genes\n", se, length(genes_in)))
}
cat(sprintf("  %d SEs scored\n", length(valid_se)))

# ── 3. Compute Spearman r ─────────────────────────────────────────────────────
cat("\nComputing Spearman correlations...\n")
md       <- sc@meta.data
cells_ok <- !is.na(md[[COND_META_COLS[1]]])
cat(sprintf("  Using %d cells with Oldham predictions\n", sum(cells_ok)))

se_mat   <- as.matrix(md[cells_ok, se_score_cols])
cond_mat <- as.matrix(md[cells_ok, COND_META_COLS])
colnames(se_mat)   <- valid_se
colnames(cond_mat) <- COND_ORDER

rank_se   <- apply(se_mat,   2, rank, na.last = "keep")
rank_cond <- apply(cond_mat, 2, rank, na.last = "keep")

# cor_mat: rows = SE, cols = conditions
cor_mat <- cor(rank_se, rank_cond, method = "pearson",
               use = "pairwise.complete.obs")

# Order rows by ICI gradient, cols by condition order
se_order  <- SE_ICI_ORDER[SE_ICI_ORDER %in% rownames(cor_mat)]
cor_mat   <- cor_mat[se_order, COND_ORDER]
colnames(cor_mat) <- unname(COND_LABELS[COND_ORDER])

cat(sprintf("  Spearman r range: [%.3f, %.3f]\n", min(cor_mat), max(cor_mat)))

csv_out <- file.path(tbl_dir, "oldham_spearman_se_x_condition.csv")
write.csv(round(cor_mat, 6), csv_out)
cat("  CSV saved:", basename(csv_out), "\n")

# ── 4. Annotations ────────────────────────────────────────────────────────────
row_ann <- data.frame(
  SE          = se_order,
  ICIGradient = ICI_LABEL[se_order],
  row.names   = se_order,
  stringsAsFactors = FALSE
)
col_ann <- data.frame(
  Condition = COND_ORDER,
  row.names = unname(COND_LABELS[COND_ORDER]),
  stringsAsFactors = FALSE
)
ann_colors <- list(
  SE          = setNames(SE_COLORS[se_order], se_order),
  ICIGradient = c("ICI Response" = "#2166AC",
                  "Intermediate" = "#92C5DE",
                  "Resistance"   = "#B2182B"),
  Condition   = setNames(COND_COLORS[COND_ORDER], COND_ORDER)
)

lim    <- max(abs(cor_mat))
breaks <- seq(-lim, lim, length.out = 101)
h_w    <- 6
h_h    <- max(5, length(se_order) * 0.55 + 3)

# ── 5. Plot ───────────────────────────────────────────────────────────────────
for (out_path in c(
  file.path(out_dir, "oldham_spearman_se_x_condition.png"),
  file.path(out_dir, "oldham_spearman_se_x_condition.pdf")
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
    annotation_row    = row_ann,
    annotation_col    = col_ann,
    annotation_colors = ann_colors,
    show_rownames     = TRUE,
    show_colnames     = TRUE,
    fontsize          = 10,
    fontsize_row      = 10,
    fontsize_col      = 10,
    border_color      = NA,
    main = paste0(
      "SE x Oldham condition — Cell-level Spearman r\n",
      sprintf("n = %d cells with Oldham predictions", sum(cells_ok))
    )
  )
  dev.off()
}
cat("Saved: oldham_spearman_se_x_condition.{png,pdf}\n")
cat("Done. Output:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "12_oldham_spearman_se_x_condition.sessionInfo.txt"))
})
