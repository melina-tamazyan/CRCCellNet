#!/usr/bin/env Rscript
# oldham_transfer_dotplot.R
#
# Dot plot of Oldham label-transfer prediction scores (ctrl/aFcRIIB/ipi/combo)
# across all 54 Wang CRC subtypes. Uses make_dotplot() protocol.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

COND_ORDER <- c("ctrl", "aFcRIIB", "ipi", "combo")

# ── Load Wang object with transfer scores ─────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
DefaultAssay(sc) <- "RNA"

# Load predictions from CSV and attach to sc
predictions_csv <- file.path(rds_dir, "oldham_wang_predictions.csv")
if (!file.exists(predictions_csv)) {
  stop("Predictions not found. Run oldham_label_transfer_wang.R first.")
}
preds <- read.csv(predictions_csv, row.names = 1)
score_cols <- paste0("prediction.score.", COND_ORDER)
sc <- AddMetaData(sc, metadata = preds)
cat(sprintf("  %d cells | predictions loaded\n", ncol(sc)))

# ── Add display names and ordered subtype factor ──────────────────────────────
display_vals <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
unmapped <- is.na(display_vals)
display_vals[unmapped] <- as.character(sc$subtype_final)[unmapped]
sc$subtype_display <- factor(display_vals, levels = ORDERED_DISPLAY)

# ── Dot plot: subtypes × condition scores ─────────────────────────────────────
cat("Making dot plot ...\n")

make_dotplot(
  sc         = sc,
  score_cols = score_cols,
  y_labels   = COND_ORDER,
  title      = paste0(
    "Oldham 2026 label-transfer scores — Wang CRC subtypes\n",
    "Color = avg prediction score  |  Size = % cells score > 0"
  ),
  out_path   = file.path(out_dir, "oldham_transfer_dotplot.png"),
  group_col  = "subtype_display",
  width      = 28,
  height     = 5
)

cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "10_oldham_transfer_dotplot.sessionInfo.txt"))
})
