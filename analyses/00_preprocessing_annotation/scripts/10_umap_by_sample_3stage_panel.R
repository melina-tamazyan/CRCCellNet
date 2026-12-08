#!/usr/bin/env Rscript
# 3-panel UMAP colored by patient sample, across the 3 pipeline stages of
# the Wang cohort object (same underlying data, different processing stages):
#   1. wang_seurat_origannot.rds   - raw merged (94,910 cells)
#   2. wang_lm_crc_origannot.rds   - QC-filtered, original annotations (61,566 cells)
#   3. wang_subtypes_umap.rds      - final canonical, subtype-annotated (61,566 cells)
# Loaded and plotted one at a time (each object is ~700 MB-1 GB) to limit
# peak memory, then combined into a single figure with patchwork.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results", "figures", "qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

make_panel <- function(path, title) {
  cat("Loading", path, "...\n")
  o <- readRDS(file.path(crc_base, path))
  cat("  ", ncol(o), "cells\n")
  p <- DimPlot(o, reduction = "umap", group.by = "sample", pt.size = 0.15, shuffle = TRUE) +
    ggtitle(sprintf("%s\n(%s cells)", title, format(ncol(o), big.mark = ","))) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.text = element_text(size = 8))
  rm(o); gc()
  p
}

p1 <- make_panel("data/rds/wang_seurat_origannot.rds", "1. Raw merged")
p2 <- make_panel("data/rds/wang_lm_crc_origannot.rds",  "2. QC-filtered, orig. annotation")
p3 <- make_panel("data/rds/wang_subtypes_umap.rds",     "3. Final canonical (subtype-annotated)")

panel <- p1 | p2 | p3
ggsave(file.path(out_dir, "umap_by_sample_3stage_panel.png"), panel,
       width = 21, height = 6.5, dpi = 200, bg = "white")
cat("\nSaved:", file.path(out_dir, "umap_by_sample_3stage_panel.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "10_umap_by_sample_3stage_panel.sessionInfo.txt"))
})
