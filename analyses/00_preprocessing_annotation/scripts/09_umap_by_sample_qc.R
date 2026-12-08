#!/usr/bin/env Rscript
# Quick QC: UMAP of wang_subtypes_umap.rds colored by patient and by library,
# to visually check batch mixing (no Harmony/CCA integration was applied to
# this embedding — see log.md discussion).

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results", "figures", "qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat("Loaded:", ncol(sc), "cells\n")

p1 <- DimPlot(sc, reduction = "umap", group.by = "sample", pt.size = 0.2, shuffle = TRUE) +
  ggtitle("Colored by patient (7 patients)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))

p2 <- DimPlot(sc, reduction = "umap", group.by = "orig.ident", pt.size = 0.2, shuffle = TRUE) +
  ggtitle("Colored by library (22 libraries)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.text = element_text(size = 6)) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))

p3 <- DimPlot(sc, reduction = "umap", group.by = "subset", pt.size = 0.2, shuffle = TRUE,
              cols = c("Liver Metastases" = "#D95F02", "Primary CRC" = "#1B7DB8")) +
  ggtitle("Colored by tissue") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))

panel <- p1 | p3 | p2
ggsave(file.path(out_dir, "umap_by_sample_qc.png"), panel, width = 20, height = 6, dpi = 200, bg = "white")
cat("Saved:", file.path(out_dir, "umap_by_sample_qc.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "09_umap_by_sample_qc.sessionInfo.txt"))
})
