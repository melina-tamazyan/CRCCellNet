#!/usr/bin/env Rscript
# Exploratory test: does Harmony integration (batch = patient "sample")
# change the UMAP, especially the patient-dominated epithelial island we
# flagged? Does NOT touch/overwrite the canonical wang_subtypes_umap.rds.
# Saves a side-by-side comparison figure and a separate test object.

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(patchwork)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results", "figures", "qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat("  ", ncol(sc), "cells;  existing reductions:", paste(Reductions(sc), collapse=", "), "\n")

N_PCS <- 20  # exploratory choice, not re-deriving the elbow/jackstraw consensus
set.seed(42)
cat("\nRunning Harmony (batch = patient 'sample', ", N_PCS, "PCs)...\n")
sc <- RunHarmony(sc, group.by.vars = "sample", reduction.use = "pca",
                 dims.use = 1:N_PCS, reduction.save = "harmony")
cat("Harmony done. Running UMAP on harmony-corrected dims...\n")
sc <- RunUMAP(sc, reduction = "harmony", dims = 1:N_PCS,
              reduction.name = "umap_harmony", reduction.key = "harmonyUMAP_")

cat("Saving test object (data/rds/wang_subtypes_umap_harmony_TEST.rds)...\n")
saveRDS(sc, file.path(crc_base, "data/rds/wang_subtypes_umap_harmony_TEST.rds"))

cat("Building comparison panel...\n")
p1 <- DimPlot(sc, reduction = "umap", group.by = "sample", pt.size = 0.15, shuffle = TRUE) +
  ggtitle("Original (no integration) — by patient") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11), legend.position = "none")
p2 <- DimPlot(sc, reduction = "umap_harmony", group.by = "sample", pt.size = 0.15, shuffle = TRUE) +
  ggtitle("Harmony-integrated — by patient") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11), legend.text = element_text(size = 8))
p3 <- DimPlot(sc, reduction = "umap", group.by = "celltype", pt.size = 0.15, shuffle = TRUE) +
  ggtitle("Original (no integration) — by cell type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11), legend.position = "none")
p4 <- DimPlot(sc, reduction = "umap_harmony", group.by = "celltype", pt.size = 0.15, shuffle = TRUE) +
  ggtitle("Harmony-integrated — by cell type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11), legend.text = element_text(size = 8))

panel <- (p1 | p2) / (p3 | p4)
ggsave(file.path(out_dir, "umap_harmony_comparison.png"), panel,
       width = 14, height = 12, dpi = 200, bg = "white")
cat("\nSaved:", file.path(out_dir, "umap_harmony_comparison.png"), "\n")
cat("All done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_test_harmony_integration.sessionInfo.txt"))
})
