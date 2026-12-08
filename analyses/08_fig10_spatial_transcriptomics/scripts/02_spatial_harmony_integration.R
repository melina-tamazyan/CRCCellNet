# REPRODUCIBILITY NOTE: the original run had no set.seed(); random step: RunHarmony() (uses the global RNG when no seed is set).
# The seed used is unknown, so re-running can give slightly different results than the published outputs.
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(patchwork)
})

crc_base <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_in   <- file.path(crc_base, "data", "rds", "wang_spatial_tme_subtypes.rds")
out_dir  <- file.path(crc_base, "results", "figures", "spatial_integration")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SAMPLE_COL <- c(C1 = "#1B9E77", C2 = "#D95F02", C3 = "#7570B3",
                C4 = "#E7298A", L1 = "#66A61E", L2 = "#E6AB02")
SITE_COL   <- c(Colon = "#4DAF4A", Liver_met = "#E41A1C")

# ── 1. Load ───────────────────────────────────────────────────────────────────
cat("Loading spatial Seurat objects ...\n")
sp_list <- readRDS(rds_in)
cat("Samples:", paste(names(sp_list), collapse = ", "), "\n")

# ── 2. Tag metadata, set Spatial assay ───────────────────────────────────────
sp_list <- lapply(names(sp_list), function(s) {
  seu          <- sp_list[[s]]
  DefaultAssay(seu) <- "Spatial"
  seu$sample   <- s
  seu$site     <- ifelse(s %in% c("C1","C2","C3","C4"), "Colon", "Liver_met")
  cat("  ", s, ":", ncol(seu), "cells\n")
  seu
})
names(sp_list) <- c("C1","C2","C3","C4","L1","L2")

# ── 3. Merge ──────────────────────────────────────────────────────────────────
# Drop spatial images before merging — VisiumV1 objects were saved with an older
# Seurat that lacked the 'misc' slot; removing them avoids the version mismatch.
cat("Dropping images (version compat) ...\n")
sp_list <- lapply(sp_list, function(seu) {
  for (img in Images(seu)) seu[[img]] <- NULL
  seu
})

cat("Merging ...\n")
seu <- merge(sp_list[[1]], y = sp_list[-1],
             add.cell.ids = names(sp_list),
             merge.data   = TRUE)
seu <- JoinLayers(seu)
DefaultAssay(seu) <- "Spatial"
cat("Total:", ncol(seu), "cells |", nrow(seu), "genes\n")

# ── 4. Normalize → HVGs → Scale → PCA ────────────────────────────────────────
cat("Normalize + HVGs + PCA ...\n")
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 3000, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)

# ── 5. UMAP — before integration ─────────────────────────────────────────────
cat("UMAP before integration ...\n")
seu <- RunUMAP(seu, dims = 1:30, reduction = "pca",
               reduction.name = "umap.unintegrated", verbose = FALSE)

p1 <- DimPlot(seu, reduction = "umap.unintegrated",
              group.by = "sample", cols = SAMPLE_COL, pt.size = 0.3) +
  ggtitle("Before integration — sample") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p2 <- DimPlot(seu, reduction = "umap.unintegrated",
              group.by = "site", cols = SITE_COL, pt.size = 0.3) +
  ggtitle("Before integration — site") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p3 <- DimPlot(seu, reduction = "umap.unintegrated",
              group.by = "predicted.id", label = TRUE, repel = TRUE,
              label.size = 2.5, pt.size = 0.3) +
  NoLegend() +
  ggtitle("Before integration — cell type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_pre <- (p1 | p2) / p3
ggsave(file.path(out_dir, "umap_before_integration.png"),
       p_pre, width = 14, height = 12, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "umap_before_integration.pdf"),
       p_pre, width = 14, height = 12, bg = "white")
cat("Saved umap_before_integration\n")

# ── 6. Harmony ────────────────────────────────────────────────────────────────
cat("Running Harmony ...\n")
seu <- RunHarmony(seu,
                  group.by.vars  = "sample",
                  reduction      = "pca",
                  reduction.save = "harmony",
                  verbose        = FALSE)

# ── 7. UMAP — after integration ───────────────────────────────────────────────
cat("UMAP after integration ...\n")
seu <- RunUMAP(seu, dims = 1:30, reduction = "harmony",
               reduction.name = "umap.harmony", verbose = FALSE)

p4 <- DimPlot(seu, reduction = "umap.harmony",
              group.by = "sample", cols = SAMPLE_COL, pt.size = 0.3) +
  ggtitle("After Harmony — sample") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p5 <- DimPlot(seu, reduction = "umap.harmony",
              group.by = "site", cols = SITE_COL, pt.size = 0.3) +
  ggtitle("After Harmony — site") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p6 <- DimPlot(seu, reduction = "umap.harmony",
              group.by = "predicted.id", label = TRUE, repel = TRUE,
              label.size = 2.5, pt.size = 0.3) +
  NoLegend() +
  ggtitle("After Harmony — cell type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_post <- (p4 | p5) / p6
ggsave(file.path(out_dir, "umap_after_integration.png"),
       p_post, width = 14, height = 12, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "umap_after_integration.pdf"),
       p_post, width = 14, height = 12, bg = "white")
cat("Saved umap_after_integration\n")

# ── 8. Side-by-side panel ─────────────────────────────────────────────────────
p_panel <- (p1 | p4) / (p2 | p5) / (p3 | p6) +
  plot_annotation(
    title = "Wang spatial cohort — Harmony integration (6 samples, 22k spots)",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))
  )
ggsave(file.path(out_dir, "umap_integration_panel.png"),
       p_panel, width = 16, height = 18, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "umap_integration_panel.pdf"),
       p_panel, width = 16, height = 18, bg = "white")
cat("Saved umap_integration_panel\n")

# ── 9. Save integrated object ─────────────────────────────────────────────────
rds_out <- file.path(crc_base, "data", "rds",
                     "wang_spatial_harmony_integrated.rds")
saveRDS(seu, rds_out)
cat("Saved RDS:", rds_out, "\n")
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_spatial_harmony_integration.sessionInfo.txt"))
})
