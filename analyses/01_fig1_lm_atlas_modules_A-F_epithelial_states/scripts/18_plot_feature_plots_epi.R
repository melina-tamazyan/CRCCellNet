suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

crc_base <- path.expand(Sys.getenv("CRC_ROOT", "."))
out_dir  <- file.path(crc_base, "results", "figures", "epithelial", "annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Tumor_Epithelial_annotated.rds ...\n")
ep <- readRDS(file.path(crc_base, "data", "rds",
              "wang_subtypes_tme_atlas_by_celltype",
              "Tumor_Epithelial_annotated.rds"))
DefaultAssay(ep) <- "RNA"
cat("  Cells:", ncol(ep), "| UMAP dims:", nrow(Embeddings(ep, "umap")), "\n")

CLUSTER_LABELS <- c(
  "0" = "Epi Stem-like KRT4+",
  "1" = "Epi Progenitor NETO2+",
  "2" = "Epi Metabolic IFI44L+",
  "3" = "Epi Invasive IGF2+",
  "4" = "Epi Hepatocyte-like ALB+"
)

# Load pre-computed markers
markers_file <- file.path(crc_base, "results", "tables",
                           "epi_markers_go", "epi_all_markers.csv")
markers <- read.csv(markers_file, stringsAsFactors = FALSE)
if (all(markers$cluster %in% names(CLUSTER_LABELS)))
  markers$cluster <- CLUSTER_LABELS[as.character(markers$cluster)]

top5 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
  ungroup()

genes_to_plot <- unique(top5$gene)
cat("  Genes to plot:", length(genes_to_plot), "\n")

old <- list.files(out_dir, pattern = "^feature_", full.names = TRUE)
old <- old[grepl("\\.png$", old)]
if (length(old) > 0) {
  file.remove(old)
  cat("  Removed", length(old), "old feature plots\n")
}

for (g in genes_to_plot) {
  if (!g %in% rownames(ep)) {
    cat("  Skipping (not in object):", g, "\n")
    next
  }
  # Which subtype is this gene a marker for
  sub_lbl <- top5$cluster[top5$gene == g][1]

  p <- FeaturePlot(ep, features = g, pt.size = 0.25, order = TRUE,
                   reduction = "umap") +
    scale_color_gradientn(
      colors = c("lightgrey", "#e74c3c"),
      name   = "Expression"
    ) +
    ggtitle(paste0(g, "  [", sub_lbl, "]")) +
    theme(
      plot.title  = element_text(hjust = 0.5, face = "bold", size = 10),
      legend.position = "right"
    )

  ggsave(file.path(out_dir, paste0("feature_", g, ".png")),
         p, width = 7, height = 6, dpi = 150, bg = "white")
}

cat("Saved", length(genes_to_plot), "feature plots to:\n  ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "18_plot_feature_plots_epi.sessionInfo.txt"))
})
