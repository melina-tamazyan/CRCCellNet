suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

sp_rds  <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_spatial_tme_subtypes.rds")
out_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/spatial_transcriptomics/canonical_markers")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SAMPLE_LEVELS <- c("C1", "C2", "C3", "C4", "L1", "L2")

MARKERS <- list(
  Tumor_Epithelial = c("EPCAM", "KRT8", "KRT18", "CEACAM5"),
  Fibroblasts      = c("COL1A1", "DCN", "ACTA2"),
  Endothelial      = c("PECAM1", "VWF", "KDR"),
  Myeloid          = c("C1QA", "APOE", "S100A8", "IL1B", "HLA-DRA"),
  T_NK             = c("NKG7", "CTLA4", "GZMB", "PRF1"),
  B_cells          = c("IGKC", "JCHAIN", "MZB1", "MS4A1"),
  Mast_cells       = c("TPSAB1", "CPA3", "KIT")
)

cat("Loading spatial objects ...\n")
sp_list <- readRDS(sp_rds)

get_assay <- function(sp) if ("SCT" %in% Assays(sp)) "SCT" else "Spatial"

# TRUE if gene has any non-zero spots in this sample
is_expressed <- function(sp, gene, assay) {
  if (!gene %in% rownames(sp[[assay]])) return(FALSE)
  mat <- GetAssayData(sp, assay = assay, layer = "data")
  any(mat[gene, ] > 0)
}

for (ct_name in names(MARKERS)) {
  genes <- MARKERS[[ct_name]]
  cat("\n==", ct_name, "==\n")

  plots      <- list()
  kept_genes <- character(0)

  for (gene in genes) {
    gene_plots <- vector("list", length(SAMPLE_LEVELS))
    names(gene_plots) <- SAMPLE_LEVELS
    any_expressed <- FALSE

    for (sname in SAMPLE_LEVELS) {
      sp    <- sp_list[[sname]]
      assay <- get_assay(sp)

      if (!is_expressed(sp, gene, assay)) {
        cat("  skip:", sname, gene, "(zero)\n")
        gene_plots[[sname]] <- plot_spacer()
        next
      }

      DefaultAssay(sp) <- assay
      imgs <- Images(sp)
      if (length(imgs) == 0) { gene_plots[[sname]] <- plot_spacer(); next }

      gene_plots[[sname]] <- SpatialFeaturePlot(
        sp,
        features       = gene,
        images         = imgs[1],
        pt.size.factor = 300,
        image.alpha    = 0.4,
        alpha          = c(0.1, 1)
      ) +
        ggtitle(paste0(sname, " | ", gene)) +
        theme(
          plot.title      = element_text(hjust = 0.5, size = 9, face = "bold"),
          legend.text     = element_text(size = 6),
          legend.key.size = unit(0.3, "cm")
        )
      any_expressed <- TRUE
    }

    if (!any_expressed) {
      cat("  skip gene:", gene, "(zero in all samples)\n")
      next
    }

    plots      <- c(plots, gene_plots)
    kept_genes <- c(kept_genes, gene)
  }

  if (length(kept_genes) == 0) {
    cat("  No expressed genes — skipping panel\n")
    next
  }

  n_cols  <- length(SAMPLE_LEVELS)
  n_rows  <- length(kept_genes)
  p_panel <- wrap_plots(plots, ncol = n_cols) +
    plot_annotation(
      title    = paste0(ct_name, " — canonical markers"),
      subtitle = "Columns: samples C1–C4 (colon) · L1–L2 (liver met) | Rows: genes | blank = zero expression",
      theme    = theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40")
      )
    )

  h     <- max(4, n_rows * 4.5)
  w     <- n_cols * 4.5
  fname <- file.path(out_dir, paste0("markers_", ct_name))
  ggsave(paste0(fname, ".png"), p_panel, width = w, height = h,
         dpi = 180, bg = "white", limitsize = FALSE)
  ggsave(paste0(fname, ".pdf"), p_panel, width = w, height = h,
         bg = "white", limitsize = FALSE)
  cat("  Saved:", basename(fname), "\n")
}

cat("\nDone. Outputs in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_plot_canonical_markers_spatial.sessionInfo.txt"))
})
