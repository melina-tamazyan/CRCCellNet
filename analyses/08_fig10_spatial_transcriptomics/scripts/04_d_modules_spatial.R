#!/usr/bin/env Rscript
# Spatial images for Table_S2 D modules — pipeline-standard parameters.
# Follows the same conventions as plot_canonical_markers_spatial.R /
# plot_spatial_annotated_clusters.R:
#   pt.size.factor = 300, image.alpha = 0.4, alpha = c(0.1, 1)
#   per-sample: 5 x 5, dpi = 180
#   panel:      15 x 10, ncol = 3, dpi = 180
#   source RDS: wang_spatial_tme_subtypes.rds

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(RColorBrewer)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base  <- Sys.getenv("CRC_ROOT", ".")
rds_dir   <- file.path(crc_base, "data", "rds")
excel_in  <- file.path(crc_base, "papers", "raw", "Table_S2_D_modules.xlsx")
out_base  <- file.path(crc_base, "results", "figures", "d_modules", "spatial")

SAMPLE_LEVELS <- c("C1","C2","C3","C4","L1","L2")
RDBU          <- rev(brewer.pal(11, "RdBu"))

# ── 1. Gene lists ─────────────────────────────────────────────────────────────
cat("Reading D module gene lists ...\n")
raw            <- read_excel(excel_in, sheet = "Genes")
raw            <- as.data.frame(raw, stringsAsFactors = FALSE)
module_names   <- colnames(raw)                          # full labels
module_ids     <- sub(" .*", "", module_names)           # short: D1 … D28

gene_sets <- setNames(
  lapply(seq_along(module_names), function(i) {
    g <- trimws(as.character(raw[[i]]))
    unique(g[!is.na(g) & g != "NA" & nzchar(g)])
  }),
  module_ids
)
cat(sprintf("  %d modules loaded\n", length(gene_sets)))

# ── 2. Load spatial objects (pipeline-standard source) ────────────────────────
cat("Loading wang_spatial_tme_subtypes.rds ...\n")
sp_list <- readRDS(file.path(rds_dir, "wang_spatial_tme_subtypes.rds"))
cat(sprintf("  Samples: %s\n", paste(names(sp_list), collapse = ", ")))

# ── 3. Score each module on each sample ───────────────────────────────────────
cat("Scoring D modules on spatial data ...\n")

for (sname in SAMPLE_LEVELS) {
  sp       <- sp_list[[sname]]
  sp_feats <- rownames(sp)

  # set active assay to SCT if available
  if ("SCT" %in% Assays(sp)) DefaultAssay(sp) <- "SCT"

  cat(sprintf("  %s: %d spots | assay=%s\n", sname, ncol(sp), DefaultAssay(sp)))

  for (mid in module_ids) {
    genes_in <- intersect(gene_sets[[mid]], sp_feats)
    if (length(genes_in) < 5) next

    tmp  <- paste0("Dmod_", mid, "_tmp")
    sp   <- AddModuleScore(sp, features = list(genes_in), name = tmp)
    col  <- paste0(tmp, "1")
    sp[[paste0("score_", mid)]] <- sp@meta.data[[col]]
    sp@meta.data[[col]]         <- NULL
  }
  sp_list[[sname]] <- sp
}
cat("  Scoring done.\n")

# ── 4. Compute global 1–99th percentile limits per module ─────────────────────
valid_mids <- module_ids[sapply(module_ids, function(mid) {
  any(sapply(sp_list, function(sp) paste0("score_", mid) %in% colnames(sp@meta.data)))
})]

sp_lims <- setNames(lapply(valid_mids, function(mid) {
  col  <- paste0("score_", mid)
  vals <- unlist(lapply(sp_list, function(sp) {
    if (col %in% colnames(sp@meta.data)) sp@meta.data[[col]] else NULL
  }))
  quantile(vals, c(0.01, 0.99), na.rm = TRUE)
}), valid_mids)

# ── 5. Generate spatial images ────────────────────────────────────────────────
cat("Generating spatial images ...\n")

for (mid in valid_mids) {
  col   <- paste0("score_", mid)
  label <- module_names[match(mid, module_ids)]
  lims  <- sp_lims[[mid]]

  mod_dir <- file.path(out_base, mid)
  dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)

  sample_plots <- list()

  for (sname in SAMPLE_LEVELS) {
    sp  <- sp_list[[sname]]
    if (!col %in% colnames(sp@meta.data)) next
    imgs <- Images(sp)
    if (!length(imgs)) next

    p <- SpatialFeaturePlot(
      sp,
      features       = col,
      images         = imgs[1],
      pt.size.factor = 300,
      image.alpha    = 0.5
    ) +
      scale_fill_gradientn(
        colors = RDBU, limits = lims, oob = scales::squish, name = "Score"
      ) +
      ggtitle(sname) +
      theme(
        plot.title      = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.text     = element_text(size = 6),
        legend.key.size = unit(0.3, "cm")
      )

    ggsave(file.path(mod_dir, paste0(mid, "_spatial_", sname, ".png")),
           p, width = 5, height = 5, dpi = 180, bg = "white")

    sample_plots[[sname]] <- p +
      theme(legend.position = "none",
            plot.title      = element_text(size = 10))
  }

  # 6-sample panel (ncol = 3, pipeline convention)
  if (length(sample_plots) >= 1) {
    sp_panel <- wrap_plots(sample_plots, ncol = 3) +
      plot_annotation(
        title    = paste0(label, " — spatial score"),
        subtitle = "C1–C4: colon primary · L1–L2: liver metastasis",
        theme    = theme(
          plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
          plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")
        )
      )

    ggsave(file.path(mod_dir, paste0(mid, "_spatial_panel.png")),
           sp_panel, width = 15, height = 10, dpi = 180, bg = "white")
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_panel.pdf")),
           sp_panel, width = 15, height = 10, bg = "white")
  }

  cat(sprintf("  %s done (%d samples)\n", mid, length(sample_plots)))
}

cat("\nAll done. Outputs in:\n ", out_base, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_d_modules_spatial.sessionInfo.txt"))
})
