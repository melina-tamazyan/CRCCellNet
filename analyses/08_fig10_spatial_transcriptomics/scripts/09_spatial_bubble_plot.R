#!/usr/bin/env Rscript
# spatial_bubble_plot.R
#
# Dot plot — protocol style (make_dotplot aesthetic):
#   Columns (top, 45°) = samples (C1–L2)
#   Rows   (right)     = broad cell types
#   Size               = fraction of spots with prediction score > THRESH
#   Color              = mean prediction score (rev RdBu, blue=low, red=high)
#   Legend             = bottom
#   Theme              = theme_classic

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

RDBU  <- rev(brewer.pal(11, "RdBu"))
THRESH <- 0.05   # spots with score > THRESH counted as "present"

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results/figures/spatial_transcriptomics/bubble")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SAMPLES <- c("C1","C2","C3","C4","L1","L2")

# broad cell-type scores from 01_label_transfer_spatial_broad_sct.R
obj_list <- readRDS(file.path(crc_base, "data/rds/wang_spatial_tme_subtypes.rds"))
if (!"prediction.score.Tumor...Epithelial" %in% colnames(obj_list[[1]]@meta.data))
  stop("No Tumor / Epithelial score in this object: run 01_label_transfer_spatial_broad_sct.R first.")

# score column and display label
CT_DEF <- list(
  list(col = "prediction.score.Tumor...Epithelial", label = "Tumor/Epi"),
  list(col = "prediction.score.T...NK.cells", label = "T & NK"),
  list(col = "prediction.score.Myeloid.cells", label = "Myeloid"),
  list(col = "prediction.score.Fibroblasts", label = "Fibroblasts"),
  list(col = "prediction.score.Endothelial", label = "Endothelial"),
  list(col = "prediction.score.B.cells", label = "B & Plasma"),
  list(col = "prediction.score.Mast.cells", label = "Mast")
)

# ── Compute stats per sample × cell type ──────────────────────────────────────
cat("Computing statistics per sample...\n")

score_df <- do.call(rbind, lapply(SAMPLES, function(samp) {
  md <- obj_list[[samp]]@meta.data
  do.call(rbind, lapply(CT_DEF, function(ct) {
    if (!ct$col %in% colnames(md)) return(NULL)
    vals <- md[[ct$col]]
    data.frame(
      sample     = samp,
      label      = ct$label,
      mean_score = mean(vals, na.rm = TRUE),
      pct_above  = mean(vals > THRESH, na.rm = TRUE) * 100,
      stringsAsFactors = FALSE
    )
  }))
}))

label_order <- sapply(CT_DEF, `[[`, "label")

score_df$sample <- factor(score_df$sample, levels = SAMPLES)

# ── Protocol-style dot plot builder ───────────────────────────────────────────
# Rows (left)    = samples (C1–L2)
# Columns (top, 45°) = cell types
# Size = pct_above (% spots > THRESH)  |  Color = mean_score (rev RdBu)
make_protocol_dot <- function(df, col_order, title_str,
                              max_size = 5, base_size = 11) {
  df$label <- factor(df$label, levels = col_order)

  ggplot(df, aes(x = label, y = sample, color = mean_score, size = pct_above)) +
    geom_point() +
    scale_color_gradientn(
      colors = RDBU,
      limits = c(0, max(df$mean_score, na.rm = TRUE)),
      name   = "Mean score",
      guide  = guide_colorbar(barwidth = 6, barheight = 0.5,
                              title.position = "top", title.hjust = 0.5)
    ) +
    scale_size_continuous(
      name   = "% spots > 0.05",
      range  = c(0.3, max_size),
      limits = c(0, 100),
      breaks = c(0, 25, 50, 75, 100)
    ) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(limits = rev(SAMPLES), position = "right") +
    labs(x = NULL, y = NULL, title = title_str) +
    theme_classic(base_size = base_size) +
    theme(
      axis.text.x     = element_text(angle = 45, hjust = 0, vjust = 0,
                                     size = base_size, lineheight = 0.85),
      axis.text.y     = element_text(size = base_size + 1, face = "bold"),
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 12),
      legend.position = "bottom",
      legend.text     = element_text(size = 9),
      legend.title    = element_text(size = 10),
      legend.box      = "horizontal",
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25)
    )
}

# ── Panel 1: broad cell types ─────────────────────────────────────────────────
p_broad  <- make_protocol_dot(score_df, label_order,
                              "Broad cell types — spatial prediction scores",
                              max_size = 8, base_size = 12)

ggsave(file.path(out_dir, "spatial_bubble_broad.png"),
       p_broad, width = 7, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "spatial_bubble_broad.pdf"),
       p_broad, width = 7, height = 5, bg = "white")
cat("Saved: spatial_bubble_broad.png\n")

cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "09_spatial_bubble_plot.sessionInfo.txt"))
})
