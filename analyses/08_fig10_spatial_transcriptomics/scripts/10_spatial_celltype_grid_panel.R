#!/usr/bin/env Rscript
# spatial_celltype_grid_panel.R
#
# 6-row × 7-column panel: rows = samples (C1-L2), columns = broad cell types.
# Each subplot: all spots colored by continuous prediction score (0→1),
# gradient from grey95 to the canonical CELLTYPE_PALETTE color.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(RColorBrewer)
})

RDBU <- rev(brewer.pal(11, "RdBu"))

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results/figures/spatial_transcriptomics/celltype_grid")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# broad cell-type scores from 01_label_transfer_spatial_broad_sct.R
obj_list <- readRDS(file.path(crc_base, "data/rds/wang_spatial_tme_subtypes.rds"))
SAMPLES  <- c("C1","C2","C3","C4","L1","L2")
if (!"prediction.score.Tumor...Epithelial" %in% colnames(obj_list[[1]]@meta.data))
  stop("No Tumor / Epithelial score in this object: run 01_label_transfer_spatial_broad_sct.R first.")

# ── Cell type → score column + display name + color ──────────────────────────
darken_color <- function(col, factor = 0.60) {
  v <- col2rgb(col) / 255
  rgb(v[1] * factor, v[2] * factor, v[3] * factor)
}

CT_META <- list(
  list(score_col = "prediction.score.Tumor...Epithelial", label = "Tumor /\nEpithelial", color = CELLTYPE_PALETTE[["Tumor / Epithelial"]], darken = FALSE),
  list(score_col = "prediction.score.T...NK.cells",       label = "T & NK\ncells",       color = CELLTYPE_PALETTE[["T & NK cells"]],       darken = TRUE),
  list(score_col = "prediction.score.Myeloid.cells",      label = "Myeloid\ncells",      color = CELLTYPE_PALETTE[["Myeloid cells"]],      darken = FALSE),
  list(score_col = "prediction.score.Fibroblasts",        label = "Fibro-\nblasts",      color = CELLTYPE_PALETTE[["Fibroblasts"]],        darken = FALSE),
  list(score_col = "prediction.score.Endothelial",        label = "Endo-\nthelial",      color = CELLTYPE_PALETTE[["Endothelial"]],        darken = FALSE),
  list(score_col = "prediction.score.B.cells",            label = "B &\nplasma",         color = CELLTYPE_PALETTE[["B cells"]],            darken = FALSE),
  list(score_col = "prediction.score.Mast.cells",         label = "Mast\ncells",         color = CELLTYPE_PALETTE[["Mast cells"]],         darken = FALSE)
)
N_CT  <- length(CT_META)
PT_SZ <- 1.2

# ── Compute global 2–98th percentile limits per cell type across all samples ──
cat("Computing score limits ...\n")
for (ct in CT_META) {
  vals <- unlist(lapply(obj_list, function(s) s@meta.data[[ct$score_col]]))
  ct$limits <- quantile(vals, c(0.02, 0.98), na.rm = TRUE)
}
# recompute into CT_META list properly
CT_META <- lapply(CT_META, function(ct) {
  vals <- unlist(lapply(obj_list, function(s) s@meta.data[[ct$score_col]]))
  ct$limits <- quantile(vals, c(0.02, 0.98), na.rm = TRUE)
  ct
})

# ── Build one subplot per sample × cell type ──────────────────────────────────
cat("Building subplots ...\n")

make_spot_plot <- function(obj, score_col, ct_color, limits, palette = "rdbu",
                           darken = FALSE,
                           show_col_title = FALSE, col_title = "",
                           show_row_label = FALSE, row_label = "") {
  md <- obj@meta.data
  df <- data.frame(
    x     =  md$imagecol,
    y     = -md$imagerow,
    score =  md[[score_col]]
  )

  pal_colors <- if (palette == "rdbu") {
    RDBU
  } else if (darken) {
    c("grey92", ct_color, darken_color(ct_color, 0.60))
  } else {
    c("grey92", ct_color)
  }

  p <- ggplot(df, aes(x = x, y = y, color = score)) +
    geom_point(size = PT_SZ, stroke = 0, shape = 16, alpha = 0.9) +
    scale_color_gradientn(
      colors = pal_colors,
      limits = limits,
      oob    = scales::squish,
      name   = "Score"
    ) +
    coord_fixed() +
    theme_void() +
    theme(
      plot.margin     = margin(1, 1, 1, 1),
      legend.position = "none"
    )

  if (show_col_title)
    p <- p + labs(title = col_title) +
      theme(plot.title = element_text(hjust = 0.5, size = 7.5,
                                      face = "bold", margin = margin(b = 2)))
  if (show_row_label)
    p <- p + labs(tag = row_label) +
      theme(plot.tag = element_text(size = 8, face = "bold", hjust = 1),
            plot.tag.position = c(0, 0.5))
  p
}

# darken_mode: "none" = 2-stop original, "all" = 3-stop for every ct,
#              "selective" = 3-stop only where ct$darken == TRUE
build_plots <- function(palette, darken_mode = "none") {
  plots <- list()
  for (ri in seq_along(SAMPLES)) {
    samp <- SAMPLES[ri]
    obj  <- obj_list[[samp]]
    for (ci in seq_along(CT_META)) {
      ct       <- CT_META[[ci]]
      show_top <- (ri == 1)
      show_lft <- (ci == 1)
      use_dark <- switch(darken_mode,
        all       = (palette != "rdbu"),
        selective = (palette != "rdbu" && isTRUE(ct$darken)),
        FALSE
      )
      p <- make_spot_plot(obj,
                          score_col      = ct$score_col,
                          ct_color       = ct$color,
                          limits         = ct$limits,
                          palette        = palette,
                          darken         = use_dark,
                          show_col_title = show_top,
                          col_title      = ct$label,
                          show_row_label = show_lft,
                          row_label      = samp)
      plots[[(ri - 1) * N_CT + ci]] <- p
    }
    cat(sprintf("  %s done\n", samp))
  }
  plots
}

w <- N_CT * 2.6 + 0.4
h <- length(SAMPLES) * 2.8 + 0.6

save_panel <- function(plots, slug, title_str) {
  panel <- wrap_plots(plots, nrow = length(SAMPLES), ncol = N_CT) +
    plot_annotation(
      title = title_str,
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12, margin = margin(b = 6))
      )
    )
  ggsave(file.path(out_dir, paste0(slug, ".png")), panel, width = w, height = h, dpi = 180, bg = "white")
  ggsave(file.path(out_dir, paste0(slug, ".pdf")), panel, width = w, height = h, bg = "white")
  cat(sprintf("Saved: %s.png/.pdf  (%.1f × %.1f in)\n", slug, w, h))
}

# ── RdBu version ──────────────────────────────────────────────────────────────
cat("Building subplots — RdBu ...\n")
save_panel(build_plots("rdbu", darken_mode = "none"),
           "celltype_grid_panel_rdbu",
           "Broad cell type prediction scores — spatial (C1–L2) · RdBu")

# ── Cell-type color version (all darker) ──────────────────────────────────────
cat("Building subplots — cell-type colors, all darker ...\n")
save_panel(build_plots("ctcolor", darken_mode = "all"),
           "celltype_grid_panel",
           "Broad cell type prediction scores — spatial (C1–L2)")

# ── Cell-type color version (T & NK only darker) ──────────────────────────────
cat("Building subplots — cell-type colors, T & NK darker ...\n")
save_panel(build_plots("ctcolor", darken_mode = "selective"),
           "celltype_grid_panel_tcell_dark",
           "Broad cell type prediction scores — spatial (C1–L2) · T & NK highlighted")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "10_spatial_celltype_grid_panel.sessionInfo.txt"))
})
