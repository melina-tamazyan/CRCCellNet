#!/usr/bin/env Rscript
# Map metaGenes_28x40_33x40.csv (6 Module J metagenes) onto single-cell + spatial data.
# Single-cell: wang_subtypes_umap.rds
# Spatial:     wang_spatial_tme_subtypes.rds
# Spatial params: pt.size.factor=300, image.alpha=0.5, 5x5/dpi=180 per-sample, 15x10/ncol=3 panel

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

# ── Paths ──────────────────────────────────────────────────────────────────────
crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
csv_in   <- file.path(crc_base, "data", "csv", "metaGenes_28x40_33x40.csv")

out_base <- file.path(crc_base, "results", "figures", "metagenes_j")
out_sc   <- file.path(out_base, "single_cell")
out_sp   <- file.path(out_base, "spatial")
for (d in c(out_base, out_sc, out_sp)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

SAMPLE_LEVELS <- c("C1", "C2", "C3", "C4", "L1", "L2")
RDBU          <- rev(brewer.pal(11, "RdBu"))

# ── 1. Load gene lists ────────────────────────────────────────────────────────
cat("Reading metagene gene lists from CSV...\n")
raw <- read.csv(csv_in, stringsAsFactors = FALSE)

# Metagene column: "28 x 40", "29 x 40", ..., "33 x 40"
# Clean ID: strip spaces → "28x40", short ID → "MG28"
mg_raw <- sort(unique(raw$Metagene))
mg_ids <- sub(" x 40", "", mg_raw)       # "28", "29", ..., "33"
mg_ids <- paste0("M", mg_ids, "x40")    # "M28x40", "M29x40", ..., "M33x40"

mg_labels <- setNames(mg_ids, mg_ids)

gene_sets <- setNames(
  lapply(mg_raw, function(mg) {
    g <- trimws(raw$Symbol[raw$Metagene == mg])
    unique(g[!is.na(g) & nzchar(g)])
  }),
  mg_ids
)
cat(sprintf("  Loaded %d metagenes; gene counts: %s\n",
    length(gene_sets),
    paste(sapply(gene_sets, length), collapse = ", ")))

# ── 2. Load single-cell object ────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))
Idents(sc) <- "subtype_final"

# ── 3. AddModuleScore on single-cell ─────────────────────────────────────────
cat("Scoring metagenes on single-cell data...\n")
sc_feats <- rownames(sc)
score_cols <- character(length(mg_ids))
names(score_cols) <- mg_ids

for (mid in mg_ids) {
  genes_in <- intersect(gene_sets[[mid]], sc_feats)
  pct      <- round(100 * length(genes_in) / length(gene_sets[[mid]]))
  cat(sprintf("  %s: %d/%d genes (%d%%)\n",
      mid, length(genes_in), length(gene_sets[[mid]]), pct))
  if (length(genes_in) < 5) { score_cols[mid] <- NA; next }

  pfx <- paste0("MG_", mid, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  tmp <- paste0(pfx, "1")
  sc[[paste0("score_", mid)]] <- sc@meta.data[[tmp]]
  sc@meta.data[[tmp]] <- NULL
  score_cols[mid] <- paste0("score_", mid)
}
valid_mgs  <- mg_ids[!is.na(score_cols[mg_ids])]
score_cols <- score_cols[valid_mgs]
cat(sprintf("  %d metagenes scored.\n", length(valid_mgs)))

# ── 4. Feature plots (individual) ─────────────────────────────────────────────
cat("Generating individual feature plots...\n")
for (mid in valid_mgs) {
  p <- FeaturePlot(sc, features = score_cols[mid], pt.size = 0.3, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(mg_labels[mid]) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "right")
  ggsave(file.path(out_sc, paste0("featureplot_", mid, ".png")),
         p, width = 6, height = 5, dpi = 200, bg = "white")
}

# ── 5. Combined panel (2 × 3) ─────────────────────────────────────────────────
cat("Generating combined feature plot panel...\n")
fp_list <- lapply(valid_mgs, function(mid) {
  FeaturePlot(sc, features = score_cols[mid], pt.size = 0.1, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(mg_labels[mid]) +
    theme(plot.title      = element_text(hjust = 0.5, size = 8, face = "bold"),
          legend.position = "none",
          axis.title = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank())
})
panel_sc <- wrap_plots(fp_list, ncol = 3) +
  plot_annotation(title = "Module J metagenes — Single-cell UMAP",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13)))
ggsave(file.path(out_sc, "featureplot_panel_2x3.png"),
       panel_sc, width = 12, height = 8, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "featureplot_panel_2x3.pdf"),
       panel_sc, width = 12, height = 8, bg = "white")

# ── 6. Dot plot — metagenes × subtypes ───────────────────────────────────────
cat("Generating dot plot (metagenes × subtypes)...\n")
all_subs    <- levels(factor(sc$subtype_final))
palette_sub <- MANUSCRIPT_PALETTE[intersect(names(MANUSCRIPT_PALETTE), all_subs)]
ordered_subs <- c(names(palette_sub), setdiff(all_subs, names(palette_sub)))
sc$subtype_final <- factor(sc$subtype_final, levels = ordered_subs)
Idents(sc) <- "subtype_final"

dp_sub <- DotPlot(sc, features = score_cols[valid_mgs],
                  group.by = "subtype_final", dot.scale = 6) +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  scale_x_discrete(labels = setNames(valid_mgs, score_cols[valid_mgs])) +
  labs(x = "Metagene", y = NULL, title = "Module J metagene scores × cell subtypes") +
  theme_classic() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y  = element_text(size = 7),
        plot.title   = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position = "right")
ggsave(file.path(out_sc, "dotplot_metagenes_x_subtypes.png"),
       dp_sub, width = 10, height = 14, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "dotplot_metagenes_x_subtypes.pdf"),
       dp_sub, width = 10, height = 14, bg = "white")

# ── 7. Dot plot — metagenes × cell types ─────────────────────────────────────
cat("Generating dot plot (metagenes × cell types)...\n")
dp_ct <- DotPlot(sc, features = score_cols[valid_mgs],
                 group.by = "cell_type", dot.scale = 6) +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  scale_x_discrete(labels = setNames(valid_mgs, score_cols[valid_mgs])) +
  labs(x = "Metagene", y = NULL, title = "Module J metagene scores × cell types") +
  theme_classic() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y  = element_text(size = 9),
        plot.title   = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position = "right")
ggsave(file.path(out_sc, "dotplot_metagenes_x_celltypes.png"),
       dp_ct, width = 10, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "dotplot_metagenes_x_celltypes.pdf"),
       dp_ct, width = 10, height = 6, bg = "white")
cat("  Single-cell outputs saved.\n")

# ── 8. Load spatial object ────────────────────────────────────────────────────
cat("Loading wang_spatial_tme_subtypes.rds ...\n")
sp_list <- readRDS(file.path(rds_dir, "wang_spatial_tme_subtypes.rds"))
cat(sprintf("  Samples: %s\n", paste(names(sp_list), collapse = ", ")))

# ── 9. AddModuleScore on spatial ──────────────────────────────────────────────
cat("Scoring metagenes on spatial data...\n")
for (sname in SAMPLE_LEVELS) {
  sp       <- sp_list[[sname]]
  sp_feats <- rownames(sp)
  cat(sprintf("  %s: %d spots\n", sname, ncol(sp)))
  for (mid in valid_mgs) {
    genes_in <- intersect(gene_sets[[mid]], sp_feats)
    if (length(genes_in) < 5) next
    pfx <- paste0("MG_", mid, "_tmp")
    sp  <- AddModuleScore(sp, features = list(genes_in), name = pfx)
    tmp <- paste0(pfx, "1")
    sp[[paste0("score_", mid)]] <- sp@meta.data[[tmp]]
    sp@meta.data[[tmp]] <- NULL
  }
  sp_list[[sname]] <- sp
}
cat("  Spatial scoring done.\n")

# ── 10. Spatial images per metagene ───────────────────────────────────────────
cat("Generating spatial panels per metagene...\n")

# Global colour limits: 1st–99th percentile across all samples per metagene
sp_score_range <- lapply(valid_mgs, function(mid) {
  col  <- paste0("score_", mid)
  vals <- unlist(lapply(sp_list, function(sp) {
    if (col %in% colnames(sp@meta.data)) sp@meta.data[[col]] else NULL
  }))
  quantile(vals, c(0.01, 0.99), na.rm = TRUE)
})
names(sp_score_range) <- valid_mgs

for (mid in valid_mgs) {
  col   <- paste0("score_", mid)
  label <- mg_labels[mid]
  lims  <- sp_score_range[[mid]]

  mod_dir <- file.path(out_sp, mid)
  dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)

  sample_plots <- lapply(SAMPLE_LEVELS, function(sname) {
    sp  <- sp_list[[sname]]
    if (!col %in% colnames(sp@meta.data)) return(NULL)
    img <- Images(sp)
    if (!length(img)) return(NULL)
    SpatialFeaturePlot(sp, features = col, images = img[1],
                       pt.size.factor = 300, image.alpha = 0.5) +
      scale_fill_gradientn(colors = RDBU, limits = lims, oob = scales::squish,
                           name = "Score") +
      ggtitle(sname) +
      theme(plot.title        = element_text(hjust = 0.5, face = "bold", size = 9),
            legend.position   = "right",
            legend.key.height = unit(0.5, "cm"),
            legend.text       = element_text(size = 6))
  })
  names(sample_plots) <- SAMPLE_LEVELS

  # Per-sample 5×5
  for (sname in SAMPLE_LEVELS) {
    p <- sample_plots[[sname]]
    if (is.null(p)) next
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_", sname, ".png")),
           p, width = 5, height = 5, dpi = 180, bg = "white")
  }

  # 6-sample panel 15×10 ncol=3
  valid_sp <- Filter(Negate(is.null), sample_plots)
  if (length(valid_sp) >= 1) {
    panel_sp <- lapply(valid_sp, function(p)
      p + theme(legend.position = "none",
                plot.title = element_text(hjust = 0.5, size = 8, face = "bold")))
    sp_panel <- wrap_plots(panel_sp, ncol = 3) +
      plot_annotation(title = paste0(label, " — spatial score"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)))
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_panel.png")),
           sp_panel, width = 15, height = 10, dpi = 180, bg = "white")
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_panel.pdf")),
           sp_panel, width = 15, height = 10, bg = "white")
  }
  cat(sprintf("  %s spatial done.\n", mid))
}

# ── 11. Megapanel (all 6 metagenes × 6 samples) ───────────────────────────────
cat("Assembling spatial megapanel...\n")
library(png)
library(grid)

png_to_gg <- function(path) {
  img <- png::readPNG(path)
  ggplot() +
    annotation_custom(grid::rasterGrob(img, width = unit(1, "npc"), height = unit(1, "npc"))) +
    theme_void()
}

mega_list <- lapply(valid_mgs, function(mid) {
  f <- file.path(out_sp, mid, paste0(mid, "_spatial_panel.png"))
  if (file.exists(f)) png_to_gg(f) else NULL
})
mega_list <- Filter(Negate(is.null), mega_list)

if (length(mega_list) > 0) {
  ncol_mega <- 2
  nrow_mega <- ceiling(length(mega_list) / ncol_mega)
  megapanel  <- wrap_plots(mega_list, ncol = ncol_mega) +
    plot_annotation(title = "Module J metagenes — spatial scores (Wang cohort)",
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))
  ggsave(file.path(out_sp, "all_metagenes_j_spatial_panel.png"),
         megapanel, width = 30, height = nrow_mega * 10, dpi = 150, bg = "white")
  cat("  Megapanel saved.\n")
}

cat("\nDone. Outputs:\n")
cat("  Single-cell:", out_sc, "\n")
cat("  Spatial:    ", out_sp, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_metagenes_j_mapping.sessionInfo.txt"))
})
