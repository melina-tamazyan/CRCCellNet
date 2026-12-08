#!/usr/bin/env Rscript
# Map Table_S2 D modules (NMF spot programs) onto single-cell + spatial data.
# Outputs: feature plots, dot plot, and spatial images per sample.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(dplyr)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base  <- Sys.getenv("CRC_ROOT", ".")
rds_dir   <- file.path(crc_base, "data", "rds")
excel_in  <- file.path(crc_base, "papers", "raw", "Table_S2_D_modules.xlsx")

out_base  <- file.path(crc_base, "results", "figures", "d_modules")
out_sc    <- file.path(out_base, "single_cell")
out_sp    <- file.path(out_base, "spatial")
for (d in c(out_base, out_sc, out_sp)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

SAMPLE_LEVELS <- c("C1","C2","C3","C4","L1","L2")

# ── 1. Load D module gene lists ────────────────────────────────────────────────
cat("Reading D module gene lists from Excel...\n")
raw <- read_excel(excel_in, sheet = "Genes")
raw <- as.data.frame(raw, stringsAsFactors = FALSE)

# Column headers contain module names (e.g. "D1 (LIV-spot)", "D2", ...)
# Extract clean names and gene lists
module_names_raw <- colnames(raw)
# Clean: "D1 (LIV-spot)" → "D1"  (keep annotation in label)
module_labels <- module_names_raw  # keep full label for plot titles
module_ids    <- sub(" .*", "", module_names_raw)  # short ID: D1, D2, ..., D28

gene_sets <- lapply(seq_along(module_names_raw), function(i) {
  g <- trimws(as.character(raw[[i]]))
  unique(g[!is.na(g) & g != "NA" & nzchar(g)])
})
names(gene_sets) <- module_ids
cat(sprintf("  Loaded %d modules; gene counts %d–%d\n",
    length(gene_sets), min(lengths(gene_sets)), max(lengths(gene_sets))))

# ── 2. Load canonical single-cell object ──────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

# Confirm subtype column
if (!"subtype_final" %in% colnames(sc@meta.data)) {
  stop("Column 'subtype_final' not found. Check the RDS object.")
}
Idents(sc) <- "subtype_final"

# ── 3. Score D modules on single-cell data ────────────────────────────────────
cat("Running AddModuleScore for all D modules...\n")
features_all <- rownames(sc)

score_cols <- character(length(gene_sets))
names(score_cols) <- module_ids

for (mid in module_ids) {
  genes_in <- intersect(gene_sets[[mid]], features_all)
  pct      <- round(100 * length(genes_in) / length(gene_sets[[mid]]))
  cat(sprintf("  %s: %d/%d genes found (%d%%)\n",
      mid, length(genes_in), length(gene_sets[[mid]]), pct))

  if (length(genes_in) < 5) {
    warning("Skipping ", mid, ": fewer than 5 genes in object.")
    score_cols[mid] <- NA
    next
  }

  tmp_prefix <- paste0("Dmod_", mid, "_tmp")
  sc <- AddModuleScore(sc, features = list(genes_in), name = tmp_prefix)
  tmp_col <- paste0(tmp_prefix, "1")
  sc[[paste0("score_", mid)]] <- sc@meta.data[[tmp_col]]
  sc@meta.data[[tmp_col]] <- NULL
  score_cols[mid] <- paste0("score_", mid)
}

# Drop modules that had no score
valid_mods <- module_ids[!is.na(score_cols[module_ids])]
score_cols  <- score_cols[valid_mods]
cat(sprintf("  %d modules scored successfully.\n", length(valid_mods)))

# ── 4. Feature plots (UMAP) ───────────────────────────────────────────────────
cat("Generating feature plots...\n")
rdbu <- rev(brewer.pal(11, "RdBu"))

for (mid in valid_mods) {
  col   <- score_cols[mid]
  label <- module_labels[match(mid, module_ids)]

  p <- FeaturePlot(sc, features = col, pt.size = 0.3, order = TRUE) +
    scale_color_gradientn(colors = rdbu, name = "Score") +
    ggtitle(label) +
    theme(plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "right")

  ggsave(file.path(out_sc, paste0("featureplot_", mid, ".png")),
         p, width = 6, height = 5, dpi = 200, bg = "white")
}
cat("  Feature plots saved.\n")

# ── 5. Combined panel of all feature plots ────────────────────────────────────
cat("Generating combined feature plot panel...\n")
fp_list <- lapply(valid_mods, function(mid) {
  col   <- score_cols[mid]
  label <- module_labels[match(mid, module_ids)]
  FeaturePlot(sc, features = col, pt.size = 0.1, order = TRUE) +
    scale_color_gradientn(colors = rdbu, name = "Score") +
    ggtitle(label) +
    theme(plot.title      = element_text(hjust = 0.5, size = 7, face = "bold"),
          legend.position = "none",
          axis.title      = element_blank(),
          axis.text       = element_blank(),
          axis.ticks      = element_blank())
})

ncols  <- 7
nrows  <- ceiling(length(fp_list) / ncols)
panel  <- wrap_plots(fp_list, ncol = ncols) +
  plot_annotation(title = "D module scores — Single-cell UMAP",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))

ggsave(file.path(out_sc, "featureplot_panel_all.png"),
       panel, width = ncols * 4, height = nrows * 3.5, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "featureplot_panel_all.pdf"),
       panel, width = ncols * 4, height = nrows * 3.5, bg = "white")
cat("  Feature panel saved.\n")

# ── 6. Dot plot — all D modules × subtypes ───────────────────────────────────
cat("Generating dot plot...\n")

# Order subtypes consistently from palette
all_subtypes <- levels(factor(sc$subtype_final))
palette_sub  <- MANUSCRIPT_PALETTE[intersect(names(MANUSCRIPT_PALETTE), all_subtypes)]
# Subtypes in palette order, then any remainder
ordered_subs <- c(names(palette_sub), setdiff(all_subtypes, names(palette_sub)))

sc$subtype_final <- factor(sc$subtype_final, levels = ordered_subs)
Idents(sc) <- "subtype_final"

# Use the score columns as features for DotPlot
dp <- DotPlot(sc, features = score_cols[valid_mods],
              group.by = "subtype_final", dot.scale = 6) +
  scale_color_gradientn(colors = rdbu, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  scale_x_discrete(labels = setNames(
    sub("score_", "", score_cols[valid_mods]),
    score_cols[valid_mods])) +
  labs(x = "D module", y = NULL,
       title = "D module scores × cell subtypes") +
  theme_classic() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y  = element_text(size = 7),
        plot.title   = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position = "right")

ggsave(file.path(out_sc, "dotplot_d_modules_x_subtypes.png"),
       dp, width = max(14, length(valid_mods) * 0.55), height = 14,
       dpi = 200, bg = "white")
ggsave(file.path(out_sc, "dotplot_d_modules_x_subtypes.pdf"),
       dp, width = max(14, length(valid_mods) * 0.55), height = 14,
       bg = "white")
cat("  Dot plot saved.\n")

# ── 7. Load spatial object ────────────────────────────────────────────────────
cat("Loading wang_spatial_tme_subtypes.rds ...
")   # made by 08_fig10_.../01_label_transfer_spatial_broad_sct.R
sp_list <- readRDS(file.path(rds_dir, "wang_spatial_tme_subtypes.rds"))
# modules are scored on the log-normalised counts
sp_list <- lapply(sp_list, function(sp) { DefaultAssay(sp) <- "Spatial"; NormalizeData(sp, verbose = FALSE) })
cat(sprintf("  Samples: %s\n", paste(names(sp_list), collapse = ", ")))

# ── 8. Score D modules on each spatial sample ─────────────────────────────────
cat("Scoring D modules on spatial data...\n")
for (sname in SAMPLE_LEVELS) {
  sp         <- sp_list[[sname]]
  sp_feats   <- rownames(sp)
  cat(sprintf("  %s: %d spots\n", sname, ncol(sp)))

  for (mid in valid_mods) {
    genes_in <- intersect(gene_sets[[mid]], sp_feats)
    if (length(genes_in) < 5) next

    tmp_prefix <- paste0("Dmod_", mid, "_tmp")
    sp <- AddModuleScore(sp, features = list(genes_in), name = tmp_prefix)
    tmp_col <- paste0(tmp_prefix, "1")
    sp[[paste0("score_", mid)]] <- sp@meta.data[[tmp_col]]
    sp@meta.data[[tmp_col]] <- NULL
  }
  sp_list[[sname]] <- sp
}
cat("  Spatial scoring done.\n")

# ── 9. Spatial images per module ──────────────────────────────────────────────
cat("Generating spatial images per D module...\n")

# colour scale limits: compute global 1st–99th percentile per module
sp_score_range <- lapply(valid_mods, function(mid) {
  col <- paste0("score_", mid)
  vals <- unlist(lapply(sp_list, function(sp) {
    if (col %in% colnames(sp@meta.data)) sp@meta.data[[col]] else NULL
  }))
  quantile(vals, c(0.01, 0.99), na.rm = TRUE)
})
names(sp_score_range) <- valid_mods

for (mid in valid_mods) {
  col   <- paste0("score_", mid)
  label <- module_labels[match(mid, module_ids)]
  lims  <- sp_score_range[[mid]]

  mod_dir <- file.path(out_sp, mid)
  dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)

  # Per-sample plots
  sample_plots <- lapply(SAMPLE_LEVELS, function(sname) {
    sp  <- sp_list[[sname]]
    if (!col %in% colnames(sp@meta.data)) return(NULL)
    img <- Images(sp)
    if (!length(img)) return(NULL)

    SpatialFeaturePlot(sp, features = col, images = img[1],
                       pt.size.factor = 1.6, image.alpha = 0.6) +
      scale_fill_gradientn(colors = rdbu, limits = lims, oob = scales::squish,
                           name = "Score") +
      ggtitle(sname) +
      theme(plot.title      = element_text(hjust = 0.5, face = "bold", size = 9),
            legend.position = "right",
            legend.key.height = unit(0.6, "cm"),
            legend.text     = element_text(size = 6))
  })
  names(sample_plots) <- SAMPLE_LEVELS

  # Save per-sample
  for (sname in SAMPLE_LEVELS) {
    p <- sample_plots[[sname]]
    if (is.null(p)) next
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_", sname, ".png")),
           p, width = 7, height = 6, dpi = 200, bg = "white")
  }

  # 6-sample panel
  valid_sp <- Filter(Negate(is.null), sample_plots)
  if (length(valid_sp) >= 1) {
    # strip individual legends for panel, add shared title
    panel_sp <- lapply(valid_sp, function(p) {
      p + theme(legend.position = "none",
                plot.title      = element_text(hjust = 0.5, size = 8, face = "bold"))
    })
    sp_panel <- wrap_plots(panel_sp, ncol = 3) +
      plot_annotation(
        title = paste0(label, " — spatial score"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)))
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_panel.png")),
           sp_panel, width = 18, height = 12, dpi = 200, bg = "white")
    ggsave(file.path(mod_dir, paste0(mid, "_spatial_panel.pdf")),
           sp_panel, width = 18, height = 12, bg = "white")
  }
  cat(sprintf("  %s spatial plots saved.\n", mid))
}

cat("\nAll done. Outputs:\n")
cat("  Single-cell:", out_sc, "\n")
cat("  Spatial:    ", out_sp, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_d_modules_mapping.sessionInfo.txt"))
})
