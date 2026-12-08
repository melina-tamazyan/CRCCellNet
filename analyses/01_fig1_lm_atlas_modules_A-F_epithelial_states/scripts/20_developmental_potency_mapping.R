#!/usr/bin/env Rscript
# Map Kang et al. (CytoTRACE2) developmental potency gene sets onto CRC single-cell data.
# Source: GeneSetCollection_20241108 (2).xlsx, sheet "Developmental potency"
# Gene symbols are mouse orthologs → converted to human by uppercasing.
# Outputs: feature plots, 2×3 panel, dot plot (× subtypes), dot plot (× cell types)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
xlsx_in  <- file.path(Sys.getenv("CRC_ROOT", "."), "data/external/GeneSetCollection_20241108 (2).xlsx")

out_base <- file.path(crc_base, "results", "figures", "developmental_potency")
out_sc   <- file.path(out_base, "single_cell")
for (d in c(out_base, out_sc)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

RDBU <- rev(brewer.pal(11, "RdBu"))

# Ordered potency states: most stem-like → most differentiated
POTENCY_ORDER <- c("Totipotent", "Pluripotent", "Multipotent",
                   "Oligopotent", "Unipotent", "Differentiated")

# ── 1. Load gene sets ─────────────────────────────────────────────────────────
cat("Reading developmental potency gene sets...\n")
dp_df <- as.data.frame(read_excel(xlsx_in, sheet = "Developmental potency"))

# Extract potency tier from Names column
dp_df$tier <- sub(".*_", "", dp_df$Names)  # last word after final _

gene_sets <- setNames(
  lapply(POTENCY_ORDER, function(tier) {
    row  <- dp_df[dp_df$tier == tier, ]
    syms <- trimws(unlist(strsplit(row[["Gene Symbol"]], ",\\s*")))
    syms <- unique(syms[!is.na(syms) & nzchar(syms)])
    # Mouse → human: uppercase
    toupper(syms)
  }),
  POTENCY_ORDER
)

for (tier in POTENCY_ORDER) {
  cat(sprintf("  %s: %d genes\n", tier, length(gene_sets[[tier]])))
}

# ── 2. Load single-cell object ────────────────────────────────────────────────
cat("\nLoading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

# Apply rename map and ordered factor
orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)

disp_levels <- c(
  ORDERED_DISPLAY[ORDERED_DISPLAY %in% unique(renamed)],
  setdiff(unique(renamed), ORDERED_DISPLAY)
)
sc$subtype_display <- factor(renamed, levels = disp_levels)

if ("celltype" %in% colnames(sc@meta.data)) {
  ct_present <- unique(as.character(sc$celltype))
  sc$celltype <- factor(as.character(sc$celltype),
                         levels = c(CELLTYPE_ORDER[CELLTYPE_ORDER %in% ct_present],
                                    setdiff(ct_present, CELLTYPE_ORDER)))
}

# ── 3. Score gene sets ────────────────────────────────────────────────────────
cat("\nScoring gene sets...\n")
sc_feats   <- rownames(sc)
score_cols <- setNames(character(length(POTENCY_ORDER)), POTENCY_ORDER)

for (tier in POTENCY_ORDER) {
  genes_in <- intersect(gene_sets[[tier]], sc_feats)
  pct      <- round(100 * length(genes_in) / length(gene_sets[[tier]]))
  cat(sprintf("  %s: %d/%d genes found (%d%%)\n",
      tier, length(genes_in), length(gene_sets[[tier]]), pct))
  if (length(genes_in) < 5) { score_cols[tier] <- NA; next }
  pfx <- paste0("DevPot_", tier, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  tmp <- paste0(pfx, "1")
  col <- paste0("DevPot_", tier, "_score")
  sc[[col]] <- sc@meta.data[[tmp]]
  sc@meta.data[[tmp]] <- NULL
  score_cols[tier] <- col
}

valid <- POTENCY_ORDER[!is.na(score_cols)]
score_cols <- score_cols[valid]
cat(sprintf("  %d tiers scored successfully.\n", length(valid)))

# ── 4. Individual feature plots ───────────────────────────────────────────────
cat("\nGenerating individual feature plots...\n")
for (tier in valid) {
  p <- FeaturePlot(sc, features = score_cols[tier], pt.size = 0.3, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(paste0("DevPot: ", tier)) +
    theme(plot.title     = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "right")
  ggsave(file.path(out_sc, paste0("featureplot_", tier, ".png")),
         p, width = 6, height = 5, dpi = 200, bg = "white")
  ggsave(file.path(out_sc, paste0("featureplot_", tier, ".pdf")),
         p, width = 6, height = 5, bg = "white")
  cat(sprintf("  %s saved.\n", tier))
}

# ── 5. Combined panel (2 × 3) ─────────────────────────────────────────────────
cat("Generating 2×3 panel...\n")
fp_list <- lapply(valid, function(tier) {
  FeaturePlot(sc, features = score_cols[tier], pt.size = 0.1, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(tier) +
    theme(plot.title      = element_text(hjust = 0.5, size = 9, face = "bold"),
          legend.position = "none",
          axis.title = element_blank(), axis.text = element_blank(),
          axis.ticks = element_blank())
})

panel <- wrap_plots(fp_list, ncol = 3) +
  plot_annotation(
    title = "Developmental potency scores — Single-cell UMAP (Kang et al.)",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))
  )
ggsave(file.path(out_sc, "featureplot_panel_2x3.png"),
       panel, width = 12, height = 8, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "featureplot_panel_2x3.pdf"),
       panel, width = 12, height = 8, bg = "white")
cat("  Panel saved.\n")

# ── 6. Dot plot helper ────────────────────────────────────────────────────────
# Extract DotPlot $data and rebuild with ggplot2 so groups land on X (top)
# and features land on Y (right) — avoids Seurat's default features-on-X layout.
make_dotplot <- function(sc, score_cols, y_labels, title, out_path,
                         group_col = "subtype_display",
                         width = 18, height = 5) {
  raw <- DotPlot(sc, features = score_cols, group.by = group_col, dot.scale = 5)
  d   <- raw$data

  lbl_map <- setNames(y_labels, score_cols)
  d$feat_label <- factor(lbl_map[as.character(d$features.plot)],
                         levels = rev(y_labels))

  grp_levels <- levels(sc@meta.data[[group_col]])
  if (!is.null(grp_levels))
    d$id <- factor(as.character(d$id), levels = grp_levels)

  dp <- ggplot(d, aes(x = id, y = feat_label,
                      color = avg.exp.scaled, size = pct.exp)) +
    geom_point() +
    scale_color_gradientn(colors = RDBU, name = "Avg score", na.value = "grey80") +
    scale_size(range = c(0.3, 5), name = "% expressed",
               limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(position = "right") +
    labs(x = NULL, y = NULL, title = title) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 0, vjust = 0, size = 14),
      axis.text.y  = element_text(size = 14),
      plot.title   = element_text(hjust = 0.5, face = "bold", size = 12),
      legend.position  = "bottom",
      legend.text      = element_text(size = 9),
      legend.title     = element_text(size = 10)
    )
  ggsave(out_path, dp, width = width, height = height, dpi = 200, bg = "white")
  ggsave(sub("\\.png$", ".pdf", out_path), dp, width = width, height = height, bg = "white")
  cat("  Saved:", basename(out_path), "\n")
}

# ── 7. Dot plot × subtypes ────────────────────────────────────────────────────
cat("Generating dot plot (× subtypes)...\n")
make_dotplot(
  sc, score_cols[valid], valid,
  "Developmental potency scores × cell subtypes  [top=Totipotent → Differentiated]",
  file.path(out_sc, "dotplot_devpot_x_subtypes.png"),
  group_col = "subtype_display",
  width = 18, height = max(5, length(valid) * 0.6)
)

# ── 8. Dot plot × cell types ──────────────────────────────────────────────────
cat("Generating dot plot (× cell types)...\n")
make_dotplot(
  sc, score_cols[valid], valid,
  "Developmental potency scores × cell types",
  file.path(out_sc, "dotplot_devpot_x_celltypes.png"),
  group_col = "celltype",
  width = 7, height = max(5, length(valid) * 0.6)
)

cat("\nDone. Outputs in:", out_sc, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "20_developmental_potency_mapping.sessionInfo.txt"))
})
