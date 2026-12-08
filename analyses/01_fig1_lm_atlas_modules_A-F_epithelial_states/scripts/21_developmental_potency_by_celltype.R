#!/usr/bin/env Rscript
# Per-cell-type developmental potency dotplots.
# Subsets each cell type from wang_subtypes_umap.rds and generates
# potency tier × subtype dotplot for each. Previous results are not removed.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(readxl)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
xlsx_in  <- file.path(Sys.getenv("CRC_ROOT", "."), "data/external/GeneSetCollection_20241108 (2).xlsx")
out_dir  <- file.path(crc_base, "results", "figures", "developmental_potency",
                      "single_cell", "by_celltype")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

RDBU <- rev(brewer.pal(11, "RdBu"))

POTENCY_ORDER <- c("Totipotent", "Pluripotent", "Multipotent",
                   "Oligopotent", "Unipotent", "Differentiated")

# ── 1. Load gene sets ─────────────────────────────────────────────────────────
cat("Reading developmental potency gene sets...\n")
dp_df <- as.data.frame(read_excel(xlsx_in, sheet = "Developmental potency"))
dp_df$tier <- sub(".*_", "", dp_df$Names)

gene_sets <- setNames(
  lapply(POTENCY_ORDER, function(tier) {
    row  <- dp_df[dp_df$tier == tier, ]
    syms <- trimws(unlist(strsplit(row[["Gene Symbol"]], ",\\s*")))
    toupper(unique(syms[!is.na(syms) & nzchar(syms)]))
  }),
  POTENCY_ORDER
)

# ── 2. Load SC object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
disp_levels <- c(ORDERED_DISPLAY[ORDERED_DISPLAY %in% unique(renamed)],
                 setdiff(unique(renamed), ORDERED_DISPLAY))
sc$subtype_display <- factor(renamed, levels = disp_levels)

if ("celltype" %in% colnames(sc@meta.data)) {
  ct_present <- unique(as.character(sc$celltype))
  sc$celltype <- factor(as.character(sc$celltype),
                         levels = c(CELLTYPE_ORDER[CELLTYPE_ORDER %in% ct_present],
                                    setdiff(ct_present, CELLTYPE_ORDER)))
}

# ── 3. Score gene sets ────────────────────────────────────────────────────────
cat("Scoring potency tiers...\n")
sc_feats   <- rownames(sc)
score_cols <- setNames(character(length(POTENCY_ORDER)), POTENCY_ORDER)

for (tier in POTENCY_ORDER) {
  genes_in <- intersect(gene_sets[[tier]], sc_feats)
  cat(sprintf("  %s: %d/%d genes found\n", tier, length(genes_in), length(gene_sets[[tier]])))
  if (length(genes_in) < 5) { score_cols[tier] <- NA; next }
  pfx <- paste0("DevPot_", tier, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  tmp <- paste0(pfx, "1")
  col <- paste0("DevPot_", tier, "_score")
  sc[[col]] <- sc@meta.data[[tmp]]
  sc@meta.data[[tmp]] <- NULL
  score_cols[tier] <- col
}
valid      <- POTENCY_ORDER[!is.na(score_cols)]
score_cols <- score_cols[valid]
cat(sprintf("  %d tiers scored.\n", length(valid)))

# ── 4. Dot plot helper ────────────────────────────────────────────────────────
make_dotplot <- function(sc_sub, score_cols, y_labels, title, out_path,
                         group_col = "subtype_display",
                         width = 10, height = 5) {
  raw <- DotPlot(sc_sub, features = score_cols, group.by = group_col, dot.scale = 5)
  d   <- raw$data

  lbl_map <- setNames(y_labels, score_cols)
  d$feat_label <- factor(lbl_map[as.character(d$features.plot)], levels = rev(y_labels))

  grp_levels <- levels(sc_sub@meta.data[[group_col]])
  if (!is.null(grp_levels))
    d$id <- factor(as.character(d$id), levels = grp_levels)

  dp <- ggplot(d, aes(x = id, y = feat_label, color = avg.exp.scaled, size = pct.exp)) +
    geom_point() +
    scale_color_gradientn(colors = RDBU, name = "Avg score", na.value = "grey80") +
    scale_size(range = c(0.5, 6), name = "% expressed",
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

# ── 5. Per-cell-type dotplots ─────────────────────────────────────────────────
ct_slug <- c(
  "Tumor / Epithelial" = "epithelial",
  "T & NK cells"       = "t_nk",
  "Myeloid cells"      = "myeloid",
  "Fibroblasts"        = "fibroblasts",
  "Endothelial"        = "endothelial",
  "B & plasma cells"   = "b_cells",
  "Mast cells"         = "mast"
)

cat("\nGenerating per-cell-type dotplots...\n")
for (ct in names(ct_slug)) {
  cells_in <- colnames(sc)[as.character(sc$celltype) == ct]
  if (length(cells_in) < 10) {
    cat(sprintf("  Skipping %s — too few cells (%d)\n", ct, length(cells_in)))
    next
  }
  sc_sub <- sc[, cells_in]

  sub_present <- unique(as.character(sc_sub$subtype_display))
  sub_levels  <- ORDERED_DISPLAY[ORDERED_DISPLAY %in% sub_present]
  sc_sub$subtype_display <- factor(as.character(sc_sub$subtype_display), levels = sub_levels)

  n_sub  <- length(sub_levels)
  width  <- max(5, n_sub * 0.55 + 4)

  cat(sprintf("  %s: %d cells, %d subtypes\n", ct, length(cells_in), n_sub))

  make_dotplot(
    sc_sub, score_cols, valid,
    paste0("Developmental potency — ", ct),
    file.path(out_dir, paste0("dotplot_devpot_", ct_slug[ct], ".png")),
    group_col = "subtype_display",
    width = width,
    height = max(5, length(valid) * 0.6)
  )
}

cat("\nDone. Outputs in:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "21_developmental_potency_by_celltype.sessionInfo.txt"))
})
