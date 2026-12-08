#!/usr/bin/env Rscript
# Feature plots of on-vs-pre DEG module scores per cell type.
# Outputs: per-cell-type 3×3 panels (6 strata + UP_all + DN_all + blank).
# Output dir: results/figures/deg_on_vs_pre/by_celltype/

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(RColorBrewer)
})

ROOT    <- Sys.getenv("CRC_ROOT", ".")
source(file.path(ROOT, "scr/manuscript_figure_utils.R"))

excel_in <- file.path(ROOT, "papers/raw/Table_S3_DEG_on_vs_pre.xlsx")
outdir   <- file.path(ROOT, "results/figures/deg_on_vs_pre/by_celltype")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load DEGs ─────────────────────────────────────────────────────────────
up_df <- as.data.frame(read_excel(excel_in, sheet = "upregulated"))
dn_df <- as.data.frame(read_excel(excel_in, sheet = "downregulated"))
up_df <- up_df[order(up_df$pvalue), ]
dn_df <- dn_df[order(dn_df$pvalue), ]
up_df <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]

GROUPS <- list(
  "UP 1-20"   = up_df$symbol[1:20],
  "UP 21-50"  = up_df$symbol[21:50],
  "UP 51-100" = up_df$symbol[51:100],
  "DN 1-20"   = dn_df$symbol[1:20],
  "DN 21-50"  = dn_df$symbol[21:50],
  "DN 51-100" = dn_df$symbol[51:100],
  "UP all"    = up_df$symbol[1:100],
  "DN all"    = dn_df$symbol[1:100]
)

# ── 2. Load object and score ──────────────────────────────────────────────────
cat("Loading sc object...\n")
sc <- readRDS(file.path(ROOT, "data/rds/wang_subtypes_umap.rds"))
feats <- rownames(sc)

cat("Scoring modules...\n")
for (nm in names(GROUPS)) {
  genes <- intersect(GROUPS[[nm]], feats)
  cat(sprintf("  %s: %d/%d genes\n", nm, length(genes), length(GROUPS[[nm]])))
  tmp <- paste0("TMP_", gsub("[^A-Za-z0-9]", "_", nm))
  sc  <- AddModuleScore(sc, features = list(genes), name = tmp)
  sc[[nm]] <- sc@meta.data[[paste0(tmp, "1")]]
  sc@meta.data[[paste0(tmp, "1")]] <- NULL
}

# ── 3. Color scales ───────────────────────────────────────────────────────────
RDBU <- rev(RColorBrewer::brewer.pal(11, "RdBu"))

make_fp <- function(obj, feat, pt_sz = 1) {
  FeaturePlot(obj, features = feat, pt.size = pt_sz,
              reduction = "umap", order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(feat) +
    theme_void() +
    theme(
      plot.title      = element_text(size = 8, face = "bold", hjust = 0.5),
      legend.text     = element_text(size = 6),
      legend.key.size = unit(0.3, "cm"),
      legend.title    = element_text(size = 6)
    )
}

# ── 4. Per-cell-type panels ───────────────────────────────────────────────────
celltypes <- sort(unique(sc$celltype))
feats_ordered <- c("UP 1-20","UP 21-50","UP 51-100","UP all",
                   "DN 1-20","DN 21-50","DN 51-100","DN all")

for (ct in celltypes) {
  cat("Processing:", ct, "\n")
  cells   <- WhichCells(sc, expression = celltype == ct)
  sub_obj <- subset(sc, cells = cells)
  slug    <- gsub("[/ &]+", "_", ct)

  plots <- lapply(feats_ordered, function(f) make_fp(sub_obj, f, pt_sz = 1.2))

  panel <- wrap_plots(plots, ncol = 4) +
    plot_annotation(
      title = ct,
      theme = theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
    )

  ggsave(file.path(outdir, paste0("deg_umap_", slug, ".png")),
         panel, width = 18, height = 9, dpi = 180, bg = "white")
  cat("  Saved:", slug, "\n")
}

# ── 5. Full-object summary panel (all 8, all cells) ──────────────────────────
cat("Full summary panel...\n")
plots_all <- lapply(feats_ordered, function(f) make_fp(sc, f, pt_sz = 0.3))
panel_all <- wrap_plots(plots_all, ncol = 4) +
  plot_annotation(
    title    = "On-vs-pre DEG module scores — all cells",
    theme    = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
  )
ggsave(file.path(outdir, "deg_umap_all_cells.png"),
       panel_all, width = 18, height = 9, dpi = 180, bg = "white")

cat("\nDone. Outputs in:", outdir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_deg_umap_by_celltype.sessionInfo.txt"))
})
