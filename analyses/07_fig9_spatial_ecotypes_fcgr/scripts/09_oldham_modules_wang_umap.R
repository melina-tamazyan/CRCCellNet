#!/usr/bin/env Rscript
# oldham_modules_wang_umap.R
#
# Maps the 6 Oldham et al. 2026 Fig G modules (human orthologs) onto the
# full Wang CRC UMAP (61,566 cells, 54 subtypes). One panel per module.
#
# Output: results/figures/oldham_validation/wang_umap_oldham_modules.png

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Human orthologs (same as dot plot script) ─────────────────────────────────
OLDHAM_MODULES_HUMAN <- list(
  "DC3 & MoDC"             = c("CCL22","MREG","CCR7","FSCN1","RELB","CD40","CCL5",
                                "CD274","IL7R","CD80","CD209"),
  "Monocytes"              = c("SELL","IFITM1","IFITM3","ACE","HP"),
  "M1-like"                = c("LY6E","ARG2","NOS2","MMP8","PTGS2","EGLN3","CLEC4E"),
  "ISG"                    = c("IFIT1","IFIT2","ISG15","OAS3","RSAD2","CXCL10"),
  "MHCII"                  = c("HLA-DRA","HLA-DQB1","HLA-DRB5","HLA-DMB","CD74","CIITA"),
  "M2-like / Trm & Prolif" = c("TREM2","MRC1","IL10RB","C1QA","C1QB","APOE","CSF1R",
                                "SIGLEC1","TGFBR1","TGFBR2","FOLR2","TIMP2","NRP1","GAS6",
                                "CBR1","CD163","LYVE1","TOP2A","MKI67","MCM6","CDC20")
)

TREATMENT_LABEL <- c(
  "DC3 & MoDC"             = "combo",
  "Monocytes"              = "ctrl",
  "M1-like"                = "combo",
  "ISG"                    = "combo",
  "MHCII"                  = "combo",
  "M2-like / Trm & Prolif" = "aFcRIIB"
)

MODULE_COLS <- c(
  "DC3 & MoDC"             = "#6BAED6",
  "Monocytes"              = "#9ECAE1",
  "M1-like"                = "#FC8D59",
  "ISG"                    = "#74C476",
  "MHCII"                  = "#AE8DC1",
  "M2-like / Trm & Prolif" = "#969696"
)

# ── Load canonical Wang object ────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells | %d subtypes\n", ncol(sc),
    length(unique(sc$subtype_final))))
DefaultAssay(sc) <- "RNA"

# ── Score modules ─────────────────────────────────────────────────────────────
cat("Scoring modules ...\n")
score_cols <- character(0)

for (mod in names(OLDHAM_MODULES_HUMAN)) {
  res <- score_set(sc, OLDHAM_MODULES_HUMAN[[mod]], prefix = gsub("[^A-Za-z0-9]","_", mod))
  if (!is.na(res$col)) {
    sc         <- res$sc
    score_cols <- c(score_cols, setNames(res$col, mod))
    g_found    <- intersect(OLDHAM_MODULES_HUMAN[[mod]], rownames(sc))
    cat(sprintf("  %-26s  %d/%d genes\n", mod,
        length(g_found), length(OLDHAM_MODULES_HUMAN[[mod]])))
  } else {
    cat(sprintf("  %-26s  SKIPPED (<5 genes)\n", mod))
  }
}

# ── UMAP panels ───────────────────────────────────────────────────────────────
cat("Plotting UMAP panels ...\n")

# UMAP coordinates
umap_df <- as.data.frame(Embeddings(sc, "umap"))
colnames(umap_df) <- c("UMAP_1","UMAP_2")

plots <- lapply(names(score_cols), function(mod) {
  col      <- score_cols[mod]
  treat    <- TREATMENT_LABEL[mod]
  hi_col   <- MODULE_COLS[mod]
  scores   <- sc@meta.data[[col]]

  # Symmetric limits around 0 (AddModuleScore is centered)
  lim <- quantile(abs(scores), 0.99, na.rm = TRUE)

  df <- umap_df
  df$score <- scores
  # Plot low-score cells first so high-score cells appear on top
  df <- df[order(df$score), ]

  ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = score)) +
    geom_point(size = 0.15, stroke = 0, shape = 16) +
    scale_color_gradientn(
      colors = c("lightgrey", "#FDAE61", hi_col),
      limits = c(-lim, lim),
      oob    = scales::squish,
      name   = "Score"
    ) +
    labs(
      title    = mod,
      subtitle = paste0("treatment: ", treat)
    ) +
    theme_void(base_size = 10) +
    theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 11),
      plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey45"),
      legend.position  = "right",
      legend.key.height = unit(0.5, "cm"),
      legend.text      = element_text(size = 7),
      legend.title     = element_text(size = 8),
      plot.margin      = margin(4, 4, 4, 4)
    )
})

panel <- wrap_plots(plots, ncol = 3) +
  plot_annotation(
    title    = "Oldham et al. 2026 Fig G modules — Wang CRC UMAP (61,566 cells)",
    subtitle = "Human ortholog scores; color = AddModuleScore; high = module-expressing cells",
    theme = theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey45")
    )
  )

out_png <- file.path(out_dir, "wang_umap_oldham_modules.png")
ggsave(out_png, panel, width = 18, height = 11, dpi = 200, bg = "white")
ggsave(sub("png","pdf", out_png), panel, width = 18, height = 11, bg = "white")
cat("  Saved: wang_umap_oldham_modules.{png,pdf}\n")

cat("\nDone. Output in:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "09_oldham_modules_wang_umap.sessionInfo.txt"))
})
