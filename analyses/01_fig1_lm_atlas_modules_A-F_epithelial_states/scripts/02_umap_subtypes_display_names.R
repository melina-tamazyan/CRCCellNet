#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

sc <- readRDS(file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("Loaded: %d cells\n", ncol(sc)))

orig    <- as.character(sc[["subtype_final"]][, 1])
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc[["subtype_display"]] <- renamed
Idents(sc) <- "subtype_display"

# Build color vector: canonical palette where available, grey fallback
all_sub <- unique(renamed)
cols    <- MANUSCRIPT_PALETTE[intersect(names(MANUSCRIPT_PALETTE), all_sub)]
missing <- setdiff(all_sub, names(cols))
if (length(missing) > 0) {
  extra <- setNames(colorRampPalette(c("#888888", "#333333"))(length(missing)), missing)
  cols  <- c(cols, extra)
}

p <- DimPlot(sc, group.by = "subtype_display",
             label = TRUE, repel = TRUE,
             pt.size = 0.1, label.size = 3,
             cols = cols) +
  NoLegend() +
  labs(title = "Wang cohort — 54 subtypes (display names)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))

out_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/manuscript")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_png <- file.path(out_dir, "umap_subtypes_display_names.png")
out_pdf <- file.path(out_dir, "umap_subtypes_display_names.pdf")

ggsave(out_png, p, width = 16, height = 13, dpi = 200, bg = "white")
ggsave(out_pdf, p, width = 16, height = 13, bg = "white")
cat("Saved:", out_png, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_umap_subtypes_display_names.sessionInfo.txt"))
})
