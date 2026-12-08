suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(magick)
})

ROOT <- Sys.getenv("CRC_ROOT", ".")
source(file.path(ROOT, "scr/manuscript_figure_utils.R"))

sc     <- readRDS(file.path(ROOT, "data/rds/wang_subtypes_umap_filtered.rds"))
outdir <- file.path(ROOT, "results/figures/dotplots_41subtypes")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

DARK_BROWN <- "#4A1C00"

DISPLAY_TO_ORIGINAL <- setNames(names(SUBTYPE_RENAME), SUBTYPE_RENAME)

display_vals <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
unmapped     <- is.na(display_vals)
display_vals[unmapped] <- as.character(sc$subtype_final)[unmapped]
sc$subtype_display <- display_vals

all_display <- unique(sc$subtype_display)
ordered     <- c(ORDERED_DISPLAY[ORDERED_DISPLAY %in% all_display],
                 setdiff(all_display, ORDERED_DISPLAY))

cat(sprintf("%d subtypes (41-subtype filtered object)\n", length(ordered)))

for (disp in ordered) {
  cells_hi <- colnames(sc)[sc$subtype_display == disp]
  orig      <- DISPLAY_TO_ORIGINAL[disp]
  is_prolif <- grepl("_Prolif$", disp)
  title_str <- if (!is.na(orig) && !is_prolif) paste0(disp, "\n(", orig, ")") else disp

  p <- DimPlot(
    sc,
    reduction       = "umap",
    cells.highlight = list(cells_hi),
    cols.highlight  = DARK_BROWN,
    cols            = "lightgrey",
    sizes.highlight = 1,
    pt.size         = 0.3,
    label           = FALSE,
    raster          = FALSE
  ) +
    ggtitle(title_str) +
    theme_void() +
    theme(
      plot.title      = element_text(size = 25, face = "bold", hjust = 0.5,
                                     lineheight = 0.9),
      legend.position = "none",
      plot.margin     = margin(t = 12, r = 4, b = 4, l = 4)
    )

  slug <- gsub("[^A-Za-z0-9]+", "_", disp)
  ggsave(file.path(outdir, paste0("umap_", slug, ".png")),
         p, width = 4, height = 4.5, dpi = 150, bg = "white")
  cat(sprintf("  %s\n", disp))
}
cat("Individual UMAP plots saved.\n")

# ── Panel via magick ──────────────────────────────────────────────────────────
NCOL <- 6
W    <- 600

files <- sapply(ordered, function(d) {
  slug <- gsub("[^A-Za-z0-9]+", "_", d)
  file.path(outdir, paste0("umap_", slug, ".png"))
})
files <- files[file.exists(files)]

imgs  <- lapply(files, function(f) image_scale(image_read(f), paste0(W, "x")))
H     <- image_info(imgs[[1]])$height

n_pad <- (NCOL - length(imgs) %% NCOL) %% NCOL
blank <- image_blank(W, H, color = "white")
imgs  <- c(imgs, rep(list(blank), n_pad))

rows <- lapply(seq(1, length(imgs), by = NCOL), function(i) {
  image_append(do.call(c, imgs[i:min(i + NCOL - 1, length(imgs))]), stack = FALSE)
})

panel <- image_append(do.call(c, rows), stack = TRUE)
out   <- file.path(outdir, "umap_all_subtypes_41_panel.png")
image_write(panel, out, format = "png")
cat("Panel saved:", out, "\n")
cat("Dimensions:", image_info(panel)$width, "x", image_info(panel)$height, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "22_umap_per_subtype_41subtypes.sessionInfo.txt"))
})
