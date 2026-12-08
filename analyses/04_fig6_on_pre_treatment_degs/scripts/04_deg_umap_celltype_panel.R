suppressPackageStartupMessages(library(magick))

indir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/deg_on_vs_pre/by_celltype")
out   <- file.path(indir, "deg_umap_panel_all_celltypes.png")

# Ordered cell-type panels (excluding all_cells summary)
ct_files <- c(
  "deg_umap_Tumor_Epithelial.png",
  "deg_umap_T_NK_cells.png",
  "deg_umap_Myeloid_cells.png",
  "deg_umap_Fibroblasts.png",
  "deg_umap_Endothelial.png",
  "deg_umap_B_cells.png",
  "deg_umap_Mast_cells.png"
)

imgs <- lapply(file.path(indir, ct_files), image_read)

# Resize all to same width for consistent tiling
W <- 2400
imgs_r <- lapply(imgs, function(i) image_scale(i, paste0(W, "x")))

# Stack pairs into 2 columns, then stack rows
make_row <- function(left, right = NULL) {
  if (is.null(right)) {
    # pad right side with blank matching dimensions
    h <- image_info(left)$height
    blank <- image_blank(W, h, color = "white")
    image_append(c(left, blank), stack = FALSE)
  } else {
    image_append(c(left, right), stack = FALSE)
  }
}

rows <- list(
  make_row(imgs_r[[1]], imgs_r[[2]]),   # Tumor Epi | T & NK
  make_row(imgs_r[[3]], imgs_r[[4]]),   # Myeloid   | Fibroblasts
  make_row(imgs_r[[5]], imgs_r[[6]]),   # Endothelial | B cells
  make_row(imgs_r[[7]])                 # Mast (+ blank)
)

panel <- image_append(do.call(c, rows), stack = TRUE)
image_write(panel, out, format = "png")
cat("Saved:", out, "\n")
cat("Dimensions:", image_info(panel)$width, "x", image_info(panel)$height, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_deg_umap_celltype_panel.sessionInfo.txt"))
})
