#!/usr/bin/env Rscript
# cellchat_deg_subtype_heatmap_panel.R
#
# Assembles 6 subtype-level CellChat DEG heatmaps into one panel:
#   Row 1 (Count):  Pre | On | Diff
#   Row 2 (Weight): Pre | On | Diff
#
# Output:
#   results/figures/cellchat_deg_heatmaps/sub_heatmap_panel.png

if (!requireNamespace("magick", quietly = TRUE))
  stop("Install magick: install.packages('magick')")

library(magick)

crc_base <- Sys.getenv("CRC_ROOT", ".")
ht_dir   <- file.path(crc_base, "results", "figures", "cellchat_deg_heatmaps")

TARGET_W <- 5400L   # final panel width — 3 wide heatmaps need room

# ── helpers (same pattern as cellchat_deg_comprehensive_panel.R) ──────────────

row_h <- function(...) {
  imgs   <- list(...)
  imgs   <- imgs[!vapply(imgs, is.null, logical(1))]
  n      <- length(imgs)
  each   <- TARGET_W %/% n
  scaled <- lapply(imgs, function(x) image_scale(x, paste0(each, "x")))
  do.call(c, scaled) |> image_append(stack = FALSE)
}

stack_v <- function(imgs) {
  imgs <- imgs[!vapply(imgs, is.null, logical(1))]
  do.call(c, imgs) |> image_append(stack = TRUE)
}

banner <- function(label) {
  h <- 90L
  image_blank(TARGET_W, h, color = "#2C3E50") |>
    image_annotate(label, size = 44, color = "white",
                   gravity = "West", location = "+40+0", weight = 700)
}

rule <- function(h = 6L) image_blank(TARGET_W, h, color = "#CCCCCC")

# ── load images ───────────────────────────────────────────────────────────────
cat("Reading images...\n")
sub_pre_c  <- image_read(file.path(ht_dir, "sub_pre_count.png"))
sub_on_c   <- image_read(file.path(ht_dir, "sub_on_count.png"))
sub_diff_c <- image_read(file.path(ht_dir, "sub_diff_count.png"))
sub_pre_w  <- image_read(file.path(ht_dir, "sub_pre_weight.png"))
sub_on_w   <- image_read(file.path(ht_dir, "sub_on_weight.png"))
sub_diff_w <- image_read(file.path(ht_dir, "sub_diff_weight.png"))
cat("  Loaded 6 heatmaps.\n")

# ── compose ───────────────────────────────────────────────────────────────────
cat("Composing panel...\n")

rows <- list(
  banner("Subtype-level CellChat interactions  |  DEG-filtered (48 subtypes)"),
  banner("Count heatmaps:  Pre-treatment  |  On-treatment  |  Differential"),
  row_h(sub_pre_c, sub_on_c, sub_diff_c),
  rule(),
  banner("Weight heatmaps:  Pre-treatment  |  On-treatment  |  Differential"),
  row_h(sub_pre_w, sub_on_w, sub_diff_w)
)

panel <- stack_v(rows)

# ── save ──────────────────────────────────────────────────────────────────────
out_path <- file.path(ht_dir, "sub_heatmap_panel.png")
image_write(panel, out_path, format = "png", quality = 95)

info <- image_info(panel)
cat(sprintf("\nSaved: %s\n  Dimensions: %d x %d px\n", out_path, info$width, info$height))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_cellchat_deg_subtype_heatmap_panel.sessionInfo.txt"))
})
