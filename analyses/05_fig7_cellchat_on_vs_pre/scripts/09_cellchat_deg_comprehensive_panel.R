#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_comprehensive_panel.R
#
# Assembles all CellChat DEG-filtered results into a single
# comprehensive panel PNG:
#
#  CELL-TYPE LEVEL
#    A. Total interactions barplot (pre vs on)
#    B. Count heatmaps: pre | on
#    C. Weight heatmaps: pre | on
#    D. Differential heatmaps: count diff | weight diff
#    E. Dot plot: pre | on (L-R pairs × cell-type pairs)
#
#  SUBTYPE LEVEL
#    F. Total interactions barplot (pre vs on)
#    G. Count heatmaps: pre | on | diff (3-up)
#    H. Weight heatmaps: pre | on | diff (3-up)
#    I. Dot plot: pre | on (L-R pairs × Epi/CAF → Mac/T)
#
# Output:
#   results/figures/cellchat_deg_panel/cellchat_deg_comprehensive_panel.png
# ============================================================

if (!requireNamespace("magick", quietly = TRUE))
  stop("Install magick: install.packages('magick')")

library(magick)

crc_base <- Sys.getenv("CRC_ROOT", ".")
ht_dir   <- file.path(crc_base, "results", "figures", "cellchat_deg_heatmaps")
dp_dir   <- file.path(crc_base, "results", "figures", "cellchat_deg_dotplots")
ct_dir   <- file.path(crc_base, "results", "figures", "cellchat_deg_on_pre")
sub_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_on_pre_subtypes")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_panel")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

TARGET_W <- 4200L   # final panel width in pixels

# ── helpers ──────────────────────────────────────────────────────────────────

read_img <- function(...) image_read(file.path(...))

# Scale to target width, preserving aspect ratio
scale_w <- function(img, w = TARGET_W) {
  image_scale(img, paste0(w, "x"))
}

# Stack N images side-by-side at equal width, result = TARGET_W total
row_h <- function(...) {
  imgs <- list(...)
  imgs <- imgs[!vapply(imgs, is.null, logical(1))]
  n    <- length(imgs)
  if (n == 0) return(NULL)
  each <- TARGET_W %/% n
  scaled <- lapply(imgs, function(x) image_scale(x, paste0(each, "x")))
  do.call(c, scaled) |> image_append(stack = FALSE)
}

# Stack images vertically
stack_v <- function(imgs) {
  imgs <- imgs[!vapply(imgs, is.null, logical(1))]
  do.call(c, imgs) |> image_append(stack = TRUE)
}

# Section header banner
banner <- function(label) {
  h <- 90L
  image_blank(TARGET_W, h, color = "#2C3E50") |>
    image_annotate(
      label,
      size     = 44,
      color    = "white",
      gravity  = "West",
      location = "+40+0",
      weight   = 700
    )
}

# Thin horizontal rule between rows
rule <- function(h = 6L) {
  image_blank(TARGET_W, h, color = "#CCCCCC")
}

# ── load images ──────────────────────────────────────────────────────────────
cat("Reading images...\n")

# Cell-type level
bar_ct       <- read_img(ct_dir,  "barplot_panel.png")
ct_count     <- read_img(ht_dir,  "ct_panel_count.png")
ct_weight    <- read_img(ht_dir,  "ct_panel_weight.png")
ct_diff_c    <- read_img(ht_dir,  "ct_diff_count.png")
ct_diff_w    <- read_img(ht_dir,  "ct_diff_weight.png")
ct_dot       <- read_img(dp_dir,  "ct_dotplot_panel.png")

# Subtype level
bar_sub      <- read_img(sub_dir, "barplot_panel.png")
sub_pre_c    <- read_img(ht_dir,  "sub_pre_count.png")
sub_on_c     <- read_img(ht_dir,  "sub_on_count.png")
sub_diff_c   <- read_img(ht_dir,  "sub_diff_count.png")
sub_pre_w    <- read_img(ht_dir,  "sub_pre_weight.png")
sub_on_w     <- read_img(ht_dir,  "sub_on_weight.png")
sub_diff_w   <- read_img(ht_dir,  "sub_diff_weight.png")
sub_dot      <- read_img(dp_dir,  "sub_dotplot_panel.png")

cat("  All images loaded.\n\n")

# ── compose rows ─────────────────────────────────────────────────────────────
cat("Composing panel...\n")

rows <- list(
  # ── Cell-type section ──
  banner("A — Cell-type level  |  DEG-filtered CellChat interactions"),

  # A: barplot — centre it at 40% width to avoid a too-wide single bar
  scale_w(image_scale(bar_ct, paste0(TARGET_W * 0.40, "x"))) |>
    (\(img) {
      pad_w <- TARGET_W - image_info(img)$width
      left  <- image_blank(pad_w %/% 2L, image_info(img)$height, color = "white")
      right <- image_blank(pad_w - pad_w %/% 2L, image_info(img)$height, color = "white")
      c(left, img, right) |> image_append(stack = FALSE)
    })(),

  rule(),

  # B: count heatmaps (already pre|on panel)
  scale_w(ct_count),
  rule(),

  # C: weight heatmaps (already pre|on panel)
  scale_w(ct_weight),
  rule(),

  # D: differential heatmaps side-by-side
  row_h(ct_diff_c, ct_diff_w),
  rule(),

  # E: dot plots (already pre|on panel)
  scale_w(ct_dot),

  # ── Subtype section ──
  image_blank(TARGET_W, 30L, color = "white"),   # spacer
  banner("B — Subtype level  |  DEG-filtered CellChat interactions (48 subtypes)"),

  # F: barplot
  scale_w(image_scale(bar_sub, paste0(TARGET_W * 0.40, "x"))) |>
    (\(img) {
      pad_w <- TARGET_W - image_info(img)$width
      left  <- image_blank(pad_w %/% 2L, image_info(img)$height, color = "white")
      right <- image_blank(pad_w - pad_w %/% 2L, image_info(img)$height, color = "white")
      c(left, img, right) |> image_append(stack = FALSE)
    })(),

  rule(),

  # G: count heatmaps 3-up (pre | on | diff)
  row_h(sub_pre_c, sub_on_c, sub_diff_c),
  rule(),

  # H: weight heatmaps 3-up (pre | on | diff)
  row_h(sub_pre_w, sub_on_w, sub_diff_w),
  rule(),

  # I: dot plots (already pre|on panel)
  scale_w(sub_dot)
)

panel <- stack_v(rows)

# ── save ─────────────────────────────────────────────────────────────────────
out_path <- file.path(out_dir, "cellchat_deg_comprehensive_panel.png")
image_write(panel, out_path, format = "png", quality = 95)

info <- image_info(panel)
cat(sprintf("\nSaved: %s\n  Dimensions: %d × %d px\n", out_path, info$width, info$height))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "09_cellchat_deg_comprehensive_panel.sessionInfo.txt"))
})
