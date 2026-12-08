#!/usr/bin/env Rscript
# cellchat_dmod_weight_circles.R
#
# Generate interaction-weight circle plots for all D modules from cached RDS,
# then assemble a 3x3 panel for the top 9 modules (by total interaction count).
#
# Output:
#   results/figures/cellchat_d_modules/circle_D*_weight.pdf  — per-module weight plots
#   results/figures/cellchat_d_modules/circle_panel_top9_weight.png — 3x3 panel

suppressPackageStartupMessages({
  library(CellChat)
  library(magick)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data/rds/cellchat_d_modules")
out_dir  <- file.path(crc_base, "results/figures/cellchat_d_modules")

# ── 1. Generate weight PDFs for all modules ───────────────────────────────────
rds_files <- list.files(rds_dir, pattern = "^cellchat_D[0-9]+\\.rds$", full.names = TRUE)
mod_nums  <- as.integer(sub(".*cellchat_D([0-9]+)\\.rds$", "\\1", rds_files))
rds_files <- rds_files[order(mod_nums)]
mod_ids   <- paste0("D", sort(mod_nums))

cat(sprintf("Found %d RDS files: %s\n", length(rds_files), paste(mod_ids, collapse = ", ")))

for (i in seq_along(rds_files)) {
  mid   <- mod_ids[i]
  pdf_f <- file.path(out_dir, sprintf("circle_%s_weight.pdf", mid))

  if (file.exists(pdf_f)) {
    cat(sprintf("  %s — already exists, skipping\n", mid)); next
  }

  cat(sprintf("  %s — loading RDS...\n", mid))
  cc <- readRDS(rds_files[i])

  if (is.null(cc@net$weight) || all(cc@net$weight == 0)) {
    cat(sprintf("  %s — no weight data, skipping\n", mid)); next
  }

  tryCatch({
    pdf(pdf_f, width = 8, height = 7)
    netVisual_circle(cc@net$weight,
                     vertex.weight = as.numeric(table(cc@idents)),
                     weight.scale  = TRUE,
                     label.edge    = FALSE,
                     title.name    = sprintf("%s — interaction weight", mid))
    dev.off()
    cat(sprintf("  %s — saved\n", mid))
  }, error = function(e) {
    try(dev.off(), silent = TRUE)
    cat(sprintf("  %s — ERROR: %s\n", mid, e$message))
  })

  rm(cc); gc(verbose = FALSE)
}

# ── 2. Assemble top-9 weight panel ───────────────────────────────────────────
TOP9 <- c("D21", "D18", "D15", "D20", "D28", "D7", "D6", "D27", "D11")

CELL_SIZE <- 900L
DPI       <- 200L

cat("\nAssembling top-9 weight panel...\n")
imgs <- lapply(TOP9, function(mod) {
  pdf <- file.path(out_dir, sprintf("circle_%s_weight.pdf", mod))
  if (!file.exists(pdf)) { cat(sprintf("  Missing: %s\n", pdf)); return(NULL) }
  cat(sprintf("  Rasterizing %s\n", mod))
  img <- image_read_pdf(pdf, density = DPI, pages = 1)
  img <- image_resize(img, sprintf("%dx%d!", CELL_SIZE, CELL_SIZE))
  img <- image_annotate(img, mod,
                        gravity = "NorthWest", location = "+14+8",
                        size = 48, weight = 700, color = "black")
  img
})

# Drop any NULLs (missing modules)
ok   <- !sapply(imgs, is.null)
imgs <- imgs[ok]
TOP9_ok <- TOP9[ok]
cat(sprintf("  %d / 9 modules available\n", length(imgs)))

# Pad to 9 if needed
while (length(imgs) < 9) {
  imgs <- c(imgs, list(image_blank(CELL_SIZE, CELL_SIZE, color = "white")))
}

rows <- lapply(1:3, function(r) {
  idx <- ((r - 1) * 3 + 1):(r * 3)
  do.call(image_append, list(image_join(imgs[idx]), stack = FALSE))
})
panel <- do.call(image_append, list(image_join(rows), stack = TRUE))

# Add title bar above grid
pw        <- image_info(panel)$width
title_bar <- image_blank(pw, 100L, color = "white")
title_bar <- image_annotate(title_bar,
                            "Top 9 D Modules — Interaction Weight",
                            gravity = "Center", size = 56, weight = 700,
                            color = "black")
panel <- do.call(image_append, list(image_join(list(title_bar, panel)), stack = TRUE))

out_png <- file.path(out_dir, "circle_panel_top9_weight.png")
image_write(panel, out_png, format = "png", quality = 95)
info <- image_info(panel)
cat(sprintf("Saved: %s  (%d x %d px)\n", out_png, info$width, info$height))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_cellchat_dmod_weight_circles.sessionInfo.txt"))
})
