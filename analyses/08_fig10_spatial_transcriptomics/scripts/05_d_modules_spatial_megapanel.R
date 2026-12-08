#!/usr/bin/env Rscript
# ============================================================
# d_modules_spatial_megapanel.R
#
# Assembles D-module spatial panels into two layouts:
#
#   Full panel  : 6 rows (C1-C4, L1-L2) x 28 cols (D1-D28)
#     → all_d_modules_spatial_panel.png / .pdf
#
#   Core panel  : 6 rows (C1-C4, L1-L2) x  4 cols (D1, D7, D18, D21)
#     → core_d_modules_spatial_panel.png / .pdf
#
# Each cell = one per-sample PNG: {mid}/{mid}_spatial_{sample}.png
# Row label  = sample ID (first column only)
# Column label = module ID (first row only)
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
})

sp_dir  <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/d_modules/spatial")
out_dir <- sp_dir

# Canonical order ─────────────────────────────────────────────────────────────
module_ids <- paste0("D", 1:28)

module_labels <- c(
  D1  = "D1 (LIV-spot)", D2  = "D2",             D3  = "D3",
  D4  = "D4",            D5  = "D5",              D6  = "D6",
  D7  = "D7 (PRO-spot)", D8  = "D8",              D9  = "D9",
  D10 = "D10",           D11 = "D11",             D12 = "D12",
  D13 = "D13",           D14 = "D14",             D15 = "D15",
  D16 = "D16",           D17 = "D17",             D18 = "D18 (INF-spot)",
  D19 = "D19 (LUN-spot)",D20 = "D20",             D21 = "D21 (MES/ABD-spot)",
  D22 = "D22",           D23 = "D23",             D24 = "D24",
  D25 = "D25",           D26 = "D26",             D27 = "D27",
  D28 = "D28"
)

samples <- c("C1", "C2", "C3", "C4", "L1", "L2")

# Core modules for main paper
CORE <- c("D1", "D7", "D18", "D21")

# ── Build per-cell ggplot ─────────────────────────────────────────────────────
# show_col_title : add module label above (first row)
# show_row_label : add sample tag on left  (first col)
make_cell <- function(mid, sample,
                      show_col_title = FALSE,
                      show_row_label = FALSE,
                      title_size = 9,
                      tag_size   = 10) {

  path <- file.path(sp_dir, mid, paste0(mid, "_spatial_", sample, ".png"))

  if (!file.exists(path)) {
    p <- ggplot() + theme_void() +
      annotate("text", x = 0.5, y = 0.5,
               label = paste(mid, sample, "missing"),
               size = 3, color = "grey50")
  } else {
    img <- png::readPNG(path)
    p <- ggplot() +
      theme_void() +
      annotation_custom(
        grid::rasterGrob(img,
                         width  = unit(1, "npc"),
                         height = unit(1, "npc"),
                         interpolate = TRUE),
        xmin = -Inf, xmax = Inf,
        ymin = -Inf, ymax = Inf
      )
  }

  if (show_col_title) {
    p <- p + ggtitle(module_labels[[mid]]) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold",
                                  size = title_size, margin = margin(b = 2))
      )
  }

  if (show_row_label) {
    p <- p + labs(tag = sample) +
      theme(
        plot.tag          = element_text(size = tag_size, face = "bold",
                                         hjust = 1),
        plot.tag.position = "left"
      )
  }

  p
}

# ── Assemble grid ─────────────────────────────────────────────────────────────
build_grid <- function(mods, title_size = 9, tag_size = 10) {
  plots <- list()
  for (si in seq_along(samples)) {
    s <- samples[si]
    for (mi in seq_along(mods)) {
      m <- mods[mi]
      p <- make_cell(m, s,
                     show_col_title = (si == 1),
                     show_row_label = (mi == 1),
                     title_size = title_size,
                     tag_size   = tag_size)
      plots[[length(plots) + 1]] <- p
    }
  }
  wrap_plots(plots, ncol = length(mods))
}

# ── Full panel: 6 rows x 28 cols ──────────────────────────────────────────────
cat("Building full panel (6 x 28)...\n")
full_grid <- build_grid(module_ids, title_size = 9, tag_size = 10) +
  plot_annotation(
    title    = "D modules — spatial scores by sample (rows: C1-C4 colon, L1-L2 liver met)",
    subtitle = "Columns: D1-D28  |  RdBu score gradient  |  source: wang_spatial_tme_subtypes.rds",
    theme    = theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size  = 9, color = "grey40")
    )
  )

# Each cell ~2 x 2 in → 56 x 12 in
W_full <- length(module_ids) * 2      # 56
H_full <- length(samples)    * 2      # 12

cat(sprintf("  Saving full panel: %.0f x %.0f in\n", W_full, H_full))
ggsave(file.path(out_dir, "all_d_modules_spatial_panel.png"),
       full_grid, width = W_full, height = H_full,
       dpi = 150, bg = "white", limitsize = FALSE)
ggsave(file.path(out_dir, "all_d_modules_spatial_panel.pdf"),
       full_grid, width = W_full, height = H_full,
       bg = "white", limitsize = FALSE)
cat("  saved: all_d_modules_spatial_panel.png / .pdf\n")

# ── Core panel: 6 rows x 4 cols (D1, D7, D18, D21) ───────────────────────────
cat("\nBuilding core panel (6 x 4: D1, D7, D18, D21)...\n")
core_grid <- build_grid(CORE, title_size = 14, tag_size = 14) +
  plot_annotation(
    title    = "Core D modules — spatial scores by sample",
    subtitle = "D1 (LIV-spot)  |  D7 (PRO-spot)  |  D18 (INF-spot)  |  D21 (MES/ABD-spot)",
    theme    = theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 18),
      plot.subtitle = element_text(hjust = 0.5, size  = 12, color = "grey40")
    )
  )

# Each cell ~4 x 4 in → 16 x 24 in
W_core <- length(CORE)    * 4     # 16
H_core <- length(samples) * 4     # 24

cat(sprintf("  Saving core panel: %.0f x %.0f in\n", W_core, H_core))
ggsave(file.path(out_dir, "core_d_modules_spatial_panel.png"),
       core_grid, width = W_core, height = H_core,
       dpi = 180, bg = "white", limitsize = FALSE)
ggsave(file.path(out_dir, "core_d_modules_spatial_panel.pdf"),
       core_grid, width = W_core, height = H_core,
       bg = "white", limitsize = FALSE)
cat("  saved: core_d_modules_spatial_panel.png / .pdf\n")

cat("\nDone. Output:\n  ", out_dir, "\n", sep = "")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_d_modules_spatial_megapanel.sessionInfo.txt"))
})
