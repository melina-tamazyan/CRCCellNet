#!/usr/bin/env Rscript
# Assemble SE1-SE9 spatial panel PNGs into one megapanel.
# Reads existing panels from results/figures/spatial_ecotypes/spatial/SE*/

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
})

sp_dir  <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/spatial_ecotypes/spatial")
out_dir <- sp_dir

se_ids <- paste0("SE", 1:9)

png_to_gg <- function(path, title = NULL) {
  img <- png::readPNG(path)
  g <- ggplot() + theme_void() +
    annotation_custom(
      grid::rasterGrob(img, width = unit(1,"npc"), height = unit(1,"npc"),
                       interpolate = TRUE),
      xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf)
  if (!is.null(title))
    g <- g + ggtitle(title) +
      theme(plot.title = element_text(hjust=0.5, face="bold", size=9,
                                      margin=margin(b=2)))
  g
}

plots <- list()
for (se in se_ids) {
  path <- file.path(sp_dir, se, paste0(se, "_spatial_panel.png"))
  if (!file.exists(path)) { cat("  Missing:", path, "\n"); next }
  plots[[se]] <- png_to_gg(path, title = se)
  cat("  Loaded:", se, "\n")
}

cat(sprintf("Assembling %d SE panels...\n", length(plots)))

NCOLS <- 3
mega <- wrap_plots(plots, ncol = NCOLS) +
  plot_annotation(
    title    = "Spatial EcoTyper SE1-SE9 -- spatial scores (C1-C4 colon, L1-L2 liver met)",
    subtitle = "RdBu score | pt.size.factor=300 | source: wang_spatial_tme_subtypes.rds",
    theme    = theme(
      plot.title    = element_text(hjust=0.5, face="bold", size=14),
      plot.subtitle = element_text(hjust=0.5, size=9, color="grey40")))

W <- NCOLS * 5
H <- ceiling(length(plots) / NCOLS) * 3.5

ggsave(file.path(out_dir, "all_SE_spatial_panel.png"),
       mega, width=W, height=H, dpi=150, bg="white", limitsize=FALSE)
ggsave(file.path(out_dir, "all_SE_spatial_panel.pdf"),
       mega, width=W, height=H, bg="white", limitsize=FALSE)

cat("Done:", file.path(out_dir, "all_SE_spatial_panel.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_spatial_ecotypes_megapanel.sessionInfo.txt"))
})
