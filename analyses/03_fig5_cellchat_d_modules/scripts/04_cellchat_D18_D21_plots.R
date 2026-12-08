#!/usr/bin/env Rscript
# cellchat_D18_D21_plots.R
#
# Heatmaps and dotplots for CellChat D-modules D18 and D21.
# Both objects are cell-type level (7 broad types).
#
# Outputs: results/figures/cellchat_d_modules/D18_D21/
#   heatmap_count_D18.png, heatmap_count_D21.png
#   heatmap_weight_D18.png, heatmap_weight_D21.png
#   heatmap_panel_count.png, heatmap_panel_weight.png
#   dotplot_D18.png, dotplot_D21.png, dotplot_panel.png

suppressPackageStartupMessages({
  library(CellChat)
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
  library(gridExtra)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data/rds/cellchat_d_modules")
out_dir  <- file.path(crc_base, "results/figures/cellchat_d_modules/D18_D21")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

MODULES <- c("D18", "D21")

# ── 1. Load objects ───────────────────────────────────────────────────────────
cat("Loading D18 and D21...\n")
cc <- setNames(
  lapply(MODULES, function(m) readRDS(file.path(rds_dir, sprintf("cellchat_%s.rds", m)))),
  MODULES
)

# Canonical cell-type order (from manuscript_figure_utils.R — map to actual labels)
# Actual labels in these objects use the full strings
CT_MAP <- c(
  "Tumor / Epithelial" = "Tumor / Epithelial",
  "T & NK cells"       = "T & NK cells",
  "Myeloid cells"      = "Myeloid cells",
  "Fibroblasts"        = "Fibroblasts",
  "Endothelial"        = "Endothelial",
  "B cells"            = "B cells",
  "Mast cells"         = "Mast cells"
)
CT_ORDER_LOCAL <- names(CT_MAP)  # in canonical compartment order

# Module-specific palettes (match circle plot colors: pick distinct for D18/D21)
MOD_PALETTE <- list(
  D18 = c("#2166AC", "#92C5DE"),   # blue tones  → count/weight
  D21 = c("#B2182B", "#F4A582")    # red tones   → count/weight
)

# ── 2. Heatmap helper ─────────────────────────────────────────────────────────
make_heatmap <- function(cc_obj, measure = "count", title, color_pal = "Blues",
                         font_size = 14) {
  netVisual_heatmap(cc_obj,
                    measure        = measure,
                    color.heatmap  = color_pal,
                    font.size      = font_size,
                    font.size.title= font_size + 2,
                    title.name     = title,
                    remove.isolate = FALSE)
}

render_ht <- function(path, w, h, expr, pointsize = 12) {
  png(path, width = w, height = h, units = "in", res = 180, bg = "white",
      pointsize = pointsize)
  tryCatch({ ht <- force(expr); draw(ht) },
           error = function(e) { plot.new(); text(0.5, 0.5, conditionMessage(e)) })
  dev.off()
  cat("  saved:", basename(path), "\n")
}

cat("\n── Heatmaps ──\n")
for (m in MODULES) {
  render_ht(file.path(out_dir, sprintf("heatmap_count_%s.png", m)), 10, 8,
    make_heatmap(cc[[m]], "count", sprintf("%s — interaction count", m), "Blues"))
  render_ht(file.path(out_dir, sprintf("heatmap_weight_%s.png", m)), 10, 8,
    make_heatmap(cc[[m]], "weight", sprintf("%s — interaction weight", m), "BuGn"))
}

# Side-by-side panel (count)
load_grob <- function(f) {
  if (!file.exists(f)) return(textGrob(basename(f), gp = gpar(col = "grey50")))
  rasterGrob(readPNG(f), interpolate = TRUE)
}
for (measure in c("count", "weight")) {
  panel <- arrangeGrob(
    load_grob(file.path(out_dir, sprintf("heatmap_%s_D18.png", measure))),
    load_grob(file.path(out_dir, sprintf("heatmap_%s_D21.png", measure))),
    ncol = 2,
    top  = textGrob(sprintf("D18 | D21 — interaction %s", measure),
                    gp = gpar(fontface = "bold", fontsize = 18))
  )
  ggsave(file.path(out_dir, sprintf("heatmap_panel_%s.png", measure)), panel,
         width = 20, height = 9, dpi = 180, bg = "white")
  cat(sprintf("  saved: heatmap_panel_%s.png\n", measure))
}

# ── 3. Dotplot function ───────────────────────────────────────────────────────
make_dotplot_mod <- function(cc_obj, mod_name, top_n = 40) {
  df <- tryCatch(subsetCommunication(cc_obj, thresh = 0.05),
                 error = function(e) { warning(e$message); NULL })
  if (is.null(df) || nrow(df) == 0)
    return(ggplot() + annotate("text", 0.5, 0.5, label = "No interactions") + theme_void())

  lr_col      <- if ("interaction_name_2" %in% names(df)) "interaction_name_2" else "interaction_name"
  df$lr_label <- df[[lr_col]]

  # Top N by max prob
  lr_max <- sort(tapply(df$prob, df$lr_label, max, na.rm = TRUE), decreasing = TRUE)
  top_lr  <- names(lr_max)[seq_len(min(top_n, length(lr_max)))]
  df      <- df[df$lr_label %in% top_lr, , drop = FALSE]

  # Attach count per source→target
  cnt <- cc_obj@net$count
  df$count <- mapply(function(s, t)
    if (s %in% rownames(cnt) && t %in% colnames(cnt)) cnt[s, t] else NA_integer_,
    df$source, df$target)

  df$pair <- paste0(df$source, " \u2192 ", df$target)

  # Canonical pair ordering
  pairs_canonical <- as.vector(outer(CT_ORDER_LOCAL, CT_ORDER_LOCAL,
                                     function(s, t) paste0(s, " \u2192 ", t)))
  present_pairs   <- unique(df$pair)
  pair_lev        <- c(intersect(pairs_canonical, present_pairs),
                       setdiff(present_pairs, pairs_canonical))

  df$pair     <- factor(df$pair,     levels = pair_lev)
  df$lr_label <- factor(df$lr_label, levels = rev(top_lr))

  max_prob  <- max(df$prob,  na.rm = TRUE)
  max_count <- max(df$count, na.rm = TRUE)

  ggplot(df, aes(x = pair, y = lr_label, size = count, color = prob)) +
    geom_point(alpha = 0.9) +
    scale_size_continuous(
      name   = "Interaction\ncount",
      range  = c(0.8, 6),
      limits = c(1, max_count),
      breaks = pretty(c(1, max_count), n = 4)
    ) +
    scale_color_gradientn(
      name   = "Comm.\nprob.",
      colors = c("#F7F7F7", "#FCBBA1", "#FB6A4A", "#CB181D", "#67000D"),
      limits = c(0, max_prob)
    ) +
    labs(title = sprintf("%s — L-R interactions (top %d pairs)", mod_name, top_n),
         x = NULL, y = "Ligand-receptor pair") +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 12),
      axis.text.y      = element_text(size = 11),
      axis.title.y     = element_text(size = 13),
      plot.title       = element_text(face = "bold", size = 16, hjust = 0.5),
      legend.position  = "right",
      legend.text      = element_text(size = 11),
      legend.title     = element_text(size = 12),
      legend.key.size  = unit(0.5, "cm"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
    )
}

cat("\n── Dotplots ──\n")
plots <- lapply(MODULES, function(m) {
  p <- make_dotplot_mod(cc[[m]], m, top_n = 40)
  ggsave(file.path(out_dir, sprintf("dotplot_%s.png", m)), p,
         width = 16, height = 12, dpi = 180, bg = "white")
  cat(sprintf("  saved: dotplot_%s.png\n", m))
  p
})

panel_dot <- (plots[[1]] | plots[[2]]) +
  plot_annotation(
    title = "D18 | D21 — Ligand-receptor interactions (cell-type level)",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
  )
ggsave(file.path(out_dir, "dotplot_panel.png"), panel_dot,
       width = 32, height = 12, dpi = 180, bg = "white")
cat("  saved: dotplot_panel.png\n")

cat("\nDone. All figures in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_cellchat_D18_D21_plots.sessionInfo.txt"))
})
