#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_on_pre_panel.R
#
# Reload saved CellChat objects and assemble a multi-panel
# figure with all results from the DEG on-vs-pre comparison.
#
# Layout (4 columns):
#   A  B  C  D      circle pre count | circle on count | diff count | diff weight
#   E  F  G  —      circle pre wgt   | circle on wgt   | barplot    | (blank)
#   H  H  H  H      bubble comparison (full width)
#
# Outputs:
#   results/figures/cellchat_deg_on_pre/panel_all_results.png
#   results/figures/cellchat_deg_on_pre/panel_all_results.pdf
# ============================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(png)
  library(grid)
  library(gridExtra)
  library(ggplot2)
  library(cowplot)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_on_pre")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load CellChat objects ───────────────────────────────────────────────
cat("Loading CellChat objects ...\n")
cellchat.pre    <- readRDS(file.path(rds_dir, "cellchat_deg_pre.rds"))
cellchat.on     <- readRDS(file.path(rds_dir, "cellchat_deg_on.rds"))
cellchat.merged <- readRDS(file.path(rds_dir, "cellchat_deg_on_pre_merged.rds"))
cat("  Loaded.\n")

group_size.pre <- as.numeric(table(cellchat.pre@idents))
group_size.on  <- as.numeric(table(cellchat.on@idents))

# ── 2. Re-render each plot to PNG ─────────────────────────────────────────
cat("Rendering individual PNGs ...\n")

render_base <- function(path, w, h, expr) {
  png(path, width = w, height = h, units = "in", res = 180, bg = "white")
  force(expr)
  dev.off()
  cat(sprintf("  saved: %s\n", basename(path)))
}

# A — circle pre count
render_base(file.path(out_dir, "circle_pre_count.png"), 5, 5, {
  netVisual_circle(
    cellchat.pre@net$count,
    vertex.weight = group_size.pre, weight.scale = TRUE, label.edge = FALSE,
    title.name = "Pre-treatment: interaction count"
  )
})

# B — circle on count
render_base(file.path(out_dir, "circle_on_count.png"), 5, 5, {
  netVisual_circle(
    cellchat.on@net$count,
    vertex.weight = group_size.on, weight.scale = TRUE, label.edge = FALSE,
    title.name = "On-treatment: interaction count"
  )
})

# C — diff count
render_base(file.path(out_dir, "diff_count.png"), 5, 5, {
  netVisual_diffInteraction(
    cellchat.merged, weight.scale = TRUE, measure = "count",
    title.name = "Differential count (On − Pre)"
  )
})

# D — diff weight
render_base(file.path(out_dir, "diff_weight.png"), 5, 5, {
  netVisual_diffInteraction(
    cellchat.merged, weight.scale = TRUE, measure = "weight",
    title.name = "Differential weight (On − Pre)"
  )
})

# E — circle pre weight
render_base(file.path(out_dir, "circle_pre_weight.png"), 5, 5, {
  netVisual_circle(
    cellchat.pre@net$weight,
    vertex.weight = group_size.pre, weight.scale = TRUE, label.edge = FALSE,
    title.name = "Pre-treatment: interaction weight"
  )
})

# F — circle on weight
render_base(file.path(out_dir, "circle_on_weight.png"), 5, 5, {
  netVisual_circle(
    cellchat.on@net$weight,
    vertex.weight = group_size.on, weight.scale = TRUE, label.edge = FALSE,
    title.name = "On-treatment: interaction weight"
  )
})

# G — barplot (re-render to consistent size)
total_pre <- sum(cellchat.pre@net$count, na.rm = TRUE)
total_on  <- sum(cellchat.on@net$count,  na.rm = TRUE)
bar_df <- data.frame(
  Condition    = factor(c("Pre-treatment", "On-treatment"),
                        levels = c("Pre-treatment", "On-treatment")),
  Interactions = c(total_pre, total_on)
)
p_bar <- ggplot(bar_df, aes(x = Condition, y = Interactions, fill = Condition)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = Interactions), vjust = -0.4, size = 4.5, fontface = "bold") +
  scale_fill_manual(values = c("Pre-treatment" = "#2166AC", "On-treatment" = "#B2182B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Total interactions", y = "Count", x = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
ggsave(file.path(out_dir, "barplot_panel.png"), p_bar, width = 4, height = 4.5, dpi = 180)
cat("  saved: barplot_panel.png\n")

# H — bubble comparison (wide) — with enlarged axis text
SOURCE_CELLS <- c("Fibroblasts", "Myeloid cells", "Tumor / Epithelial")
TARGET_CELLS <- c("T & NK cells", "B cells", "Tumor / Epithelial")
p_bubble <- tryCatch(
  netVisual_bubble(
    cellchat.merged,
    sources.use    = SOURCE_CELLS,
    targets.use    = TARGET_CELLS,
    comparison     = c(1, 2),
    angle.x        = 45,
    remove.isolate = FALSE
  ) +
    theme(
      axis.text.x  = element_text(size = 12, angle = 45, hjust = 1),
      axis.text.y  = element_text(size = 12),
      axis.title   = element_text(size = 12),
      legend.text  = element_text(size = 10),
      legend.title = element_text(size = 11),
      strip.text   = element_text(size = 11, face = "bold")
    ),
  error = function(e) {
    ggplot() +
      annotate("text", x=0.5, y=0.5, label=paste("Bubble error:", conditionMessage(e))) +
      theme_void()
  }
)
ggsave(file.path(out_dir, "bubble_comparison.png"), p_bubble,
       width = 20, height = 7, dpi = 180, bg = "white")
cat("  saved: bubble_comparison.png\n")

# ── 3. Read PNGs back as grobs ────────────────────────────────────────────
cat("Assembling panel ...\n")

load_grob <- function(fname) {
  path <- file.path(out_dir, fname)
  if (!file.exists(path)) {
    g <- textGrob(sprintf("(missing: %s)", fname), gp = gpar(col = "grey50"))
    return(g)
  }
  img <- readPNG(path)
  rasterGrob(img, interpolate = TRUE)
}

# Short descriptions shown below each panel
desc <- list(
  A = "A. Pre-treatment: number of significant\nL-R interactions between cell types",
  B = "B. On-treatment: number of significant\nL-R interactions between cell types",
  C = "C. Differential count (On − Pre):\nred = gained on-treatment, blue = lost",
  D = "D. Differential weight (On − Pre):\nred = stronger on-treatment, blue = weaker",
  E = "E. Pre-treatment: interaction weight\n(mean communication probability)",
  F = "F. On-treatment: interaction weight\n(mean communication probability)",
  G = "G. Total L-R interaction count\nper condition (DEG-filtered DB)",
  H = "H. Comparative bubble plot: DEG-filtered L-R pairs\nacross conditions (sources: Fibroblasts, Myeloid, Tumor / Epithelial → targets: T & NK, B cells, Tumor)"
)

make_panel <- function(fname, label_text) {
  g_img <- load_grob(fname)
  lbl   <- textGrob(label_text, x = 0, just = "left",
                    gp = gpar(fontsize = 7.5, col = "#333333"))
  arrangeGrob(g_img, lbl, ncol = 1, heights = c(0.91, 0.09))
}

pA <- make_panel("circle_pre_count.png",  desc$A)
pB <- make_panel("circle_on_count.png",   desc$B)
pC <- make_panel("diff_count.png",        desc$C)
pD <- make_panel("diff_weight.png",       desc$D)
pE <- make_panel("circle_pre_weight.png", desc$E)
pF <- make_panel("circle_on_weight.png",  desc$F)
pG <- make_panel("barplot_panel.png",     desc$G)
pH <- make_panel("bubble_comparison.png", desc$H)

blank <- rectGrob(gp = gpar(col = NA, fill = NA))

# ── 4. Assemble final panel ───────────────────────────────────────────────
# Layout matrix — 4 columns, 3 rows:
#   Row 1: A B C D
#   Row 2: E F G [blank]
#   Row 3: H H H H  (bubble full width)
layout_mat <- rbind(
  c(1, 2, 3, 4),
  c(5, 6, 7, 9),
  c(8, 8, 8, 8)
)

panel <- arrangeGrob(
  pA, pB, pC, pD,   # 1-4
  pE, pF, pG,        # 5-7
  pH,                # 8 — bubble spans all 4 cols
  blank,             # 9 — placeholder
  layout_matrix = layout_mat,
  heights = c(1, 1, 0.7),
  top = textGrob(
    "CellChat DEG-filtered comparison: Pre-treatment vs On-treatment",
    gp = gpar(fontface = "bold", fontsize = 14)
  )
)

# Save panel
panel_png <- file.path(out_dir, "panel_all_results.png")
panel_pdf <- file.path(out_dir, "panel_all_results.pdf")

ggsave(panel_png, panel, width = 20, height = 16, dpi = 180, bg = "white")
ggsave(panel_pdf, panel, width = 20, height = 16)

cat(sprintf("\nPanel saved:\n  %s\n  %s\n", panel_png, panel_pdf))
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "08_cellchat_deg_on_pre_panel.sessionInfo.txt"))
})
