#!/usr/bin/env Rscript
# cellchat_d_modules_heatmap_v2.R
#
# Replot interaction_heatmap.png with:
#   - Right-side row annotations: #interactions, #cell-types, ratio
#   - Larger dendrograms, thicker dendrogram lines
#
# Reads pre-computed matrix from:
#   results/tables/cellchat_d_module_interaction_counts.csv

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_d_modules")

# ── Load saved matrix ─────────────────────────────────────────────────────────
mat_raw <- read.csv(
  file.path(crc_base, "results/tables/cellchat_d_module_interaction_counts.csv"),
  row.names = 1, check.names = FALSE)
mat <- as.matrix(mat_raw)
mat[is.na(mat)] <- 0
cat(sprintf("Matrix: %d modules × %d cell-type pairs\n", nrow(mat), ncol(mat)))

# ── Row-wise summary statistics ───────────────────────────────────────────────
# Total interactions per D module
n_int <- rowSums(mat)

# Number of unique cell types involved per D module
#   (union of sources and targets across active pairs)
get_n_ct <- function(row_vec, pair_names) {
  active <- pair_names[row_vec > 0]
  if (length(active) == 0) return(0L)
  parts <- strsplit(active, " \u2192 ")        # split on →
  cts   <- unique(unlist(parts))
  length(cts)
}
n_ct  <- vapply(seq_len(nrow(mat)),
                function(i) get_n_ct(mat[i, ], colnames(mat)),
                integer(1))
ratio <- ifelse(n_ct > 0, round(n_int / n_ct, 1), 0)

cat("Row-wise summary:\n")
print(data.frame(module = rownames(mat), n_int = n_int, n_ct = n_ct, ratio = ratio))

# ── Colour scale ──────────────────────────────────────────────────────────────
col_fun <- colorRamp2(c(0, max(mat) / 2, max(mat)),
                      c("white", "#FEA500", "#B2182B"))

# ── Right-side annotation ─────────────────────────────────────────────────────
# Three separate columns: bar for #Int, text for #CT and Ratio
ann_gp  <- gpar(fontsize = 13)
head_gp <- gpar(fontsize = 13, fontface = "bold")

bar_cols <- ifelse(n_int > 0, "#D6604D", "#DDDDDD")

ra <- rowAnnotation(
  `Int`  = anno_barplot(
    n_int,
    gp        = gpar(fill = bar_cols, col = bar_cols),
    border    = FALSE,
    bar_width = 0.7,
    width     = unit(2.5, "cm"),
    axis_param = list(gp = gpar(fontsize = 8))
  ),
  `#CT` = anno_text(
    sprintf("%2d", n_ct),
    gp    = ann_gp,
    just  = "centre",
    width = unit(1.0, "cm")
  ),
  `Ratio` = anno_text(
    sprintf("%5.1f", ratio),
    gp    = ann_gp,
    just  = "right",
    width = unit(1.5, "cm")
  ),
  annotation_name_gp   = head_gp,
  annotation_name_side = "top",
  gap = unit(2, "mm")
)

# ── Heatmap ───────────────────────────────────────────────────────────────────
ht <- Heatmap(
  mat,
  name             = "Interaction\ncount",
  col              = col_fun,
  cluster_rows     = TRUE,
  cluster_columns  = TRUE,
  row_names_side   = "left",
  column_names_rot = 45,
  column_names_gp  = gpar(fontsize = 13),
  row_names_gp     = gpar(fontsize = 14),
  column_title     = "Cell-type pairs (source \u2192 target)",
  row_title        = "D module",
  column_title_gp  = gpar(fontsize = 16, fontface = "bold"),
  row_title_gp     = gpar(fontsize = 16, fontface = "bold"),

  # ── Larger, thicker dendrograms ───────────────────────────────────────────
  row_dend_width      = unit(3.5, "cm"),
  column_dend_height  = unit(3.5, "cm"),
  row_dend_gp         = gpar(lwd = 2.5),
  column_dend_gp      = gpar(lwd = 2.5),

  right_annotation = ra,

  heatmap_legend_param = list(
    title          = "Interaction\ncount",
    title_gp       = gpar(fontsize = 13, fontface = "bold"),
    labels_gp      = gpar(fontsize = 12),
    legend_height  = unit(3, "cm"),
    grid_width     = unit(4, "mm")
  )
)

# ── Save ──────────────────────────────────────────────────────────────────────
out_png <- file.path(out_dir, "interaction_heatmap_v2.png")
out_pdf <- file.path(out_dir, "interaction_heatmap_v2.pdf")

w <- max(14, ncol(mat) * 0.6) + 5   # +5 for right annotation (bar + 2 text cols)
h <- max(8,  nrow(mat) * 0.4)

png(out_png, width = w, height = h, units = "in", res = 180, bg = "white")
draw(ht, padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

pdf(out_pdf, width = w, height = h)
draw(ht, padding = unit(c(4, 4, 4, 4), "mm"))
dev.off()

cat(sprintf("Saved: %s\n", out_png))
cat(sprintf("Saved: %s\n", out_pdf))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_cellchat_d_modules_heatmap_v2.sessionInfo.txt"))
})
