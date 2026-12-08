#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_heatmaps.R
#
# Sender × receiver interaction heatmaps for the DEG on-vs-pre
# CellChat analysis at two resolutions:
#   (1) Cell-type level (7 broad types)
#   (2) Subtype level  (48 subtypes after MIN_CELLS filter)
#
# Row/column order follows the project canonical ordering:
#   Cell types  → CELLTYPE_ORDER  (manuscript_figure_utils.R)
#   Subtypes    → ORDERED_DISPLAY (via SUBTYPE_RENAME)
#   Subtype labels are shown as display names (Epi_1, T_CD4, …)
#
# Outputs (results/figures/cellchat_deg_heatmaps/):
#   ct_pre_count.png, ct_on_count.png, ct_diff_count.png
#   ct_pre_weight.png, ct_on_weight.png, ct_diff_weight.png
#   ct_panel_count.png, ct_panel_weight.png
#   sub_pre_count.png, sub_on_count.png, sub_diff_count.png
#   sub_pre_weight.png, sub_on_weight.png, sub_diff_weight.png
# ============================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(png)
  library(grid)
  library(gridExtra)
  library(ComplexHeatmap)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_heatmaps")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── 1. Canonical orderings ────────────────────────────────────────────────────
# Cell-type order (7 broad types)
CT_ORDER <- CELLTYPE_ORDER

# Subtype order: ORDERED_DISPLAY uses display names → map back to full names
display_to_full <- setNames(names(SUBTYPE_RENAME), SUBTYPE_RENAME)
SUB_ORDER_FULL <- unname(display_to_full[intersect(ORDERED_DISPLAY, names(display_to_full))])
SUB_ORDER_FULL <- SUB_ORDER_FULL[!is.na(SUB_ORDER_FULL)]

cat("Canonical cell-type order:", paste(CT_ORDER, collapse = " > "), "\n")
cat("Subtype order length:", length(SUB_ORDER_FULL), "\n\n")

# ── 2. Reorder / rename helpers ───────────────────────────────────────────────
# Reorder a square matrix rows+cols to match desired, unmatched appended last
reorder_mat <- function(mat, desired) {
  current <- rownames(mat)
  ord <- c(intersect(desired, current), setdiff(current, desired))
  mat[ord, ord, drop = FALSE]
}

# Rename row/colnames of a matrix using a named map (full → display)
rename_mat <- function(mat, rmap) {
  rn <- rownames(mat)
  rownames(mat) <- colnames(mat) <- ifelse(rn %in% names(rmap), rmap[rn], rn)
  mat
}

# Apply canonical order (and optional rename) to a single CellChat object
prep_single <- function(cc, desired, rename_map = NULL) {
  cc@net$count  <- reorder_mat(cc@net$count,  desired)
  cc@net$weight <- reorder_mat(cc@net$weight, desired)
  if (!is.null(rename_map)) {
    cc@net$count  <- rename_mat(cc@net$count,  rename_map)
    cc@net$weight <- rename_mat(cc@net$weight, rename_map)
  }
  ord <- rownames(cc@net$count)
  raw_idents <- as.character(cc@idents)
  new_idents <- if (!is.null(rename_map))
    ifelse(raw_idents %in% names(rename_map), rename_map[raw_idents], raw_idents)
  else raw_idents
  cc@idents <- factor(new_idents, levels = ord)
  cc
}

# Apply canonical order (and optional rename) to a merged CellChat object
prep_merged <- function(cc, desired, rename_map = NULL) {
  for (i in seq_along(cc@net)) {
    cc@net[[i]]$count  <- reorder_mat(cc@net[[i]]$count,  desired)
    cc@net[[i]]$weight <- reorder_mat(cc@net[[i]]$weight, desired)
    if (!is.null(rename_map)) {
      cc@net[[i]]$count  <- rename_mat(cc@net[[i]]$count,  rename_map)
      cc@net[[i]]$weight <- rename_mat(cc@net[[i]]$weight, rename_map)
    }
  }
  ord <- rownames(cc@net[[1]]$count)
  raw_idents <- as.character(cc@idents)
  new_idents <- if (!is.null(rename_map))
    ifelse(raw_idents %in% names(rename_map), rename_map[raw_idents], raw_idents)
  else raw_idents
  cc@idents <- factor(new_idents, levels = ord)
  cc
}

# ── 3. Load and prepare CellChat objects ──────────────────────────────────────
cat("Loading CellChat objects...\n")

cc_pre_ct    <- prep_single(readRDS(file.path(rds_dir, "cellchat_deg_pre.rds")),    CT_ORDER)
cc_on_ct     <- prep_single(readRDS(file.path(rds_dir, "cellchat_deg_on.rds")),     CT_ORDER)
cc_merged_ct <- prep_merged(readRDS(file.path(rds_dir, "cellchat_deg_on_pre_merged.rds")), CT_ORDER)

cc_pre_sub    <- prep_single(readRDS(file.path(rds_dir, "cellchat_deg_pre_subtypes.rds")),
                              SUB_ORDER_FULL, SUBTYPE_RENAME)
cc_on_sub     <- prep_single(readRDS(file.path(rds_dir, "cellchat_deg_on_subtypes.rds")),
                              SUB_ORDER_FULL, SUBTYPE_RENAME)
cc_merged_sub <- prep_merged(readRDS(file.path(rds_dir, "cellchat_deg_on_pre_subtypes_merged.rds")),
                              SUB_ORDER_FULL, SUBTYPE_RENAME)

cat("  All loaded and ordered.\n\n")

# ── 4. Render helper ──────────────────────────────────────────────────────────
render_ht <- function(path, w, h, expr, pointsize = 12) {
  png(path, width = w, height = h, units = "in", res = 180, bg = "white", pointsize = pointsize)
  tryCatch(
    { ht <- force(expr); draw(ht) },
    error = function(e) { plot.new(); text(0.5, 0.5, conditionMessage(e), cex = 0.8) }
  )
  dev.off()
  cat(sprintf("  saved: %s\n", basename(path)))
}

# ── 4b. Patched netVisual_heatmap — adds axis_param to anno_barplot ───────────
netVisual_heatmap_patched <- function(object, comparison = c(1, 2),
    measure = c("count", "weight"), signaling = NULL,
    slot.name = c("netP", "net"), color.use = NULL, color.heatmap = NULL,
    title.name = NULL, width = NULL, height = NULL,
    ylim.top = NULL, ylim.right = NULL,
    font.size = 8, font.size.title = 10,
    cluster.rows = FALSE, cluster.cols = FALSE,
    sources.use = NULL, targets.use = NULL,
    remove.isolate = FALSE, row.show = NULL, col.show = NULL) {

  if (!is.null(measure)) measure <- match.arg(measure)
  slot.name <- match.arg(slot.name)

  if (class(object@net[[1]]) == "list") {
    message("Do heatmap based on a merged object \n")
    if (is.null(color.heatmap)) color.heatmap <- c("#2166ac", "#b2182b")
    obj1 <- object@net[[comparison[1]]][[measure]]
    obj2 <- object@net[[comparison[2]]][[measure]]
    net.diff <- obj2 - obj1
    if (measure == "count") { if (is.null(title.name)) title.name = "Differential number of interactions" }
    else if (measure == "weight") { if (is.null(title.name)) title.name = "Differential interaction strength" }
    legend.name = "Relative values"
  } else {
    message("Do heatmap based on a single object \n")
    if (is.null(color.heatmap)) color.heatmap <- "Reds"
    if (!is.null(signaling)) {
      prob <- slot(object, slot.name)$prob
      if (slot.name == "net") prob[object@net$pval > thresh] <- 0
      net.diff <- prob[, , signaling]
      if (is.null(title.name)) title.name = paste0(signaling, " signaling network")
      legend.name <- "Communication Prob."
    } else if (!is.null(measure)) {
      net.diff <- object@net[[measure]]
      if (measure == "count") { if (is.null(title.name)) title.name = "Number of interactions" }
      else if (measure == "weight") { if (is.null(title.name)) title.name = "Interaction strength" }
      legend.name <- title.name
    }
  }

  net <- net.diff
  if ((!is.null(sources.use)) | (!is.null(targets.use))) {
    df.net <- reshape2::melt(net, value.name = "value")
    colnames(df.net)[1:2] <- c("source", "target")
    if (!is.null(sources.use)) {
      if (is.numeric(sources.use)) sources.use <- rownames(net.diff)[sources.use]
      df.net <- subset(df.net, source %in% sources.use)
    }
    if (!is.null(targets.use)) {
      if (is.numeric(targets.use)) targets.use <- rownames(net.diff)[targets.use]
      df.net <- subset(df.net, target %in% targets.use)
    }
    cells.level <- rownames(net.diff)
    df.net$source <- factor(df.net$source, levels = cells.level)
    df.net$target <- factor(df.net$target, levels = cells.level)
    df.net$value[is.na(df.net$value)] <- 0
    net <- tapply(df.net[["value"]], list(df.net[["source"]], df.net[["target"]]), sum)
  }

  net[is.na(net)] <- 0
  if (is.null(color.use)) color.use <- CellChat::scPalette(ncol(net))
  names(color.use) <- colnames(net)
  color.use.row <- color.use; color.use.col <- color.use

  if (remove.isolate) {
    idx1 <- which(Matrix::rowSums(net) == 0)
    idx2 <- which(Matrix::colSums(net) == 0)
    if (length(idx1) > 0) { net <- net[-idx1, ]; color.use.row <- color.use.row[-idx1] }
    if (length(idx2) > 0) { net <- net[, -idx2]; color.use.col <- color.use.col[-idx2] }
  }

  mat <- net
  if (!is.null(row.show)) { mat <- mat[row.show, , drop = FALSE]; color.use.row <- color.use.row[row.show] }
  if (!is.null(col.show)) { mat <- mat[, col.show, drop = FALSE]; color.use.col <- color.use.col[col.show] }

  if (min(mat) < 0) {
    color.heatmap.use = get("colorRamp3", envir = asNamespace("circlize"))(c(min(mat), 0, max(mat)),
        c(color.heatmap[1], "#f7f7f7", color.heatmap[2]))
    colorbar.break <- c(round(min(mat, na.rm = TRUE),
        digits = nchar(sub(".*\\.(0*).*", "\\1", min(mat, na.rm = TRUE))) + 1),
        0, round(max(mat, na.rm = TRUE),
        digits = nchar(sub(".*\\.(0*).*", "\\1", max(mat, na.rm = TRUE))) + 1))
  } else {
    if (length(color.heatmap) == 3) {
      color.heatmap.use = get("colorRamp3", envir = asNamespace("circlize"))(c(0, min(mat), max(mat)), color.heatmap)
    } else if (length(color.heatmap) == 2) {
      color.heatmap.use = get("colorRamp3", envir = asNamespace("circlize"))(c(min(mat), max(mat)), color.heatmap)
    } else if (length(color.heatmap) == 1) {
      color.heatmap.use = (grDevices::colorRampPalette(
          (RColorBrewer::brewer.pal(n = 9, name = color.heatmap))))(100)
    }
    colorbar.break <- c(round(min(mat, na.rm = TRUE),
        digits = nchar(sub(".*\\.(0*).*", "\\1", min(mat, na.rm = TRUE))) + 1),
        round(max(mat, na.rm = TRUE),
        digits = nchar(sub(".*\\.(0*).*", "\\1", max(mat, na.rm = TRUE))) + 1))
  }

  df.col <- data.frame(group = colnames(mat)); rownames(df.col) <- colnames(mat)
  df.row <- data.frame(group = rownames(mat)); rownames(df.row) <- rownames(mat)

  col_annotation <- ComplexHeatmap::HeatmapAnnotation(
      df = df.col, col = list(group = color.use.col),
      which = "column", show_legend = FALSE, show_annotation_name = FALSE,
      simple_anno_size = grid::unit(0.2, "cm"))
  row_annotation <- ComplexHeatmap::HeatmapAnnotation(
      df = df.row, col = list(group = color.use.row),
      which = "row", show_legend = FALSE, show_annotation_name = FALSE,
      simple_anno_size = grid::unit(0.2, "cm"))

  # Patched: axis_param uses font.size; explicit barplot height/width
  ha1 <- ComplexHeatmap::rowAnnotation(
      Strength = ComplexHeatmap::anno_barplot(
          rowSums(abs(mat)), border = FALSE,
          gp = gpar(fill = color.use.row, col = color.use.row),
          add_numbers = FALSE, ylim = ylim.right,
          width = grid::unit(6, "cm"),
          axis_param = list(gp = gpar(fontsize = font.size))),
      show_annotation_name = FALSE)
  ha2 <- ComplexHeatmap::HeatmapAnnotation(
      Strength = ComplexHeatmap::anno_barplot(
          colSums(abs(mat)), border = FALSE,
          gp = gpar(fill = color.use.col, col = color.use.col),
          add_numbers = FALSE, ylim = ylim.top,
          height = grid::unit(6, "cm"),
          axis_param = list(gp = gpar(fontsize = font.size))),
      show_annotation_name = FALSE)

  if (sum(abs(mat) > 0) == 1) {
    color.heatmap.use = c("white", color.heatmap.use)
  } else {
    mat[mat == 0] <- NA
  }

  ht1 <- ComplexHeatmap::Heatmap(mat, col = color.heatmap.use, na_col = "white",
      name = legend.name, bottom_annotation = col_annotation,
      left_annotation = row_annotation, top_annotation = ha2,
      right_annotation = ha1, cluster_rows = cluster.rows,
      cluster_columns = cluster.rows, row_names_side = "left",
      row_names_rot = 0, row_names_gp = gpar(fontsize = font.size),
      column_names_gp = gpar(fontsize = font.size), column_title = title.name,
      column_title_gp = gpar(fontsize = font.size.title), column_title_side = "top",
      column_names_rot = 90,
      row_title = "Sources (Sender)", row_title_gp = gpar(fontsize = font.size.title),
      row_title_rot = 90,
      row_names_max_width = ComplexHeatmap::max_text_width(
          rownames(mat), gp = gpar(fontsize = font.size)),
      column_names_max_height = ComplexHeatmap::max_text_width(
          colnames(mat), gp = gpar(fontsize = font.size)),
      heatmap_legend_param = list(
          title_gp = gpar(fontsize = font.size * 0.6, fontface = "plain"),
          title_position = "leftcenter-rot", border = NA,
          legend_height = unit(20, "mm"),
          labels_gp = gpar(fontsize = font.size * 0.6),
          grid_width = unit(2, "mm")))
  return(ht1)
}

# ── 5. CELL-TYPE heatmaps ─────────────────────────────────────────────────────
cat("── Cell-type heatmaps ──\n")

render_ht(file.path(out_dir, "ct_pre_count.png"), 10, 8,
  netVisual_heatmap(cc_pre_ct, measure = "count",
                    color.heatmap = "Blues", remove.isolate = TRUE,
                    font.size = 14, font.size.title = 14,
                    title.name = "Pre-treatment — interaction count"))

render_ht(file.path(out_dir, "ct_on_count.png"), 10, 8,
  netVisual_heatmap(cc_on_ct, measure = "count",
                    color.heatmap = "Blues", remove.isolate = TRUE,
                    font.size = 14, font.size.title = 14,
                    title.name = "On-treatment — interaction count"))

render_ht(file.path(out_dir, "ct_diff_count.png"), 10, 8,
  netVisual_heatmap(cc_merged_ct, comparison = c(1, 2), measure = "count",
                    remove.isolate = TRUE,
                    font.size = 14, font.size.title = 14,
                    title.name = "Differential count (On − Pre)"))

render_ht(file.path(out_dir, "ct_pre_weight.png"), 10, 8,
  netVisual_heatmap(cc_pre_ct, measure = "weight",
                    color.heatmap = "BuGn", remove.isolate = TRUE,
                    font.size = 14, font.size.title = 14,
                    title.name = "Pre-treatment — interaction weight"))

render_ht(file.path(out_dir, "ct_on_weight.png"), 10, 8,
  netVisual_heatmap(cc_on_ct, measure = "weight",
                    color.heatmap = "BuGn", remove.isolate = TRUE,
                    font.size = 14, font.size.title = 14,
                    title.name = "On-treatment — interaction weight"))

render_ht(file.path(out_dir, "ct_diff_weight.png"), 10, 8,
  netVisual_heatmap(cc_merged_ct, comparison = c(1, 2), measure = "weight",
                    remove.isolate = TRUE,
                    font.size = 14, font.size.title = 14,
                    title.name = "Differential weight (On − Pre)"))

# ── 6. Cell-type panels ───────────────────────────────────────────────────────
cat("\n── Cell-type panels ──\n")

load_grob <- function(fname) {
  p <- file.path(out_dir, fname)
  if (!file.exists(p)) return(textGrob(sprintf("(missing: %s)", fname), gp = gpar(col = "grey50")))
  rasterGrob(readPNG(p), interpolate = TRUE)
}

panel_count <- arrangeGrob(
  load_grob("ct_pre_count.png"),
  load_grob("ct_on_count.png"),
  load_grob("ct_diff_count.png"),
  ncol = 3,
  top  = textGrob("Cell-type interaction count: Pre | On | Differential",
                   gp = gpar(fontface = "bold", fontsize = 16))
)
ggsave(file.path(out_dir, "ct_panel_count.png"), panel_count,
       width = 30, height = 9, dpi = 180, bg = "white")
cat("  saved: ct_panel_count.png\n")

panel_weight <- arrangeGrob(
  load_grob("ct_pre_weight.png"),
  load_grob("ct_on_weight.png"),
  load_grob("ct_diff_weight.png"),
  ncol = 3,
  top  = textGrob("Cell-type interaction weight: Pre | On | Differential",
                   gp = gpar(fontface = "bold", fontsize = 16))
)
ggsave(file.path(out_dir, "ct_panel_weight.png"), panel_weight,
       width = 30, height = 9, dpi = 180, bg = "white")
cat("  saved: ct_panel_weight.png\n")

# ── 7. SUBTYPE heatmaps ───────────────────────────────────────────────────────
cat("\n── Subtype heatmaps ──\n")

render_ht(file.path(out_dir, "sub_pre_count.png"), 80, 72,
  netVisual_heatmap_patched(cc_pre_sub, measure = "count",
                    color.heatmap = "Blues", font.size = 64, font.size.title = 80,
                    remove.isolate = TRUE,
                    title.name = "Pre-treatment — interaction count (subtypes)"),
  pointsize = 32)

render_ht(file.path(out_dir, "sub_on_count.png"), 80, 72,
  netVisual_heatmap_patched(cc_on_sub, measure = "count",
                    color.heatmap = "Blues", font.size = 64, font.size.title = 80,
                    remove.isolate = TRUE,
                    title.name = "On-treatment — interaction count (subtypes)"),
  pointsize = 32)

render_ht(file.path(out_dir, "sub_diff_count.png"), 80, 72,
  netVisual_heatmap_patched(cc_merged_sub, comparison = c(1, 2), measure = "count",
                    font.size = 64, font.size.title = 80, remove.isolate = TRUE,
                    title.name = "Differential count (On − Pre, subtypes)"),
  pointsize = 32)

render_ht(file.path(out_dir, "sub_pre_weight.png"), 80, 72,
  netVisual_heatmap_patched(cc_pre_sub, measure = "weight",
                    color.heatmap = "BuGn", font.size = 64, font.size.title = 80,
                    remove.isolate = TRUE,
                    title.name = "Pre-treatment — interaction weight (subtypes)"),
  pointsize = 32)

render_ht(file.path(out_dir, "sub_on_weight.png"), 80, 72,
  netVisual_heatmap_patched(cc_on_sub, measure = "weight",
                    color.heatmap = "BuGn", font.size = 64, font.size.title = 80,
                    remove.isolate = TRUE,
                    title.name = "On-treatment — interaction weight (subtypes)"),
  pointsize = 32)

render_ht(file.path(out_dir, "sub_diff_weight.png"), 80, 72,
  netVisual_heatmap_patched(cc_merged_sub, comparison = c(1, 2), measure = "weight",
                    font.size = 64, font.size.title = 80, remove.isolate = TRUE,
                    title.name = "Differential weight (On − Pre, subtypes)"),
  pointsize = 32)

cat("\nDone. All figures in:\n  ", out_dir, "\n", sep = "")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_cellchat_deg_heatmaps.sessionInfo.txt"))
})
