#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_dotplots.R
#
# Dot plots of DEG-filtered CellChat interactions.
#   X axis  : source → target cell-type or subtype pairs
#   Y axis  : ligand-receptor pair names
#   Dot size: −log10(p-value)  [interaction significance]
#   Dot color: communication probability  [interaction strength]
#
# Row/column order follows the project canonical ordering
# (CELLTYPE_ORDER and ORDERED_DISPLAY from manuscript_figure_utils.R).
# Subtype labels use short display names (Epi_1, T_CD4, …).
#
# Cell-type plots: all non-empty source→target pairs (top 40 L-R pairs)
# Subtype plots  : Epi/CAF → Mac/T subset (top 35 L-R pairs)
#
# Outputs (results/figures/cellchat_deg_dotplots/):
#   ct_dotplot_pre.png, ct_dotplot_on.png, ct_dotplot_panel.png
#   sub_dotplot_pre.png, sub_dotplot_on.png, sub_dotplot_panel.png
# ============================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_dotplots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── 1. Load objects ───────────────────────────────────────────────────────────
cat("Loading objects...\n")
cc_pre_ct  <- readRDS(file.path(rds_dir, "cellchat_deg_pre.rds"))
cc_on_ct   <- readRDS(file.path(rds_dir, "cellchat_deg_on.rds"))
cc_pre_sub <- readRDS(file.path(rds_dir, "cellchat_deg_pre_subtypes.rds"))
cc_on_sub  <- readRDS(file.path(rds_dir, "cellchat_deg_on_subtypes.rds"))
cat("  Loaded.\n\n")

# ── 2. Extract communication dataframes ───────────────────────────────────────
extract_comm <- function(cc, condition) {
  df <- tryCatch(
    subsetCommunication(cc, thresh = 0.05),
    error = function(e) {
      warning(conditionMessage(e)); NULL
    }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df$condition <- condition
  df
}

# ── 3. Apply display names to subtype dataframes ──────────────────────────────
apply_display <- function(df, rmap) {
  if (is.null(df)) return(NULL)
  df$source <- ifelse(df$source %in% names(rmap), rmap[df$source], df$source)
  df$target <- ifelse(df$target %in% names(rmap), rmap[df$target], df$target)
  df
}

# ── 4. Pair ordering helper ───────────────────────────────────────────────────
make_pair_levels <- function(src_order, tgt_order, pairs_in_data) {
  canonical <- as.vector(outer(
    src_order, tgt_order,
    function(s, t) paste0(s, " → ", t)
  ))
  c(intersect(canonical, pairs_in_data),
    setdiff(pairs_in_data, canonical))
}

# ── 5. Extract count matrix with optional display-name rename ─────────────────
get_count_mat <- function(cc, rename_map = NULL) {
  cnt <- cc@net$count
  if (!is.null(rename_map)) {
    rn <- rownames(cnt)
    rownames(cnt) <- colnames(cnt) <-
      ifelse(rn %in% names(rename_map), rename_map[rn], rn)
  }
  cnt
}

# ── 6. Dot plot function ──────────────────────────────────────────────────────
# size  = count of interactions (@net$count[source, target])
# color = communication probability of this specific L-R pair
make_dotplot <- function(df, cnt_mat, src_order, tgt_order, title, top_n = 40) {
  if (is.null(df) || nrow(df) == 0)
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No data") + theme_void())

  # LR label
  lr_col      <- if ("interaction_name_2" %in% names(df)) "interaction_name_2" else "interaction_name"
  df$lr_label <- df[[lr_col]]

  # Top N L-R pairs by maximum probability across all cell pairs
  lr_max <- sort(tapply(df$prob, df$lr_label, max, na.rm = TRUE), decreasing = TRUE)
  top_lr  <- names(lr_max)[seq_len(min(top_n, length(lr_max)))]
  df      <- df[df$lr_label %in% top_lr, , drop = FALSE]

  # Attach interaction count per source→target pair from @net$count
  df$count <- mapply(function(src, tgt) {
    if (src %in% rownames(cnt_mat) && tgt %in% colnames(cnt_mat))
      cnt_mat[src, tgt]
    else NA_integer_
  }, df$source, df$target)

  # Source → target pair label and canonical order
  df$pair  <- paste0(df$source, " → ", df$target)
  pair_lev <- make_pair_levels(src_order, tgt_order, unique(df$pair))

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
      name   = "Interaction\nstrength",
      colors = c("#F7F7F7", "#FCBBA1", "#FB6A4A", "#CB181D", "#67000D"),
      limits = c(0, max_prob)
    ) +
    labs(title = title, x = NULL, y = "Ligand-receptor pair") +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 14),
      axis.text.y      = element_text(size = 14),
      axis.title.y     = element_text(size = 16),
      plot.title       = element_text(face = "bold", size = 20, hjust = 0.5),
      legend.position  = "right",
      legend.text      = element_text(size = 12),
      legend.title     = element_text(size = 13),
      legend.key.size  = unit(0.6, "cm"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
    )
}

# Differential dot plot: On − Pre
# color = prob_on - prob_pre (red = On-enriched, blue = Pre-enriched)
# size  = mean(count_on, count_pre), or max available
make_diff_dotplot <- function(df_pre, df_on, cnt_pre, cnt_on,
                              src_order, tgt_order, title, top_n = 40) {
  lr_col <- "interaction_name_2"

  prep <- function(df, cond) {
    if (is.null(df) || nrow(df) == 0) return(NULL)
    lc <- if (lr_col %in% names(df)) lr_col else "interaction_name"
    df$lr_label <- df[[lc]]
    df$pair     <- paste0(df$source, " → ", df$target)
    df$count    <- mapply(function(s, t) {
      mat <- if (cond == "on") cnt_on else cnt_pre
      if (s %in% rownames(mat) && t %in% colnames(mat)) mat[s, t] else NA_integer_
    }, df$source, df$target)
    df[, c("lr_label", "pair", "source", "target", "prob", "count")]
  }

  pre_p <- prep(df_pre, "pre")
  on_p  <- prep(df_on,  "on")

  if (is.null(pre_p) && is.null(on_p))
    return(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No data") + theme_void())

  # Merge on lr_label × pair
  merged <- merge(
    if (!is.null(pre_p)) pre_p else data.frame(lr_label = character(), pair = character(),
                                                prob = numeric(), count = numeric()),
    if (!is.null(on_p))  on_p  else data.frame(lr_label = character(), pair = character(),
                                                prob = numeric(), count = numeric()),
    by = c("lr_label", "pair"), all = TRUE, suffixes = c("_pre", "_on")
  )
  merged$prob_pre[is.na(merged$prob_pre)] <- 0
  merged$prob_on[is.na(merged$prob_on)]   <- 0
  merged$diff_prob <- merged$prob_on - merged$prob_pre
  merged$count_avg <- rowMeans(cbind(merged$count_pre, merged$count_on), na.rm = TRUE)
  merged$count_avg[is.na(merged$count_avg)] <- 1

  # Select top N L-R pairs by absolute differential probability
  lr_max <- sort(tapply(abs(merged$diff_prob), merged$lr_label, max, na.rm = TRUE),
                 decreasing = TRUE)
  top_lr  <- names(lr_max)[seq_len(min(top_n, length(lr_max)))]
  merged  <- merged[merged$lr_label %in% top_lr, , drop = FALSE]

  pair_lev <- make_pair_levels(src_order, tgt_order, unique(merged$pair))
  merged$pair     <- factor(merged$pair,     levels = pair_lev)
  merged$lr_label <- factor(merged$lr_label, levels = rev(top_lr))

  max_abs <- max(abs(merged$diff_prob), na.rm = TRUE)

  ggplot(merged, aes(x = pair, y = lr_label, size = count_avg, color = diff_prob)) +
    geom_point(alpha = 0.9) +
    scale_size_continuous(
      name  = "Mean\ncount",
      range = c(0.8, 6),
      breaks = pretty(range(merged$count_avg, na.rm = TRUE), n = 4)
    ) +
    scale_color_gradientn(
      name   = "ΔProb\n(On − Pre)",
      colors = c("#053061", "#2166AC", "#F7F7F7", "#D6604D", "#67001F"),
      limits = c(-max_abs, max_abs)
    ) +
    labs(title = title, x = NULL, y = "Ligand-receptor pair") +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 14),
      axis.text.y      = element_text(size = 14),
      axis.title.y     = element_text(size = 16),
      plot.title       = element_text(face = "bold", size = 20, hjust = 0.5),
      legend.position  = "right",
      legend.text      = element_text(size = 12),
      legend.title     = element_text(size = 13),
      legend.key.size  = unit(0.6, "cm"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
    )
}

# ── 6. CELL-TYPE dot plots ────────────────────────────────────────────────────
cat("── Cell-type dot plots ──\n")

pre_ct_df <- extract_comm(cc_pre_ct, "Pre-treatment")
on_ct_df  <- extract_comm(cc_on_ct,  "On-treatment")

cnt_pre_ct <- get_count_mat(cc_pre_ct)
cnt_on_ct  <- get_count_mat(cc_on_ct)

p_pre_ct <- make_dotplot(
  pre_ct_df, cnt_pre_ct, CELLTYPE_ORDER, CELLTYPE_ORDER,
  "Pre-treatment  |  L-R interactions (cell types)", top_n = 40
)
p_on_ct <- make_dotplot(
  on_ct_df, cnt_on_ct, CELLTYPE_ORDER, CELLTYPE_ORDER,
  "On-treatment  |  L-R interactions (cell types)", top_n = 40
)

ggsave(file.path(out_dir, "ct_dotplot_pre.png"), p_pre_ct,
       width = 14, height = 10, dpi = 180, bg = "white")
cat("  saved: ct_dotplot_pre.png\n")

ggsave(file.path(out_dir, "ct_dotplot_on.png"), p_on_ct,
       width = 14, height = 10, dpi = 180, bg = "white")
cat("  saved: ct_dotplot_on.png\n")

p_diff_ct <- make_diff_dotplot(
  pre_ct_df, on_ct_df, cnt_pre_ct, cnt_on_ct,
  CELLTYPE_ORDER, CELLTYPE_ORDER,
  "On − Pre differential  |  L-R interactions (cell types)", top_n = 40
)
ggsave(file.path(out_dir, "ct_dotplot_diff.png"), p_diff_ct,
       width = 14, height = 10, dpi = 180, bg = "white")
cat("  saved: ct_dotplot_diff.png\n")

panel_ct <- (p_pre_ct | p_on_ct | p_diff_ct) +
  plot_annotation(
    title = "CellChat DEG-filtered L-R interactions — cell-type level",
    theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))
  )
ggsave(file.path(out_dir, "ct_dotplot_panel.png"), panel_ct,
       width = 42, height = 10, dpi = 180, bg = "white")
cat("  saved: ct_dotplot_panel.png\n\n")

# ── 7. SUBTYPE dot plots ──────────────────────────────────────────────────────
cat("── Subtype dot plots ──\n")

pre_sub_df <- apply_display(extract_comm(cc_pre_sub, "Pre-treatment"), SUBTYPE_RENAME)
on_sub_df  <- apply_display(extract_comm(cc_on_sub,  "On-treatment"),  SUBTYPE_RENAME)

# Biologically focused source/target selection
SOURCE_DISPLAY <- c("Epi_1", "Epi_2", "Epi_3", "Epi_4",
                    "mCAF_1", "mCAF_2", "ssCAF_1")
TARGET_DISPLAY <- c("Mac_1", "Mac_2", "Mono_1",
                    "T_CD8_1", "T_CD8_2", "Treg", "T_CD4")

filter_sub <- function(df) {
  if (is.null(df)) return(NULL)
  df[df$source %in% SOURCE_DISPLAY & df$target %in% TARGET_DISPLAY, , drop = FALSE]
}

cnt_pre_sub <- get_count_mat(cc_pre_sub, SUBTYPE_RENAME)
cnt_on_sub  <- get_count_mat(cc_on_sub,  SUBTYPE_RENAME)

p_pre_sub <- make_dotplot(
  filter_sub(pre_sub_df), cnt_pre_sub, SOURCE_DISPLAY, TARGET_DISPLAY,
  "Pre-treatment  |  L-R interactions (Epi/CAF → Mac/T)", top_n = 35
)
p_on_sub <- make_dotplot(
  filter_sub(on_sub_df), cnt_on_sub, SOURCE_DISPLAY, TARGET_DISPLAY,
  "On-treatment  |  L-R interactions (Epi/CAF → Mac/T)", top_n = 35
)

ggsave(file.path(out_dir, "sub_dotplot_pre.png"), p_pre_sub,
       width = 14, height = 10, dpi = 180, bg = "white")
cat("  saved: sub_dotplot_pre.png\n")

ggsave(file.path(out_dir, "sub_dotplot_on.png"), p_on_sub,
       width = 14, height = 10, dpi = 180, bg = "white")
cat("  saved: sub_dotplot_on.png\n")

p_diff_sub <- make_diff_dotplot(
  filter_sub(pre_sub_df), filter_sub(on_sub_df), cnt_pre_sub, cnt_on_sub,
  SOURCE_DISPLAY, TARGET_DISPLAY,
  "On − Pre differential  |  L-R interactions (Epi/CAF → Mac/T)", top_n = 35
)
ggsave(file.path(out_dir, "sub_dotplot_diff.png"), p_diff_sub,
       width = 14, height = 10, dpi = 180, bg = "white")
cat("  saved: sub_dotplot_diff.png\n")

panel_sub <- (p_pre_sub | p_on_sub | p_diff_sub) +
  plot_annotation(
    title = "CellChat DEG-filtered L-R interactions — subtype level (Epi/CAF → Mac/T)",
    theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))
  )
ggsave(file.path(out_dir, "sub_dotplot_panel.png"), panel_sub,
       width = 42, height = 10, dpi = 180, bg = "white")
cat("  saved: sub_dotplot_panel.png\n")

# ── 8. Save interaction tables ───────────────────────────────────────────────
cat("\n── Saving interaction tables ──\n")

tbl_dir <- file.path(crc_base, "results", "tables", "cellchat_deg_interactions")
dir.create(tbl_dir, showWarnings = FALSE, recursive = TRUE)

# Helper: attach pair count and clean column order
prep_table <- function(df, cnt_mat) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df$pair_count <- mapply(function(src, tgt) {
    if (src %in% rownames(cnt_mat) && tgt %in% colnames(cnt_mat))
      cnt_mat[src, tgt]
    else NA_integer_
  }, df$source, df$target)
  # canonical column order
  keep <- c("condition", "source", "target", "interaction_name", "interaction_name_2",
            "pathway_name", "ligand", "receptor", "prob", "pval", "pair_count")
  keep <- intersect(keep, colnames(df))
  df[order(df$source, df$target, -df$prob), keep, drop = FALSE]
}

# Cell-type tables
ct_all <- rbind(
  prep_table(pre_ct_df, cnt_pre_ct),
  prep_table(on_ct_df,  cnt_on_ct)
)
write.csv(ct_all, file.path(tbl_dir, "celltype_interactions_all.csv"), row.names = FALSE)
cat("  saved: celltype_interactions_all.csv  (", nrow(ct_all), "rows )\n", sep = "")

write.csv(prep_table(pre_ct_df, cnt_pre_ct),
          file.path(tbl_dir, "celltype_interactions_pre.csv"), row.names = FALSE)
write.csv(prep_table(on_ct_df,  cnt_on_ct),
          file.path(tbl_dir, "celltype_interactions_on.csv"),  row.names = FALSE)
cat("  saved: celltype_interactions_pre.csv / _on.csv\n")

# Subtype tables (display names, ALL pairs — not filtered to Epi/CAF→Mac/T)
sub_all <- rbind(
  prep_table(pre_sub_df, cnt_pre_sub),
  prep_table(on_sub_df,  cnt_on_sub)
)
write.csv(sub_all, file.path(tbl_dir, "subtype_interactions_all.csv"), row.names = FALSE)
cat("  saved: subtype_interactions_all.csv  (", nrow(sub_all), "rows )\n", sep = "")

write.csv(prep_table(pre_sub_df, cnt_pre_sub),
          file.path(tbl_dir, "subtype_interactions_pre.csv"), row.names = FALSE)
write.csv(prep_table(on_sub_df,  cnt_on_sub),
          file.path(tbl_dir, "subtype_interactions_on.csv"),  row.names = FALSE)
cat("  saved: subtype_interactions_pre.csv / _on.csv\n")

cat("\nDone.\n  Figures : ", out_dir, "\n  Tables  : ", tbl_dir, "\n", sep = "")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_cellchat_deg_dotplots.sessionInfo.txt"))
})
