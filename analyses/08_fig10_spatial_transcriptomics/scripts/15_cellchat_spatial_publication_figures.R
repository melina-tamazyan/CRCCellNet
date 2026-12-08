#!/usr/bin/env Rscript
# cellchat_spatial_publication_figures.R
#
# Publication-ready CellChat spatial figures split into:
#   Figure A — Secreted Microenvironment (cytokines, morphogens, GFs, interleukins)
#   Figure B — Structural Niche (ECM-Receptor: COL, FN1, LAMININ, TENASCIN, integrins)
#
# Usage:
#   Batch (Rscript): set SAVE_PDF <- TRUE  below; run via Rscript
#   Interactive    : set SAVE_PDF <- FALSE; source() in RStudio; inspect cellchat_plots
#
#   After sourcing, all plots are in cellchat_plots:
#     cellchat_plots$ranknet$secreted            # rankNet bar — Secreted
#     cellchat_plots$ranknet$ecm                 # rankNet bar — ECM
#     cellchat_plots$overview$secreted$C2        # bubble: all senders, C2, Secreted
#     cellchat_plots$overview$ecm$L1             # bubble: all senders, L1, ECM
#     cellchat_plots$focused$secreted$Fibroblasts$C2  # bubble: fibroblasts→all, C2
#     cellchat_plots$focused$ecm$Epithelial$L2   # bubble: epithelial→all, L2, ECM
#
#   Quick-view helpers (defined at bottom):
#     show_overview("secreted", "C2")
#     show_focused("secreted", "Fibroblasts", "C2")
#     show_ranknet("ecm")

suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

# ══════════════════════════════════════════════════════════════════════════════
# USER-FACING FLAGS
# ══════════════════════════════════════════════════════════════════════════════

SAVE_PDF <- TRUE   # FALSE = skip all file I/O; plots still built and stored

# ══════════════════════════════════════════════════════════════════════════════
# PUBLICATION PARAMETERS  (edit these to tune the plots)
# ══════════════════════════════════════════════════════════════════════════════

THRESH_OVERVIEW  <- 0.001  # p-value threshold — overview (strict → sparse)
THRESH_FOCUSED   <- 0.005  # p-value threshold — focused per-group plots
MAX_LR_OVERVIEW  <- 20     # max L-R pair rows shown in overview per sample
MAX_LR_FOCUSED   <- 15     # max L-R pair rows shown in focused per sample

FONT_SIZE_BUBBLE  <- 8     # axis label font size inside bubble plots
ANGLE_X           <- 90    # x-axis label rotation (90 = vertical = compact)

# Pathway flow cut: pathways whose total flow < this fraction of the max are hidden
RANKNET_MIN_FRAC  <- 0.05  # 0.05 = keep top 95th-percentile pathways only

# Physical layout constants (controls PDF sizing)
ROW_H    <- 0.30   # inches per L-R pair row (Y-axis)
COL_W    <- 0.52   # inches per source->target column (X-axis)
MARGIN_W <- 4.2    # fixed width margin (legend + y-axis labels)
MARGIN_H <- 3.0    # fixed height margin (title + rotated x-labels)

# Sample colours: colon = blues, liver mets = reds
SAMPLE_COLORS <- c(
  C1 = "#2166AC", C2 = "#4393C3", C3 = "#74ADD1", C4 = "#ABD9E9",
  L1 = "#D6604D", L2 = "#B2182B"
)

# Source cell groups for focused bubble plots
SOURCE_GROUPS <- list(
  Epithelial  = "Tumor / Epithelial",
  Fibroblasts = "Fibroblasts",
  Myeloid     = "Myeloid cells",
  Lymphoid    = c("T & NK cells", "B cells"),
  Endothelial = "Endothelial"
)

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_base <- file.path(crc_base, "results", "figures", "cellchat_spatial")

# ══════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════

cat("Loading cellchat.list ...\n")
cellchat.list <- readRDS(file.path(rds_dir, "cellchat_spatial_wang_subtype.RData"))
sample_names  <- names(cellchat.list)
cat("  Samples:", paste(sample_names, collapse = ", "), "\n\n")

# Classify active pathways by CellChatDB annotation
db_int     <- CellChatDB.human$interaction
all_active <- unique(unlist(lapply(cellchat.list, function(cc) cc@netP$pathways)))

secreted_active <- intersect(all_active,
                             unique(db_int$pathway_name[db_int$annotation == "Secreted Signaling"]))
ecm_active      <- intersect(all_active,
                             unique(db_int$pathway_name[db_int$annotation == "ECM-Receptor"]))

cat("== Pathway classification ==\n")
cat(sprintf("  Secreted Signaling : %d\n", length(secreted_active)))
cat(sprintf("  ECM-Receptor       : %d  -> %s\n",
            length(ecm_active), paste(sort(ecm_active), collapse = ", ")))
cat("\n")

if (!length(secreted_active)) stop("No Secreted Signaling pathways detected.")
if (!length(ecm_active))      stop("No ECM-Receptor pathways detected.")

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

# ── Info flow per pathway per sample ──────────────────────────────────────────
get_info_flow <- function(cc, sample_nm, pathway_filter = NULL) {
  pws <- cc@netP$pathways
  if (!length(pws)) return(data.frame())
  if (!is.null(pathway_filter)) pws <- intersect(pws, pathway_filter)
  if (!length(pws)) return(data.frame())
  prob_arr <- cc@netP$prob
  rows <- lapply(pws, function(pw) {
    idx <- which(cc@netP$pathways == pw)
    if (!length(idx)) return(NULL)
    data.frame(sample = sample_nm, pathway = pw,
               info_flow = sum(prob_arr[, , idx[1]], na.rm = TRUE),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows[!sapply(rows, is.null)])
}

# ── rankNet stacked bar ────────────────────────────────────────────────────────
# Drops pathways whose total flow < RANKNET_MIN_FRAC × max flow (invisible bars).
# Returns a ggplot object.
plot_ranknet_custom <- function(flow_df, category_label, sample_colors) {
  pw_totals  <- tapply(flow_df$info_flow, flow_df$pathway, sum, na.rm = TRUE)
  min_flow   <- max(pw_totals, na.rm = TRUE) * RANKNET_MIN_FRAC
  active_pws <- names(pw_totals[pw_totals >= min_flow])
  flow_df    <- flow_df[flow_df$pathway %in% active_pws, , drop = FALSE]
  if (nrow(flow_df) == 0) return(NULL)

  pw_order        <- names(sort(pw_totals[active_pws]))
  flow_df$pathway <- factor(flow_df$pathway, levels = pw_order)
  flow_df$sample  <- factor(flow_df$sample,  levels = names(sample_colors))

  ggplot(flow_df, aes(x = pathway, y = info_flow, fill = sample)) +
    geom_bar(stat = "identity", width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = sample_colors, name = "Sample") +
    labs(x = NULL,
         y     = "Information flow (sum of communication probability)",
         title = paste0("Information Flow — ", category_label),
         subtitle = "C1–C4 colon primary · L1–L2 liver metastasis") +
    theme_classic(base_size = 11) +
    theme(plot.title    = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 9, color = "grey40"),
          axis.text.y   = element_text(size = 9),
          legend.position = "right")
}

# ── Single bubble panel — returns list(plot, n_lr, n_ct) or NULL ─────────────
# n_lr = actual Y-axis rows; n_ct = actual X-axis source->target columns.
# Both measured after all filters so PDF dimensions are exact.
pub_bubble_item <- function(cc, sname, pathway_filter,
                             sources.use  = NULL,
                             targets.use  = NULL,
                             thresh       = THRESH_OVERVIEW,
                             max_lr_pairs = MAX_LR_OVERVIEW,
                             font.size    = FONT_SIZE_BUBBLE,
                             angle.x      = ANGLE_X) {

  paths_in <- intersect(pathway_filter, cc@netP$pathways)
  if (!length(paths_in)) return(NULL)

  df_sig <- tryCatch(
    subsetCommunication(cc, slot.name = "net", thresh = thresh),
    error = function(e) NULL
  )
  if (is.null(df_sig) || nrow(df_sig) == 0) return(NULL)

  df_sig <- df_sig[df_sig$pathway_name %in% paths_in, , drop = FALSE]

  ident_levels <- levels(cc@idents)
  src_use <- if (!is.null(sources.use)) intersect(sources.use, ident_levels) else NULL
  tgt_use <- if (!is.null(targets.use)) intersect(targets.use, ident_levels) else NULL

  if (!is.null(src_use)) {
    if (!length(src_use)) return(NULL)
    df_sig <- df_sig[df_sig$source %in% src_use, , drop = FALSE]
  }
  if (!is.null(tgt_use)) {
    if (!length(tgt_use)) return(NULL)
    df_sig <- df_sig[df_sig$target %in% tgt_use, , drop = FALSE]
  }
  if (nrow(df_sig) == 0) return(NULL)

  pair_mean  <- tapply(df_sig$prob, df_sig$interaction_name, mean)
  top_pairs  <- head(names(sort(pair_mean, decreasing = TRUE)), max_lr_pairs)
  pairLR_use <- data.frame(interaction_name = top_pairs, stringsAsFactors = FALSE)

  df_top <- df_sig[df_sig$interaction_name %in% top_pairs, , drop = FALSE]
  n_lr   <- length(unique(df_top$interaction_name))
  n_ct   <- nrow(unique(df_top[, c("source", "target")]))

  p <- tryCatch(
    netVisual_bubble(
      cc,
      sources.use    = src_use,
      targets.use    = tgt_use,
      pairLR.use     = pairLR_use,
      remove.isolate = TRUE,
      angle.x        = angle.x,
      font.size      = font.size
    ),
    error = function(e) { message("  [", sname, "] bubble error: ", e$message); NULL }
  )
  if (is.null(p)) return(NULL)

  p <- p +
    ggtitle(sname) +
    theme(
      plot.title      = element_text(face = "bold", size = 10, hjust = 0.5),
      axis.text.x     = element_text(angle = angle.x,
                                     hjust = if (angle.x >= 45) 1 else 0.5,
                                     vjust = if (angle.x >= 45) 1 else 0.5,
                                     size  = font.size - 1),
      axis.text.y     = element_text(vjust = 0.5, size = font.size - 1),
      legend.text     = element_text(size = font.size - 1),
      legend.title    = element_text(size = font.size),
      legend.key.size = unit(0.35, "cm"),
      plot.margin     = unit(c(0.3, 0.5, 1.0, 0.3), "cm")
    )

  list(plot = p, n_lr = n_lr, n_ct = n_ct)
}

# ── Per-panel PDF dimensions from data counts ─────────────────────────────────
panel_dims <- function(n_lr, n_ct) {
  list(
    width  = max(4.0, min(14.0, n_ct * COL_W + MARGIN_W)),
    height = max(3.0, min(18.0, n_lr * ROW_H + MARGIN_H))
  )
}

# ── Build + optionally save a set of bubble items ─────────────────────────────
# Returns list(items = named list of pub_bubble_item results, panel = patchwork ggplot)
make_bubble_set <- function(items,        # named list of pub_bubble_item() results
                             out_dir,      # output directory (used only if SAVE_PDF)
                             prefix,       # file name prefix
                             panel_title,
                             ncol_panel = 3) {

  items_ok <- Filter(Negate(is.null), items)
  if (!length(items_ok)) { cat("    No panels to build\n"); return(invisible(NULL)) }

  n_items  <- length(items_ok)
  n_lr_vec <- sapply(items_ok, function(it) it$n_lr)
  n_ct_vec <- sapply(items_ok, function(it) it$n_ct)

  # ── Patchwork panel ──────────────────────────────────────────────────────────
  n_rows   <- ceiling(n_items / ncol_panel)
  row_nlr  <- sapply(seq_len(n_rows), function(r) {
    idx <- seq((r - 1) * ncol_panel + 1, min(r * ncol_panel, n_items))
    max(n_lr_vec[idx])
  })
  panel_h_abs <- row_nlr * ROW_H + MARGIN_H
  total_h     <- min(sum(panel_h_abs) + 1.5, 28)

  col_widths <- sapply(seq_len(ncol_panel), function(c) {
    idx <- seq(c, n_items, by = ncol_panel)
    if (!length(idx)) return(0)
    max(n_ct_vec[idx]) * COL_W + MARGIN_W
  })
  total_w <- min(sum(col_widths), 28)

  fig_panel <- wrap_plots(lapply(items_ok, function(it) it$plot), ncol = ncol_panel) +
    plot_layout(heights = row_nlr / min(row_nlr)) +
    plot_annotation(
      title    = panel_title,
      subtitle = paste0("thresh<", THRESH_OVERVIEW,
                        " · top ", MAX_LR_OVERVIEW, " LR pairs · ",
                        paste(names(items_ok), collapse = " · ")),
      theme = theme(
        plot.title    = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 8, hjust = 0.5, color = "grey40")
      )
    )

  # ── Save if SAVE_PDF == TRUE ─────────────────────────────────────────────────
  if (SAVE_PDF) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    for (nm in names(items_ok)) {
      it  <- items_ok[[nm]]
      d   <- panel_dims(it$n_lr, it$n_ct)
      out <- file.path(out_dir, paste0(prefix, "_", nm, ".pdf"))
      pdf(out, width = d$width, height = d$height, bg = "white")
      print(it$plot)
      dev.off()
      cat(sprintf("    [%s] saved (%.1f x %.1f in, %d LR x %d CT)\n",
                  nm, d$width, d$height, it$n_lr, it$n_ct))
    }

    pdf(file.path(out_dir, paste0(prefix, "_panel.pdf")),
        width = total_w, height = total_h, bg = "white")
    print(fig_panel)
    dev.off()

    ggsave(file.path(out_dir, paste0(prefix, "_panel.png")),
           fig_panel, width = total_w, height = total_h, dpi = 130, bg = "white")

    cat(sprintf("    Panel saved (%.1f x %.1f in)\n", total_w, total_h))
  }

  list(items = items_ok, panel = fig_panel)
}

# ── Build overview items for all samples ──────────────────────────────────────
# Returns make_bubble_set() result
run_overview_bubbles <- function(cc_list, pathway_filter, out_dir,
                                  prefix, category_label) {
  cat("  Building overview (thresh=", THRESH_OVERVIEW,
      ", max_lr=", MAX_LR_OVERVIEW, ") ...\n")

  items <- lapply(names(cc_list), function(nm) {
    cat("   ", nm, "...\n")
    pub_bubble_item(cc_list[[nm]], nm, pathway_filter,
                    thresh = THRESH_OVERVIEW, max_lr_pairs = MAX_LR_OVERVIEW)
  })
  names(items) <- names(cc_list)

  make_bubble_set(
    items       = items,
    out_dir     = out_dir,
    prefix      = prefix,
    panel_title = paste0(category_label,
                         " — Overview (all senders, thresh<", THRESH_OVERVIEW, ")")
  )
}

# ── Build focused items per source group ──────────────────────────────────────
# Returns named list by group, each element = make_bubble_set() result
run_focused_bubbles <- function(cc_list, source_groups, pathway_filter,
                                 out_dir, prefix, category_label) {
  results <- list()

  for (grp in names(source_groups)) {
    senders  <- source_groups[[grp]]
    grp_slug <- gsub("[ /]", "_", grp)
    cat("  Source group:", grp, "(thresh=", THRESH_FOCUSED,
        ", max_lr=", MAX_LR_FOCUSED, ")\n")

    items <- lapply(names(cc_list), function(nm) {
      src_in <- intersect(senders, levels(cc_list[[nm]]@idents))
      if (!length(src_in)) {
        cat("    [", nm, "] no", grp, "cells — skip\n"); return(NULL)
      }
      cat("    [", nm, "]", paste(src_in, collapse = ", "), "\n")
      pub_bubble_item(cc_list[[nm]], nm, pathway_filter,
                      sources.use = src_in,
                      thresh = THRESH_FOCUSED, max_lr_pairs = MAX_LR_FOCUSED)
    })
    names(items) <- names(cc_list)

    results[[grp]] <- make_bubble_set(
      items       = items,
      out_dir     = file.path(out_dir, grp),
      prefix      = paste0(prefix, "_", grp_slug),
      panel_title = paste0(grp, " -> All targets | ", category_label)
    )
  }
  results
}

# ── Build unified multi-sample data frame ─────────────────────────────────────
# Extracts significant LR interactions for a source group across all samples,
# selects the global top-N LR pairs by mean probability, and returns one
# combined data frame with columns: source, target, interaction_name,
# pathway_name, prob, pval, sample, src_tgt, neglog10p.
build_unified_bubble_data <- function(cc_list,
                                       source_cells,
                                       pathway_filter,
                                       exclude_pathways = NULL,
                                       thresh           = THRESH_FOCUSED,
                                       max_lr_pairs     = MAX_LR_FOCUSED) {
  all_data <- lapply(names(cc_list), function(nm) {
    cc  <- cc_list[[nm]]
    src <- intersect(source_cells, levels(cc@idents))
    if (!length(src)) return(NULL)

    paths_in <- intersect(pathway_filter, cc@netP$pathways)
    if (!is.null(exclude_pathways))
      paths_in <- setdiff(paths_in, exclude_pathways)
    if (!length(paths_in)) return(NULL)

    df <- tryCatch(
      subsetCommunication(cc, slot.name = "net", thresh = thresh),
      error = function(e) NULL
    )
    if (is.null(df) || nrow(df) == 0) return(NULL)

    df <- df[df$source %in% src & df$pathway_name %in% paths_in, , drop = FALSE]
    if (nrow(df) == 0) return(NULL)

    df$sample <- nm
    df
  })

  combined <- do.call(rbind, Filter(Negate(is.null), all_data))
  if (is.null(combined) || nrow(combined) == 0) return(NULL)

  # Global top-N LR pairs by mean probability across all samples
  pair_mean <- tapply(combined$prob, combined$interaction_name, mean, na.rm = TRUE)
  top_pairs <- head(names(sort(pair_mean, decreasing = TRUE)), max_lr_pairs)
  combined  <- combined[combined$interaction_name %in% top_pairs, , drop = FALSE]

  combined$src_tgt   <- paste0(combined$source, " -> ", combined$target)
  combined
}

# ── Draw unified multi-sample bubble plot ─────────────────────────────────────
# Each sample is a column facet; Y-axis (LR pairs) is shared and globally ordered.
# Color = -log10(p-value); size = communication probability.
plot_unified_bubble <- function(df,
                                 sample_order = sample_names,
                                 title        = "Unified multi-sample bubble",
                                 subtitle     = NULL) {
  if (is.null(df) || nrow(df) == 0) {
    message("plot_unified_bubble: no data"); return(NULL)
  }

  # Order LR pairs: highest mean probability at the top
  lr_mean  <- tapply(df$prob, df$interaction_name, mean, na.rm = TRUE)
  lr_order <- names(sort(lr_mean, decreasing = FALSE))  # lowest at bottom
  df$interaction_name <- factor(df$interaction_name, levels = lr_order)

  # Order samples as supplied
  df$sample <- factor(df$sample, levels = intersect(sample_order, unique(df$sample)))

  # X-axis: source -> target pairs, sorted by target name within each sample
  df$src_tgt <- factor(df$src_tgt,
                        levels = unique(df$src_tgt[order(df$target, df$source)]))

  ggplot(df, aes(x = src_tgt, y = interaction_name,
                  size = prob, color = prob)) +
    geom_point(alpha = 0.9) +
    facet_grid(. ~ sample, scales = "free_x", space = "free_x") +
    scale_color_distiller(
      palette   = "RdBu",
      direction = -1,          # blue = low prob, red = high prob
      name      = "Probability"
    ) +
    scale_size_continuous(range = c(1.5, 7), name = "Probability") +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
      axis.text.y      = element_text(size = 8),
      strip.text       = element_text(face = "bold", size = 9,
                                      margin = margin(t = 3, b = 3)),
      strip.background = element_rect(fill = "#F0F0F0", color = NA),
      panel.spacing    = unit(0.15, "cm"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      legend.position  = "right",
      legend.key.size  = unit(0.4, "cm"),
      legend.title     = element_text(size = 8),
      legend.text      = element_text(size = 7),
      plot.title       = element_text(face = "bold", size = 11),
      plot.subtitle    = element_text(size = 8, color = "grey40")
    ) +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE A — Secreted Signaling
# ══════════════════════════════════════════════════════════════════════════════

cat("\n=== FIGURE A: Secreted Signaling (", length(secreted_active), "pathways) ===\n")

cat("A1: rankNet ...\n")
secreted_flow <- do.call(rbind, lapply(sample_names, function(nm)
  get_info_flow(cellchat.list[[nm]], nm, pathway_filter = secreted_active)))

fig_A1 <- NULL
if (nrow(secreted_flow)) {
  pw_tot_A1 <- tapply(secreted_flow$info_flow, secreted_flow$pathway, sum, na.rm = TRUE)
  n_active  <- sum(pw_tot_A1 >= max(pw_tot_A1) * RANKNET_MIN_FRAC)
  cat(sprintf("  A1: %d/%d pathways pass flow threshold\n",
              n_active, length(pw_tot_A1)))
  fig_A1 <- plot_ranknet_custom(secreted_flow, "Secreted Signaling",
                                 SAMPLE_COLORS[sample_names])
  if (SAVE_PDF && !is.null(fig_A1)) {
    h_A1 <- max(6, n_active * 0.38 + 2)
    dir.create(file.path(out_base, "secreted"), recursive = TRUE, showWarnings = FALSE)
    ggsave(file.path(out_base, "secreted", "figA1_secreted_rankNet.pdf"),
           fig_A1, width = 10, height = h_A1, bg = "white")
    ggsave(file.path(out_base, "secreted", "figA1_secreted_rankNet.png"),
           fig_A1, width = 10, height = h_A1, dpi = 180, bg = "white")
    cat(sprintf("  A1 saved (10 x %.0f in)\n", h_A1))
  }
}

cat("A2: overview ...\n")
res_A2_overview <- run_overview_bubbles(
  cc_list        = cellchat.list,
  pathway_filter = secreted_active,
  out_dir        = file.path(out_base, "secreted", "overview"),
  prefix         = "figA2_secreted",
  category_label = "Secreted Signaling"
)

cat("A2: focused per source group ...\n")
res_A2_focused <- run_focused_bubbles(
  cc_list        = cellchat.list,
  source_groups  = SOURCE_GROUPS,
  pathway_filter = secreted_active,
  out_dir        = file.path(out_base, "secreted", "focused"),
  prefix         = "figA2",
  category_label = "Secreted Signaling"
)

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE B — ECM-Receptor
# ══════════════════════════════════════════════════════════════════════════════

cat("\n=== FIGURE B: ECM-Receptor (", length(ecm_active), "pathways) ===\n")

cat("B1: rankNet ...\n")
ecm_flow <- do.call(rbind, lapply(sample_names, function(nm)
  get_info_flow(cellchat.list[[nm]], nm, pathway_filter = ecm_active)))

fig_B1 <- NULL
if (nrow(ecm_flow)) {
  pw_tot_B1 <- tapply(ecm_flow$info_flow, ecm_flow$pathway, sum, na.rm = TRUE)
  n_active  <- sum(pw_tot_B1 >= max(pw_tot_B1) * RANKNET_MIN_FRAC)
  cat(sprintf("  B1: %d/%d pathways pass flow threshold\n",
              n_active, length(pw_tot_B1)))
  fig_B1 <- plot_ranknet_custom(ecm_flow, "ECM-Receptor Signaling",
                                 SAMPLE_COLORS[sample_names])
  if (SAVE_PDF && !is.null(fig_B1)) {
    h_B1 <- max(4, n_active * 0.38 + 2)
    dir.create(file.path(out_base, "ecm"), recursive = TRUE, showWarnings = FALSE)
    ggsave(file.path(out_base, "ecm", "figB1_ecm_rankNet.pdf"),
           fig_B1, width = 10, height = h_B1, bg = "white")
    ggsave(file.path(out_base, "ecm", "figB1_ecm_rankNet.png"),
           fig_B1, width = 10, height = h_B1, dpi = 180, bg = "white")
    cat(sprintf("  B1 saved (10 x %.0f in)\n", h_B1))
  }
}

cat("B2: overview ...\n")
res_B2_overview <- run_overview_bubbles(
  cc_list        = cellchat.list,
  pathway_filter = ecm_active,
  out_dir        = file.path(out_base, "ecm", "overview"),
  prefix         = "figB2_ecm",
  category_label = "ECM-Receptor"
)

cat("B2: focused per source group ...\n")
res_B2_focused <- run_focused_bubbles(
  cc_list        = cellchat.list,
  source_groups  = SOURCE_GROUPS[c("Fibroblasts", "Epithelial", "Endothelial")],
  pathway_filter = ecm_active,
  out_dir        = file.path(out_base, "ecm", "focused"),
  prefix         = "figB2",
  category_label = "ECM-Receptor"
)

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE C — Unified multi-sample bubble: Secreted, all SOURCE_GROUPS
# Shared Y-axis, 6 sample column-facets, one PDF per compartment.
# ══════════════════════════════════════════════════════════════════════════════

# Per-group pathway exclusions (add to any group as needed)
UNIFIED_EXCLUDE <- list(
  Epithelial  = character(0),
  Fibroblasts = character(0),
  Myeloid     = character(0),
  Lymphoid    = c("POSTN", "SPP1"),   # exclude matrix/integrin signals
  Endothelial = character(0)
)

cat("\n=== FIGURE C: Unified bubbles — Secreted, all compartments ===\n")

res_unified_secreted <- list()

for (grp in names(SOURCE_GROUPS)) {
  grp_slug <- gsub("[ /]", "_", grp)
  excl     <- UNIFIED_EXCLUDE[[grp]]
  cat(sprintf("  [%s] ...\n", grp))

  df_u <- build_unified_bubble_data(
    cc_list          = cellchat.list,
    source_cells     = SOURCE_GROUPS[[grp]],
    pathway_filter   = secreted_active,
    exclude_pathways = if (length(excl)) excl else NULL,
    thresh           = THRESH_FOCUSED,
    max_lr_pairs     = MAX_LR_FOCUSED
  )

  if (is.null(df_u)) {
    cat(sprintf("  [%s] no data — skip\n", grp))
    res_unified_secreted[[grp]] <- NULL
    next
  }

  cat(sprintf("  [%s] %d LR pairs, %d samples%s\n",
              grp,
              length(unique(df_u$interaction_name)),
              length(unique(df_u$sample)),
              if (length(excl)) paste0(" (excl. ", paste(excl, collapse=", "), ")") else ""))

  sub <- paste0("thresh<", THRESH_FOCUSED, " · top ", MAX_LR_FOCUSED, " global LR pairs",
                if (length(excl)) paste0(" · excl. ", paste(excl, collapse=", ")) else "")

  fig_u <- plot_unified_bubble(
    df           = df_u,
    sample_order = sample_names,
    title        = paste0(grp, " -> All targets | Secreted Signaling"),
    subtitle     = sub
  )

  if (SAVE_PDF && !is.null(fig_u)) {
    out_dir <- file.path(out_base, "secreted", "focused", grp)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_path <- file.path(out_dir, paste0("figC_", grp_slug, "_unified.pdf"))
    ggsave(out_path, fig_u, width = 11, height = 8.5,
           device = cairo_pdf, bg = "white")
    cat(sprintf("    Saved: %s\n", basename(out_path)))
  }

  res_unified_secreted[[grp]] <- fig_u
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE D — Unified multi-sample bubble: ECM-Receptor, structural compartments
# ══════════════════════════════════════════════════════════════════════════════

ECM_UNIFIED_GROUPS <- c("Fibroblasts", "Epithelial", "Endothelial")

cat("\n=== FIGURE D: Unified bubbles — ECM-Receptor, structural compartments ===\n")

res_unified_ecm <- list()

for (grp in ECM_UNIFIED_GROUPS) {
  grp_slug <- gsub("[ /]", "_", grp)
  cat(sprintf("  [%s] ...\n", grp))

  df_u <- build_unified_bubble_data(
    cc_list        = cellchat.list,
    source_cells   = SOURCE_GROUPS[[grp]],
    pathway_filter = ecm_active,
    thresh         = THRESH_FOCUSED,
    max_lr_pairs   = MAX_LR_FOCUSED
  )

  if (is.null(df_u)) {
    cat(sprintf("  [%s] no data — skip\n", grp))
    res_unified_ecm[[grp]] <- NULL
    next
  }

  cat(sprintf("  [%s] %d LR pairs, %d samples\n",
              grp,
              length(unique(df_u$interaction_name)),
              length(unique(df_u$sample))))

  fig_u <- plot_unified_bubble(
    df           = df_u,
    sample_order = sample_names,
    title        = paste0(grp, " -> All targets | ECM-Receptor"),
    subtitle     = paste0("thresh<", THRESH_FOCUSED,
                          " · top ", MAX_LR_FOCUSED, " global LR pairs")
  )

  if (SAVE_PDF && !is.null(fig_u)) {
    out_dir <- file.path(out_base, "ecm", "focused", grp)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_path <- file.path(out_dir, paste0("figD_", grp_slug, "_unified.pdf"))
    ggsave(out_path, fig_u, width = 11, height = 8.5,
           device = cairo_pdf, bg = "white")
    cat(sprintf("    Saved: %s\n", basename(out_path)))
  }

  res_unified_ecm[[grp]] <- fig_u
}

# ══════════════════════════════════════════════════════════════════════════════
# COLLECT ALL PLOTS INTO ONE NAMED LIST
# ══════════════════════════════════════════════════════════════════════════════

cellchat_plots <- list(

  ranknet = list(
    secreted = fig_A1,
    ecm      = fig_B1
  ),

  overview = list(
    secreted = if (!is.null(res_A2_overview)) c(
      lapply(res_A2_overview$items, function(it) it$plot),
      list(.panel = res_A2_overview$panel)
    ) else NULL,
    ecm = if (!is.null(res_B2_overview)) c(
      lapply(res_B2_overview$items, function(it) it$plot),
      list(.panel = res_B2_overview$panel)
    ) else NULL
  ),

  focused = list(
    secreted = lapply(res_A2_focused, function(grp_res) {
      if (is.null(grp_res)) return(NULL)
      c(lapply(grp_res$items, function(it) it$plot),
        list(.panel = grp_res$panel))
    }),
    ecm = lapply(res_B2_focused, function(grp_res) {
      if (is.null(grp_res)) return(NULL)
      c(lapply(grp_res$items, function(it) it$plot),
        list(.panel = grp_res$panel))
    })
  ),

  unified = list(
    secreted = res_unified_secreted,  # named by group: Epithelial/Fibroblasts/Myeloid/Lymphoid/Endothelial
    ecm      = res_unified_ecm        # named by group: Fibroblasts/Epithelial/Endothelial
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# QUICK-VIEW HELPER FUNCTIONS  (call these interactively in RStudio)
# ══════════════════════════════════════════════════════════════════════════════

show_ranknet <- function(category = "secreted") {
  # category: "secreted" or "ecm"
  print(cellchat_plots$ranknet[[category]])
}

show_overview <- function(category = "secreted", sample = "C1") {
  # category: "secreted" or "ecm"
  # sample  : "C1" "C2" "C3" "C4" "L1" "L2" or ".panel" for combined
  print(cellchat_plots$overview[[category]][[sample]])
}

show_focused <- function(category = "secreted", group = "Fibroblasts", sample = "C2") {
  # category: "secreted" or "ecm"
  # group   : "Epithelial" "Fibroblasts" "Myeloid" "Lymphoid" "Endothelial"
  # sample  : "C1" .. "L2" or ".panel"
  print(cellchat_plots$focused[[category]][[group]][[sample]])
}

# ══════════════════════════════════════════════════════════════════════════════
# USAGE GUIDE
# ══════════════════════════════════════════════════════════════════════════════

cat("\n")
cat("== All plots stored in cellchat_plots ==\n")
cat("\n")
cat("  RANK-NET BARS\n")
cat("    show_ranknet('secreted')               # Figure A1\n")
cat("    show_ranknet('ecm')                    # Figure B1\n")
cat("\n")
cat("  OVERVIEW BUBBLES  (all senders, thresh=", THRESH_OVERVIEW, ")\n")
cat("    show_overview('secreted', 'C2')        # secreted, sample C2\n")
cat("    show_overview('ecm', 'L1')             # ECM, sample L1\n")
cat("    show_overview('secreted', '.panel')    # combined 6-sample panel\n")
cat("\n")
cat("  FOCUSED BUBBLES  (per source group, thresh=", THRESH_FOCUSED, ")\n")
cat("    show_focused('secreted', 'Fibroblasts', 'C2')\n")
cat("    show_focused('ecm',      'Epithelial',  'L2')\n")
cat("    show_focused('secreted', 'Myeloid',     '.panel')\n")
cat("\n")
cat("  UNIFIED BUBBLES  (shared Y-axis, 6 sample column-facets)\n")
cat("    # Fig C — Secreted, one per compartment:\n")
cat("    print(cellchat_plots$unified$secreted$Lymphoid)    # Lymphoid (excl. POSTN/SPP1)\n")
cat("    print(cellchat_plots$unified$secreted$Epithelial)\n")
cat("    print(cellchat_plots$unified$secreted$Fibroblasts)\n")
cat("    print(cellchat_plots$unified$secreted$Myeloid)\n")
cat("    print(cellchat_plots$unified$secreted$Endothelial)\n")
cat("    # Fig D — ECM-Receptor, structural compartments:\n")
cat("    print(cellchat_plots$unified$ecm$Fibroblasts)\n")
cat("    print(cellchat_plots$unified$ecm$Epithelial)\n")
cat("    print(cellchat_plots$unified$ecm$Endothelial)\n")
cat("\n")
cat("  DIRECT ACCESS\n")
cat("    p <- cellchat_plots$overview$secreted$C2\n")
cat("    p + ggtitle('My custom title') + theme_bw()\n")
cat("\n")
cat("  AVAILABLE SAMPLES  :", paste(sample_names, collapse = " "), "\n")
cat("  AVAILABLE GROUPS   :", paste(names(SOURCE_GROUPS), collapse = " "), "\n")
if (!SAVE_PDF) cat("\n  NOTE: SAVE_PDF = FALSE — no files were written\n")
cat("\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "15_cellchat_spatial_publication_figures.sessionInfo.txt"))
})
