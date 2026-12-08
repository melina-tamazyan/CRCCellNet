#!/usr/bin/env Rscript
# volcano_pseudobulk_d_modules.R
#
# Pseudobulk volcano for D modules — same structure as volcano_pseudobulk_lm_crc.R
# but the score is the D module score (instead of diff_onpre or diff_oscox).
#
# For each D module:
#   - Points   = cell subtypes (or major cell types)
#   - x-axis   = pseudobulk mean D module score (mean per patient, then mean of those)
#   - y-axis   = -log10(BH-adjusted p-value) from one-sample t-test vs 0
#   - Color    = red (score > 0, enriched) / blue (score < 0, depleted)
#   - Size     = n patients with ≥ MIN_CELLS_PER_UNIT cells in that subtype
#
# Outputs:
#   results/figures/d_modules/volcano_pseudobulk/
#     panel_subtype_combined.png   — 28-module grid, subtypes combined
#     panel_subtype_lm_crc.png     — 28-module grid, LM | CRC faceted
#     panel_celltype_combined.png  — 28-module grid, cell types combined
#     panel_celltype_lm_crc.png    — 28-module grid, cell types LM | CRC
#   results/tables/d_modules/d_module_pseudobulk_*.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(readxl)
  library(dplyr)
  library(patchwork)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base  <- Sys.getenv("CRC_ROOT", ".")
rds_dir   <- file.path(crc_base, "data", "rds")
excel_d   <- file.path(crc_base, "papers", "raw", "Table_S2_D_modules.xlsx")
fig_dir   <- file.path(crc_base, "results", "figures", "d_modules", "volcano_pseudobulk")
tbl_dir   <- file.path(crc_base, "results", "tables", "d_modules")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

RDBU               <- RColorBrewer::brewer.pal(11, "RdBu")
COL_HIGH           <- RDBU[1]             # dark red  = enriched (positive score)
COL_LOW            <- RDBU[length(RDBU)]  # dark blue = depleted (negative score)
MIN_CELLS_PER_UNIT <- 5
MIN_UNITS          <- 3

# ── 1. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

# ── 2. D module gene lists + scoring ─────────────────────────────────────────
cat("Loading D module gene lists...\n")
raw_d        <- as.data.frame(read_excel(excel_d, sheet = "Genes"), stringsAsFactors = FALSE)
module_ids   <- sub(" .*", "", colnames(raw_d))     # "D1", "D2", ...
module_labels <- setNames(colnames(raw_d), module_ids)

gene_sets <- lapply(seq_along(module_ids), function(i) {
  g <- trimws(as.character(raw_d[[i]]))
  unique(g[!is.na(g) & g != "NA" & nzchar(g)])
})
names(gene_sets) <- module_ids

cat("Scoring D modules via AddModuleScore...\n")
valid_mods <- character(0)
for (mid in module_ids) {
  genes_in <- intersect(gene_sets[[mid]], rownames(sc))
  if (length(genes_in) < 5) { warning("Skipping ", mid); next }
  tmp <- paste0("Dmod_", mid, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = tmp)
  sc@meta.data[[paste0("score_", mid)]] <- sc@meta.data[[paste0(tmp, "1")]]
  sc@meta.data[[paste0(tmp, "1")]]      <- NULL
  valid_mods <- c(valid_mods, mid)
}
cat(sprintf("  %d modules scored.\n", length(valid_mods)))

# ── 3. Metadata prep ──────────────────────────────────────────────────────────
md <- sc@meta.data
orig        <- as.character(md$subtype_final)
md$subtype_renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
md$tissue   <- dplyr::recode(md$subset,
  "Liver Metastases" = "LM", "Primary CRC" = "CRC")

# ── 4. Pseudobulk stats (reused from volcano_pseudobulk_lm_crc.R) ─────────
pseudobulk_stats <- function(md, diff_col, group_col, split_by_tissue) {
  md$grp <- as.character(md[[group_col]])
  unit <- md %>%
    group_by(grp, sample, tissue) %>%
    summarise(mean_diff = mean(.data[[diff_col]], na.rm = TRUE),
              n_cells = n(), .groups = "drop") %>%
    filter(n_cells >= MIN_CELLS_PER_UNIT, !is.na(grp))

  keys <- if (split_by_tissue) {
    unique(unit[, c("grp", "tissue")])
  } else {
    data.frame(grp = sort(unique(unit$grp)), tissue = NA)
  }

  out <- lapply(seq_len(nrow(keys)), function(i) {
    g <- keys$grp[i]; t <- keys$tissue[i]
    x <- if (split_by_tissue) {
      unit$mean_diff[unit$grp == g & unit$tissue == t]
    } else {
      unit$mean_diff[unit$grp == g]
    }
    if (length(x) < MIN_UNITS) return(NULL)
    tt <- t.test(x, mu = 0)
    data.frame(group = g, tissue = t, n_patients = length(x),
               logFC = unname(tt$estimate), t_stat = unname(tt$statistic),
               p_value = tt$p.value, stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, Filter(Negate(is.null), out))
  if (is.null(df) || nrow(df) == 0) return(df)
  df$p_adj <- p.adjust(df$p_value, method = "BH")
  df[order(df$p_adj), ]
}

# ── 5. Volcano helper (single module) ─────────────────────────────────────────
DIR_LABELS <- c(High = "Enriched", Low = "Depleted")
DIR_COLS   <- c(High = COL_HIGH, Low = COL_LOW)

make_volcano_dm <- function(df, title, facet = FALSE,
                            label_size = 3.5, max_overlaps = 50) {
  if (is.null(df) || nrow(df) == 0) return(ggplot() + theme_void())
  df$direction <- ifelse(df$logFC >= 0, "High", "Low")
  df$neglog10p <- -log10(df$p_adj + 1e-300)
  sig_line     <- -log10(0.05)

  p <- ggplot(df, aes(x = logFC, y = neglog10p,
                       color = direction, size = n_patients)) +
    geom_point(alpha = 0.8) +
    scale_color_manual(values = DIR_COLS, labels = DIR_LABELS, name = NULL,
                       guide = "none") +
    scale_size(name = "n", range = c(1, 3), guide = "none") +
    geom_hline(yintercept = sig_line, linetype = "dashed",
               color = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "grey60", linewidth = 0.3) +
    geom_label_repel(aes(label = group), size = label_size,
                     max.overlaps = max_overlaps,
                     min.segment.length = 0.2, label.size = 0.1,
                     label.padding = 0.1, show.legend = FALSE) +
    labs(title = title, x = "mean score", y = "-log10(p_adj)") +
    theme_classic(base_size = 8) +
    theme(
      plot.title  = element_text(face = "bold", hjust = 0.5, size = 8),
      axis.text   = element_text(size = 7),
      axis.title  = element_text(size = 7),
      strip.text  = element_text(face = "bold", size = 7)
    )
  if (facet) p <- p + facet_wrap(~tissue, ncol = 2)
  p
}

# ── 6. Run all modules, collect plots + tables ────────────────────────────────
cat("Computing pseudobulk stats for all D modules...\n")

all_stats_sub_combined <- list()
all_stats_sub_split    <- list()
all_stats_ct_combined  <- list()
all_stats_ct_split     <- list()

plots_sub_combined <- list()
plots_sub_split    <- list()
plots_ct_combined  <- list()
plots_ct_split     <- list()

for (mid in valid_mods) {
  score_col <- paste0("score_", mid)
  short_lbl <- module_labels[mid]   # e.g. "D1 (LIV-spot)"

  # Subtype — combined
  s_comb <- pseudobulk_stats(md, score_col, "subtype_renamed", FALSE)
  if (!is.null(s_comb) && nrow(s_comb) > 0) {
    s_comb$module <- mid
    all_stats_sub_combined[[mid]] <- s_comb
    plots_sub_combined[[mid]] <- make_volcano_dm(s_comb, short_lbl, facet = FALSE)
  }

  # Subtype — LM|CRC split
  s_split <- pseudobulk_stats(md, score_col, "subtype_renamed", TRUE)
  if (!is.null(s_split) && nrow(s_split) > 0) {
    s_split$module <- mid
    all_stats_sub_split[[mid]] <- s_split
    plots_sub_split[[mid]] <- make_volcano_dm(s_split, short_lbl, facet = TRUE)
  }

  # Cell type — combined
  c_comb <- pseudobulk_stats(md, score_col, "celltype", FALSE)
  if (!is.null(c_comb) && nrow(c_comb) > 0) {
    c_comb$module <- mid
    all_stats_ct_combined[[mid]] <- c_comb
    plots_ct_combined[[mid]] <- make_volcano_dm(c_comb, short_lbl, facet = FALSE)
  }

  # Cell type — LM|CRC split
  c_split <- pseudobulk_stats(md, score_col, "celltype", TRUE)
  if (!is.null(c_split) && nrow(c_split) > 0) {
    c_split$module <- mid
    all_stats_ct_split[[mid]] <- c_split
    plots_ct_split[[mid]] <- make_volcano_dm(c_split, short_lbl, facet = TRUE)
  }

  cat(sprintf("  %s done\n", mid))
}

# ── 7. Save tables ─────────────────────────────────────────────────────────────
write.csv(do.call(rbind, all_stats_sub_combined),
          file.path(tbl_dir, "d_module_pseudobulk_subtype_combined.csv"),  row.names = FALSE)
write.csv(do.call(rbind, all_stats_sub_split),
          file.path(tbl_dir, "d_module_pseudobulk_subtype_lm_crc.csv"),    row.names = FALSE)
write.csv(do.call(rbind, all_stats_ct_combined),
          file.path(tbl_dir, "d_module_pseudobulk_celltype_combined.csv"), row.names = FALSE)
write.csv(do.call(rbind, all_stats_ct_split),
          file.path(tbl_dir, "d_module_pseudobulk_celltype_lm_crc.csv"),   row.names = FALSE)
cat("Tables saved.\n")

# ── 8. Assemble + save panel grids ────────────────────────────────────────────
save_panel <- function(plots, path, ncol = 4, w_per = 5, h_per = 4) {
  if (length(plots) == 0) return(invisible(NULL))
  panel <- wrap_plots(plots, ncol = ncol) +
    plot_annotation(
      caption = paste0(
        "Pseudobulk one-sample t-test vs 0 (BH-adj); ",
        "min ", MIN_CELLS_PER_UNIT, " cells/unit, min ", MIN_UNITS, " patients/group\n",
        "Red = enriched (score > 0)  |  Blue = depleted (score < 0)"),
      theme = theme(plot.caption = element_text(size = 7, color = "grey40",
                                                hjust = 0.5))
    )
  nr <- ceiling(length(plots) / ncol)
  ggsave(path, panel, width = ncol * w_per, height = nr * h_per,
         dpi = 180, bg = "white", limitsize = FALSE)
  message("Saved: ", basename(path))
}

cat("Saving panel grids...\n")
save_panel(plots_sub_combined,
           file.path(fig_dir, "panel_subtype_combined.png"),
           ncol = 4, w_per = 5, h_per = 4)

save_panel(plots_sub_split,
           file.path(fig_dir, "panel_subtype_lm_crc.png"),
           ncol = 4, w_per = 8, h_per = 4)

save_panel(plots_ct_combined,
           file.path(fig_dir, "panel_celltype_combined.png"),
           ncol = 4, w_per = 4, h_per = 3.5)

save_panel(plots_ct_split,
           file.path(fig_dir, "panel_celltype_lm_crc.png"),
           ncol = 4, w_per = 7, h_per = 3.5)

cat("\nDone.\n")
cat("  Figures:", fig_dir, "\n")
cat("  Tables: ", tbl_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_volcano_pseudobulk_d_modules.sessionInfo.txt"))
})
