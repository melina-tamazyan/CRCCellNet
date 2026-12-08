#!/usr/bin/env Rscript
# volcano_pseudobulk_41subtypes.R
#
# Pseudobulk On-vs-Pre subtype volcano for the 41-subtype filtered object.
# Aggregates per-cell diff score to mean per (group, sample, tissue) first,
# then one-sample t-test across patients (n = patients, not cells).
# Direct adaptation of scr/volcano_pseudobulk_lm_crc.R, On-vs-Pre arm only.
#
# Output: results/figures/dotplots_41subtypes/
#   volcano_subtype_41_pseudobulk_{lm_crc,combined}.{png,pdf}
#   volcano_celltype_41_pseudobulk_{lm_crc,combined}.{png,pdf}
# Tables: results/tables/
#   volcano_subtype_41subtypes_pseudobulk_{lm_crc,combined}.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(readxl)
  library(dplyr)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S3_DEG_on_vs_pre.xlsx")
out_dir  <- file.path(crc_base, "results", "figures", "dotplots_41subtypes")
tbl_dir  <- file.path(crc_base, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

RDBU               <- brewer.pal(11, "RdBu")
ON_COL             <- RDBU[1]
PRE_COL            <- RDBU[length(RDBU)]
ONPRE_LABELS       <- c(On = "On-treatment-like", Pre = "Pre-treatment-like")
ONPRE_COLS         <- c(On = ON_COL, Pre = PRE_COL)
MIN_CELLS_PER_UNIT <- 5
MIN_UNITS          <- 3

# ── 1. DEG gene sets ──────────────────────────────────────────────────────────
cat("Loading DEG tables ...\n")
up_df <- as.data.frame(read_excel(excel_in, sheet = "upregulated"), stringsAsFactors = FALSE)
dn_df <- as.data.frame(read_excel(excel_in, sheet = "downregulated"), stringsAsFactors = FALSE)
up_df <- up_df[order(up_df$pvalue), ]; dn_df <- dn_df[order(dn_df$pvalue), ]
up_df <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]

GROUPS_ONPRE <- list(
  UP_1to20   = up_df$symbol[1:20],
  UP_21to50  = up_df$symbol[21:50],
  UP_51to100 = up_df$symbol[51:100],
  DN_1to20   = dn_df$symbol[1:20],
  DN_21to50  = dn_df$symbol[21:50],
  DN_51to100 = dn_df$symbol[51:100]
)

# ── 2. Load filtered object and score ─────────────────────────────────────────
cat("Loading wang_subtypes_umap_filtered.rds ...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))
cat("  n patients per tissue:\n")
print(tapply(sc$sample, sc$subset, function(x) length(unique(x))))

for (gname in names(GROUPS_ONPRE)) {
  genes_in <- intersect(GROUPS_ONPRE[[gname]], rownames(sc))
  tmp <- paste0("DEG_", gname, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = tmp)
  sc@meta.data[[gname]] <- sc@meta.data[[paste0(tmp, "1")]]
  sc@meta.data[[paste0(tmp, "1")]] <- NULL
}
sc$diff_onpre <- rowMeans(sc@meta.data[, c("UP_1to20", "UP_21to50", "UP_51to100")]) -
                 rowMeans(sc@meta.data[, c("DN_1to20", "DN_21to50", "DN_51to100")])

# ── 3. Rename subtypes + recode tissue ───────────────────────────────────────
md <- sc@meta.data
orig <- as.character(md$subtype_final)
md$subtype_renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
md$tissue <- dplyr::recode(md$subset,
  "Liver Metastases" = "LM", "Primary CRC" = "CRC")

# ── 4. Pseudobulk aggregation + t-test ───────────────────────────────────────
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
    x <- if (split_by_tissue) unit$mean_diff[unit$grp == g & unit$tissue == t] else unit$mean_diff[unit$grp == g]
    if (length(x) < MIN_UNITS) return(NULL)
    tt <- t.test(x, mu = 0)
    data.frame(group = g, tissue = t, n_patients = length(x),
               logFC = unname(tt$estimate), t_stat = unname(tt$statistic),
               p_value = tt$p.value, stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, out)
  if (is.null(df)) return(df)
  df$p_adj <- p.adjust(df$p_value, method = "BH")
  df[order(df$p_adj), ]
}

cat("\nComputing pseudobulk stats ...\n")
sub_split    <- pseudobulk_stats(md, "diff_onpre", "subtype_renamed", TRUE)
sub_combined <- pseudobulk_stats(md, "diff_onpre", "subtype_renamed", FALSE)
ct_split     <- pseudobulk_stats(md, "diff_onpre", "cell_type",      TRUE)
ct_combined  <- pseudobulk_stats(md, "diff_onpre", "cell_type",      FALSE)

cat(sprintf("  subtype: %d (split) / %d (combined) pass patient filter\n",
            nrow(sub_split), nrow(sub_combined)))
cat(sprintf("  cell type: %d (split) / %d (combined) pass patient filter\n",
            nrow(ct_split), nrow(ct_combined)))

write.csv(sub_split,    file.path(tbl_dir, "volcano_subtype_41subtypes_pseudobulk_lm_crc.csv"), row.names = FALSE)
write.csv(sub_combined, file.path(tbl_dir, "volcano_subtype_41subtypes_pseudobulk_combined.csv"), row.names = FALSE)

# ── 5. Plot ───────────────────────────────────────────────────────────────────
make_volcano_pb <- function(df, direction_labels, col_values, title, slug,
                            facet = FALSE, w = 10, h = 8,
                            label_size = 5.5, max_overlaps = 100) {
  df$direction <- ifelse(df$logFC >= 0,
                         names(direction_labels)[1],
                         names(direction_labels)[2])
  df$neglog10p <- -log10(df$p_adj + 1e-300)
  sig_line     <- -log10(0.05)

  p <- ggplot(df, aes(x = logFC, y = neglog10p, color = direction, size = n_patients)) +
    geom_point(alpha = 0.8) +
    scale_color_manual(values = col_values, labels = direction_labels, name = NULL) +
    scale_size(name = "n patients", range = c(1.5, 5)) +
    geom_hline(yintercept = sig_line, linetype = "dashed", color = "grey50", linewidth = 0.4) +
    geom_vline(xintercept = 0,        linetype = "dashed", color = "grey50", linewidth = 0.4) +
    geom_label_repel(aes(label = group), size = label_size, max.overlaps = max_overlaps,
                     min.segment.length = 0.2, label.size = 0.15, label.padding = 0.15,
                     show.legend = FALSE) +
    labs(title    = title,
         subtitle = sprintf(
           "Pseudobulk: mean diff per patient-tissue, one-sample t-test vs 0 (BH-adj); min %d cells/unit, min %d patients/group",
           MIN_CELLS_PER_UNIT, MIN_UNITS),
         x = "logFC (pseudobulk UP composite \u2212 DN composite)",
         y = expression(-log[10](p[adj]))) +
    theme_classic(base_size = 10) +
    theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 7, color = "grey40"),
      strip.text    = element_text(face = "bold", size = 14),
      axis.text     = element_text(size = 13),
      axis.title    = element_text(size = 14),
      legend.position = "top"
    )
  if (facet) p <- p + facet_wrap(~tissue, ncol = 2)

  ggsave(file.path(out_dir, paste0(slug, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
  ggsave(file.path(out_dir, paste0(slug, ".pdf")), p, width = w, height = h, bg = "white")
  message("  Saved: ", slug, ".png/.pdf")
}

cat("Plotting ...\n")
make_volcano_pb(sub_split, ONPRE_LABELS, ONPRE_COLS,
                "On-vs-Pre (pseudobulk) by subtype (41 subtypes) \u00d7 tissue (LM | CRC)",
                "volcano_subtype_41_pseudobulk_lm_crc", facet = TRUE, w = 16, h = 10)

make_volcano_pb(sub_combined, ONPRE_LABELS, ONPRE_COLS,
                "On-vs-Pre (pseudobulk) by subtype (41 subtypes, combined)",
                "volcano_subtype_41_pseudobulk_combined", facet = FALSE, w = 10, h = 8)

make_volcano_pb(ct_split, ONPRE_LABELS, ONPRE_COLS,
                "On-vs-Pre (pseudobulk) by cell type \u00d7 tissue (LM | CRC)",
                "volcano_celltype_41_pseudobulk_lm_crc", facet = TRUE, w = 10, h = 7)

make_volcano_pb(ct_combined, ONPRE_LABELS, ONPRE_COLS,
                "On-vs-Pre (pseudobulk) by cell type (combined)",
                "volcano_celltype_41_pseudobulk_combined", facet = FALSE, w = 7, h = 6)

cat("\nDone. Figures: results/figures/dotplots_41subtypes/\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_volcano_pseudobulk_41subtypes.sessionInfo.txt"))
})
