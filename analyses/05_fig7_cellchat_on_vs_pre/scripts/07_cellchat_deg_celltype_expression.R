#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_celltype_expression.R
#
# For each cell type and subtype in wang_subtypes_umap.rds,
# identifies which on-vs-pre DEGs (Table_S3) are enriched or
# depleted in that group vs all others (Wilcoxon rank-sum).
#
# Combines single-cell stats with bulk DEG direction (On/Pre)
# so each row shows: which group, which DEG, SC enrichment,
# and whether the gene was up (On) or down (Pre) in bulk.
#
# Outputs (results/tables/cellchat_deg_interactions/):
#   celltype_deg_expression.csv   — 7 cell types
#   subtype_deg_expression.csv    — 48 subtypes (display names)
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(readxl)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
tbl_dir  <- file.path(crc_base, "results", "tables", "cellchat_deg_interactions")
dir.create(tbl_dir, showWarnings = FALSE, recursive = TRUE)

# ── 1. Load Seurat object ─────────────────────────────────────────────────────
cat("Loading Seurat object...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
DefaultAssay(sc) <- "RNA"
cat("  ", ncol(sc), "cells,", nrow(sc), "genes\n\n")

# ── 2. Load on-vs-pre DEGs ────────────────────────────────────────────────────
cat("Loading DEGs...\n")
deg_path <- file.path(crc_base, "papers", "raw", "Table_S3_DEG_on_vs_pre.xlsx")
deg_raw  <- read_excel(deg_path, sheet = "all_genes")
colnames(deg_raw) <- tolower(colnames(deg_raw))

deg_sig <- deg_raw[!is.na(deg_raw$pvalue) & deg_raw$pvalue < 0.05, ]
deg_sig$direction <- ifelse(deg_sig$logfc > 0, "On", "Pre")

on_genes  <- deg_sig$symbol[deg_sig$direction == "On"]
pre_genes <- deg_sig$symbol[deg_sig$direction == "Pre"]
all_deg   <- unique(deg_sig$symbol)

# Intersect with genes present in the object
all_deg <- intersect(all_deg, rownames(sc))
cat("  Total DEGs (p<0.05):", length(unique(deg_sig$symbol)),
    "| Present in object:", length(all_deg), "\n")
cat("  On-genes:", sum(on_genes %in% all_deg),
    "| Pre-genes:", sum(pre_genes %in% all_deg), "\n\n")

# Lookup vectors for bulk stats
bulk_logfc <- setNames(deg_sig$logfc,     deg_sig$symbol)
bulk_pval  <- setNames(deg_sig$pvalue,    deg_sig$symbol)
bulk_dir   <- setNames(deg_sig$direction, deg_sig$symbol)

# Helper: annotate FindAllMarkers result with bulk DEG info
annotate_bulk <- function(df) {
  df$bulk_logFC     <- bulk_logfc[df$gene]
  df$bulk_pval      <- bulk_pval[df$gene]
  df$bulk_direction <- bulk_dir[df$gene]
  df
}

# Column order for output
col_order_ct  <- c("cluster", "gene", "bulk_direction", "bulk_logFC", "bulk_pval",
                   "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2")
col_order_sub <- c("cluster", "display_name", "gene", "bulk_direction", "bulk_logFC",
                   "bulk_pval", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2")

# ── 3. Cell-type level ────────────────────────────────────────────────────────
cat("── FindAllMarkers: cell types ──\n")
Idents(sc) <- "celltype"

ct_markers <- FindAllMarkers(
  sc,
  features        = all_deg,
  test.use        = "wilcox",
  min.pct         = 0.05,
  logfc.threshold = 0,
  only.pos        = FALSE,
  verbose         = FALSE
)

ct_markers <- annotate_bulk(ct_markers)

# Canonical cluster order
ct_markers$cluster <- factor(ct_markers$cluster, levels = CELLTYPE_ORDER)
ct_markers <- ct_markers[order(ct_markers$cluster, -ct_markers$avg_log2FC), ]
ct_markers$cluster <- as.character(ct_markers$cluster)

out_ct <- ct_markers[, intersect(col_order_ct, colnames(ct_markers)), drop = FALSE]
write.csv(out_ct, file.path(tbl_dir, "celltype_deg_expression.csv"), row.names = FALSE)
cat("  saved: celltype_deg_expression.csv  (", nrow(out_ct), " rows)\n\n", sep = "")

# ── 4. Subtype level ──────────────────────────────────────────────────────────
cat("── FindAllMarkers: subtypes ──\n")
Idents(sc) <- "subtype_final"

sub_markers <- FindAllMarkers(
  sc,
  features        = all_deg,
  test.use        = "wilcox",
  min.pct         = 0.05,
  logfc.threshold = 0,
  only.pos        = FALSE,
  verbose         = FALSE
)

sub_markers <- annotate_bulk(sub_markers)

# Add display name and canonical order
sub_markers$display_name <- ifelse(
  sub_markers$cluster %in% names(SUBTYPE_RENAME),
  SUBTYPE_RENAME[sub_markers$cluster],
  sub_markers$cluster
)

# Order clusters by ORDERED_DISPLAY
display_to_full <- setNames(names(SUBTYPE_RENAME), SUBTYPE_RENAME)
full_order <- unname(display_to_full[intersect(ORDERED_DISPLAY, names(display_to_full))])
sub_markers$cluster <- factor(sub_markers$cluster,
                               levels = c(full_order, setdiff(unique(sub_markers$cluster), full_order)))
sub_markers <- sub_markers[order(sub_markers$cluster, -sub_markers$avg_log2FC), ]
sub_markers$cluster <- as.character(sub_markers$cluster)

out_sub <- sub_markers[, intersect(col_order_sub, colnames(sub_markers)), drop = FALSE]
write.csv(out_sub, file.path(tbl_dir, "subtype_deg_expression.csv"), row.names = FALSE)
cat("  saved: subtype_deg_expression.csv  (", nrow(out_sub), " rows)\n\n", sep = "")

# ── 5. Summary counts ─────────────────────────────────────────────────────────
cat("── Summary (p_val_adj < 0.05, avg_log2FC > 0) ──\n")
ct_sig  <- out_ct[!is.na(out_ct$p_val_adj) & out_ct$p_val_adj < 0.05 & out_ct$avg_log2FC > 0, ]
sub_sig <- out_sub[!is.na(out_sub$p_val_adj) & out_sub$p_val_adj < 0.05 & out_sub$avg_log2FC > 0, ]

cat("  Cell types — enriched DEG hits:", nrow(ct_sig), "\n")
print(table(ct_sig$cluster, ct_sig$bulk_direction))

cat("\n  Subtypes — enriched DEG hits:", nrow(sub_sig), "\n")
top_sub <- sort(table(sub_sig$display_name), decreasing = TRUE)
print(head(top_sub, 20))

cat("\nDone. Tables in:\n  ", tbl_dir, "\n", sep = "")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_cellchat_deg_celltype_expression.sessionInfo.txt"))
})
