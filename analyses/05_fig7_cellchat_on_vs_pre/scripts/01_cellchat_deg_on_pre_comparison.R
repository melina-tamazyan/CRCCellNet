#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_on_pre_comparison.R
#
# Compares CellChat communication networks under two conditions
# defined by bulk RNA-seq DEGs (on-treatment vs pre-treatment):
#
#   cellchat.pre  — CellChatDB restricted to interactions where
#                   at least one gene partner is in pre_genes
#                   (logFC < 0, pvalue < 0.05 in on-vs-pre)
#
#   cellchat.on   — CellChatDB restricted to interactions where
#                   at least one gene partner is in on_genes
#                   (logFC > 0, pvalue < 0.05 in on-vs-pre)
#
# Both objects use the same Seurat data (wang_subtypes_umap.rds,
# grouped by celltype, 25% proportional subsample per cell type
# for tractability).  After running the standard CellChat pipeline
# on each, the two objects are merged for differential analysis.
#
# Outputs:
#   results/figures/cellchat_deg_on_pre/
#     circle_pre_count.pdf, circle_on_count.pdf
#     circle_pre_weight.pdf, circle_on_weight.pdf
#     diff_count.pdf, diff_weight.pdf
#     bubble_comparison.pdf
#   data/rds/cellchat_deg_on_pre_merged.rds
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(readxl)
  library(ggplot2)
  library(patchwork)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
raw_dir  <- file.path(crc_base, "papers", "raw")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_on_pre")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
SUBSAMPLE_FRAC <- 0.25   # fraction of cells per cell type to retain
PVAL_THRESH    <- 0.05   # DEG significance threshold
MIN_CELLS      <- 10     # filterCommunication: min cells per group
set.seed(42)

# ── Helper: expand CellChatDB complex names to subunit gene names ──────────────
expand_complex <- function(name, complex_df) {
  out <- character(0)
  for (nm in name) {
    if (!is.na(nm) && nm != "" && nm %in% rownames(complex_df)) {
      subs <- as.character(complex_df[nm, ])
      out  <- c(out, subs[!is.na(subs) & subs != ""])
    } else if (!is.na(nm) && nm != "") {
      out <- c(out, nm)
    }
  }
  out
}

# ── Helper: subset CellChatDB to interactions involving a gene set ─────────────
# Uses CellChat's own subsetDB() after identifying qualifying interaction names.
# Checks ligand, receptor, and any complex subunits.
subset_db_by_genes <- function(db, gene_vec, label = "") {
  idf        <- db$interaction
  complex_df <- db$complex

  gene_set <- unique(as.character(gene_vec))

  in_set <- vapply(seq_len(nrow(idf)), function(i) {
    genes <- expand_complex(c(idf$ligand[i], idf$receptor[i]), complex_df)
    # also check agonist / antagonist / co-receptor columns if present
    for (col in c("agonist", "antagonist", "co_A_receptor", "co_inhibitory")) {
      if (col %in% colnames(idf)) {
        val <- idf[[col]][i]
        if (!is.na(val) && val != "")
          genes <- c(genes, expand_complex(val, complex_df))
      }
    }
    any(genes %in% gene_set)
  }, logical(1))

  n_keep <- sum(in_set)
  cat(sprintf("  [%s] %d / %d interactions retained for %d DEGs\n",
              label, n_keep, nrow(idf), length(gene_set)))
  if (n_keep == 0)
    stop(sprintf("No CellChat interactions matched the %s gene set. Check gene symbol format.", label))

  keep_names <- idf$interaction_name[in_set]
  subsetDB(db, search = keep_names, key = "interaction_name")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — Load and split bulk DEGs
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 1: Load DEGs ────────────────────────────────────────────────\n")

# Columns in Table_S3: symbol | logFC | pvalue | -log10(pvalue) | Significance
deg <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S3_DEG_on_vs_pre.xlsx"),
  sheet = "all_genes"
))
cat(sprintf("  DEG table: %d genes loaded\n", nrow(deg)))

# Adjust PVAL_THRESH here if you want stricter/looser filtering
on_genes  <- as.character(deg$symbol[deg$logFC >  0 & deg$pvalue < PVAL_THRESH])
pre_genes <- as.character(deg$symbol[deg$logFC <  0 & deg$pvalue < PVAL_THRESH])

cat(sprintf("  on_genes  (logFC > 0, p < %.2f): %d genes\n", PVAL_THRESH, length(on_genes)))
cat(sprintf("  pre_genes (logFC < 0, p < %.2f): %d genes\n", PVAL_THRESH, length(pre_genes)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — Load Seurat object and subsample
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 2: Load and subsample Seurat object ─────────────────────────\n")

sc_full <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  Full object: %d cells, grouped by 'celltype'\n", ncol(sc_full)))
DefaultAssay(sc_full) <- "RNA"

# Proportional 25% subsample per cell type (mirrors prior CellChat usage)
cell_types <- unique(sc_full$celltype)
keep_cells <- unlist(lapply(cell_types, function(ct) {
  idx <- which(sc_full$celltype == ct)
  sample(idx, size = round(length(idx) * SUBSAMPLE_FRAC), replace = FALSE)
}))
sc <- sc_full[, keep_cells]
rm(sc_full); gc()

cat(sprintf("  Subsampled object: %d cells (%.0f%% per cell type)\n",
            ncol(sc), SUBSAMPLE_FRAC * 100))
print(table(sc$celltype))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — Create CellChat objects (same data, grouped by celltype)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 3: Create CellChat objects ──────────────────────────────────\n")

# Both objects are created from identical data; only the DB differs
cellchat.pre <- createCellChat(
  object   = sc,
  meta     = sc@meta.data,
  group.by = "celltype"
)

cellchat.on <- createCellChat(
  object   = sc,
  meta     = sc@meta.data,
  group.by = "celltype"
)

cat("  CellChat objects created.\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — Database filtering
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 4: Filter CellChatDB by DEG gene sets ───────────────────────\n")

CellChatDB <- CellChatDB.human

# DB for pre condition: keep interactions involving pre-treatment genes
# DB for on  condition: keep interactions involving on-treatment genes
db.pre <- subset_db_by_genes(CellChatDB, pre_genes, label = "pre")
db.on  <- subset_db_by_genes(CellChatDB, on_genes,  label = "on")

cellchat.pre@DB <- db.pre
cellchat.on@DB  <- db.on

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — Run standard CellChat pipeline on each object
# ══════════════════════════════════════════════════════════════════════════════
run_cellchat_pipeline <- function(cc, label) {
  cat(sprintf("\n── Pipeline: %s ─────────────────────────────────────────────────\n", label))

  cc <- subsetData(cc)
  cat("  subsetData done\n")

  cc <- identifyOverExpressedGenes(cc)
  cat("  identifyOverExpressedGenes done\n")

  cc <- identifyOverExpressedInteractions(cc)
  cat("  identifyOverExpressedInteractions done\n")

  # type = "triMean": robust to outliers; change to "truncatedMean" with trim
  # if you prefer a trimmed mean.
  cc <- computeCommunProb(cc, type = "triMean")
  cat("  computeCommunProb done\n")

  # min.cells: interactions with fewer cells in source or target are dropped.
  # Increase (e.g. 20) for stricter filtering; decrease (e.g. 5) to keep more.
  cc <- filterCommunication(cc, min.cells = MIN_CELLS)
  cat("  filterCommunication done\n")

  cc <- computeCommunProbPathway(cc)
  cat("  computeCommunProbPathway done\n")

  cc <- aggregateNet(cc)
  cat("  aggregateNet done\n")

  cc
}

cellchat.pre <- run_cellchat_pipeline(cellchat.pre, "PRE")
cellchat.on  <- run_cellchat_pipeline(cellchat.on,  "ON")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — Merge for differential analysis
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 6: Merge CellChat objects ───────────────────────────────────\n")

# Object list: pre = condition 1, on = condition 2
cellchat.merged <- mergeCellChat(
  list(cellchat.pre, cellchat.on),
  add.names = c("Pre-treatment", "On-treatment"),
  cell.prefix = TRUE
)
cat("  Merged object created.\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7 — Visualizations
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 7: Generating figures ───────────────────────────────────────\n")

# ── 7a. Individual circle plots (count and weight) for each condition ──────
group_size.pre <- as.numeric(table(cellchat.pre@idents))
group_size.on  <- as.numeric(table(cellchat.on@idents))

for (metric in c("count", "weight")) {
  net_pre <- if (metric == "count") cellchat.pre@net$count else cellchat.pre@net$weight
  net_on  <- if (metric == "count") cellchat.on@net$count  else cellchat.on@net$weight

  pdf(file.path(out_dir, sprintf("circle_pre_%s.pdf", metric)), width = 8, height = 7)
  netVisual_circle(net_pre, vertex.weight = group_size.pre, weight.scale = TRUE,
                   label.edge = FALSE,
                   title.name = sprintf("Pre-treatment: number of %ss", metric))
  dev.off()

  pdf(file.path(out_dir, sprintf("circle_on_%s.pdf", metric)), width = 8, height = 7)
  netVisual_circle(net_on, vertex.weight = group_size.on, weight.scale = TRUE,
                   label.edge = FALSE,
                   title.name = sprintf("On-treatment: number of %ss", metric))
  dev.off()

  cat(sprintf("  circle_%s figures saved.\n", metric))
}

# ── 7b. Differential interaction: count ───────────────────────────────────
# Positive values (red) = more interactions in On-treatment relative to Pre.
# Negative values (blue) = fewer interactions in On-treatment.
pdf(file.path(out_dir, "diff_count.pdf"), width = 8, height = 7)
netVisual_diffInteraction(
  cellchat.merged,
  weight.scale  = TRUE,
  measure       = "count",
  title.name    = "Differential interaction count  (On - Pre)"
)
dev.off()
cat("  diff_count.pdf saved.\n")

# ── 7c. Differential interaction: weight ──────────────────────────────────
pdf(file.path(out_dir, "diff_weight.pdf"), width = 8, height = 7)
netVisual_diffInteraction(
  cellchat.merged,
  weight.scale  = TRUE,
  measure       = "weight",
  title.name    = "Differential interaction weight  (On - Pre)"
)
dev.off()
cat("  diff_weight.pdf saved.\n")

# ── 7d. Bubble plot: comparative L-R pairs across conditions ───────────────
# sources.use / targets.use: adjust cell type names from the list below.
# Available cell types (index : name):
#   1 : B cells
#   2 : Endothelial
#   3 : Fibroblasts
#   4 : Mast cells
#   5 : Myeloid cells
#   6 : T & NK cells
#   7 : Tumor / Epithelial
#
# Change the vectors below to focus on interactions of interest.
SOURCE_CELLS <- c("Fibroblasts", "Myeloid cells", "Tumor / Epithelial")
TARGET_CELLS <- c("T & NK cells", "B cells", "Tumor / Epithelial")

pdf(file.path(out_dir, "bubble_comparison.pdf"), width = 14, height = 8)
tryCatch(
  netVisual_bubble(
    cellchat.merged,
    sources.use    = SOURCE_CELLS,
    targets.use    = TARGET_CELLS,
    comparison     = c(1, 2),
    angle.x        = 45,
    remove.isolate = FALSE
  ),
  error = function(e) {
    message("  netVisual_bubble error: ", conditionMessage(e))
    message("  Try narrowing SOURCE_CELLS / TARGET_CELLS or use numeric indices.")
  }
)
dev.off()
cat("  bubble_comparison.pdf saved.\n")

# ── 7e. Summary bar: total interactions per condition ──────────────────────
total_pre <- sum(cellchat.pre@net$count,  na.rm = TRUE)
total_on  <- sum(cellchat.on@net$count,   na.rm = TRUE)
bar_df    <- data.frame(
  Condition    = c("Pre-treatment", "On-treatment"),
  Interactions = c(total_pre, total_on)
)
p_bar <- ggplot(bar_df, aes(x = Condition, y = Interactions, fill = Condition)) +
  geom_col(width = 0.5) +
  scale_fill_manual(values = c("Pre-treatment" = "#2166AC", "On-treatment" = "#B2182B")) +
  labs(title = "Total CellChat interactions by condition",
       subtitle = sprintf("DEG-filtered DB  |  pre n=%d, on n=%d", total_pre, total_on),
       y = "Interaction count", x = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "total_interactions_barplot.pdf"), p_bar, width = 4, height = 4)
ggsave(file.path(out_dir, "total_interactions_barplot.png"), p_bar, width = 4, height = 4, dpi = 200)
cat("  total_interactions_barplot saved.\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 8 — Save RDS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 8: Saving RDS files ─────────────────────────────────────────\n")

rds_merged <- file.path(rds_dir, "cellchat_deg_on_pre_merged.rds")
saveRDS(cellchat.merged, rds_merged)
cat(sprintf("  Merged object saved: %s\n", rds_merged))

# Also save individual objects for re-use
rds_pre <- file.path(rds_dir, "cellchat_deg_pre.rds")
rds_on  <- file.path(rds_dir, "cellchat_deg_on.rds")
saveRDS(cellchat.pre, rds_pre)
saveRDS(cellchat.on,  rds_on)
cat(sprintf("  Individual objects saved:\n    %s\n    %s\n", rds_pre, rds_on))

cat("\n── Done ─────────────────────────────────────────────────────────────────\n")
cat("Outputs in:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_cellchat_deg_on_pre_comparison.sessionInfo.txt"))
})
