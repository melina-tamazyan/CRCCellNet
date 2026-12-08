#!/usr/bin/env Rscript
# ============================================================
# cellchat_deg_on_pre_subtypes.R
#
# Same DEG on-vs-pre CellChat comparison as
# cellchat_deg_on_pre_comparison.R, but grouped by subtype_final
# (54 fine-grained subtypes) instead of celltype (7 broad types).
#
# Subtypes with fewer than MIN_CELLS_SUBTYPE cells in the full
# object are excluded before subsampling to avoid empty groups.
#
# Outputs:
#   results/figures/cellchat_deg_on_pre_subtypes/
#     circle_pre_count.pdf/png, circle_on_count.pdf/png
#     diff_count.pdf, diff_weight.pdf
#     bubble_comparison.pdf/png
#     total_interactions_barplot.pdf/png
#     panel_all_results.png, panel_all_results.pdf
#   data/rds/
#     cellchat_deg_pre_subtypes.rds
#     cellchat_deg_on_subtypes.rds
#     cellchat_deg_on_pre_subtypes_merged.rds
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(readxl)
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
  library(gridExtra)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
raw_dir  <- file.path(crc_base, "papers", "raw")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_on_pre_subtypes")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
SUBSAMPLE_FRAC    <- 0.25   # fraction per subtype to retain
PVAL_THRESH       <- 0.05   # DEG significance threshold
MIN_CELLS_SUBTYPE <- 10     # exclude subtypes with fewer cells in the full object
MIN_CELLS_COMM    <- 10     # filterCommunication: min cells per group
set.seed(42)

# ── Helper: expand CellChatDB complex → subunit genes ─────────────────────────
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
subset_db_by_genes <- function(db, gene_vec, label = "") {
  idf        <- db$interaction
  complex_df <- db$complex
  gene_set   <- unique(as.character(gene_vec))

  in_set <- vapply(seq_len(nrow(idf)), function(i) {
    genes <- expand_complex(c(idf$ligand[i], idf$receptor[i]), complex_df)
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
    stop(sprintf("No CellChat interactions matched the %s gene set.", label))

  subsetDB(db, search = idf$interaction_name[in_set], key = "interaction_name")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — Load and split bulk DEGs
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 1: Load DEGs ────────────────────────────────────────────────\n")

deg <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S3_DEG_on_vs_pre.xlsx"), sheet = "all_genes"
))
on_genes  <- as.character(deg$symbol[deg$logFC >  0 & deg$pvalue < PVAL_THRESH])
pre_genes <- as.character(deg$symbol[deg$logFC <  0 & deg$pvalue < PVAL_THRESH])
cat(sprintf("  on_genes: %d  |  pre_genes: %d\n", length(on_genes), length(pre_genes)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — Load Seurat object, filter subtypes, subsample
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 2: Load Seurat object ───────────────────────────────────────\n")

sc_full <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
DefaultAssay(sc_full) <- "RNA"
cat(sprintf("  Full object: %d cells, %d subtypes\n",
            ncol(sc_full), length(unique(sc_full$subtype_final))))

# Remove subtypes with too few cells (survive 25% subsample + min.cells filter)
subtype_counts <- table(sc_full$subtype_final)
keep_subtypes  <- names(subtype_counts)[subtype_counts >= MIN_CELLS_SUBTYPE]
sc_filtered    <- sc_full[, sc_full$subtype_final %in% keep_subtypes]
rm(sc_full); gc()

cat(sprintf("  After filtering (>= %d cells): %d subtypes, %d cells\n",
            MIN_CELLS_SUBTYPE, length(keep_subtypes), ncol(sc_filtered)))
cat("  Retained subtypes:\n")
print(sort(table(sc_filtered$subtype_final), decreasing = TRUE))

# Proportional subsample per subtype
keep_cells <- unlist(lapply(keep_subtypes, function(st) {
  idx <- which(sc_filtered$subtype_final == st)
  sample(idx, size = max(1, round(length(idx) * SUBSAMPLE_FRAC)), replace = FALSE)
}))
sc <- sc_filtered[, keep_cells]
rm(sc_filtered); gc()

cat(sprintf("\n  Subsampled: %d cells (%.0f%% per subtype)\n",
            ncol(sc), SUBSAMPLE_FRAC * 100))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — Create CellChat objects grouped by subtype_final
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 3: Create CellChat objects ──────────────────────────────────\n")

cellchat.pre <- createCellChat(
  object   = sc,
  meta     = sc@meta.data,
  group.by = "subtype_final"
)

cellchat.on <- createCellChat(
  object   = sc,
  meta     = sc@meta.data,
  group.by = "subtype_final"
)
cat("  CellChat objects created.\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — Database filtering
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 4: Filter CellChatDB by DEG gene sets ───────────────────────\n")

CellChatDB <- CellChatDB.human
db.pre <- subset_db_by_genes(CellChatDB, pre_genes, label = "pre")
db.on  <- subset_db_by_genes(CellChatDB, on_genes,  label = "on")

cellchat.pre@DB <- db.pre
cellchat.on@DB  <- db.on

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — Run CellChat pipeline
# ══════════════════════════════════════════════════════════════════════════════
run_pipeline <- function(cc, label) {
  cat(sprintf("\n── Pipeline: %s ─────────────────────────────────────────────────\n", label))
  cc <- subsetData(cc);                              cat("  subsetData done\n")
  cc <- identifyOverExpressedGenes(cc);              cat("  identifyOverExpressedGenes done\n")
  cc <- identifyOverExpressedInteractions(cc);       cat("  identifyOverExpressedInteractions done\n")
  cc <- computeCommunProb(cc, type = "triMean");     cat("  computeCommunProb done\n")
  cc <- filterCommunication(cc, min.cells = MIN_CELLS_COMM); cat("  filterCommunication done\n")
  cc <- computeCommunProbPathway(cc);                cat("  computeCommunProbPathway done\n")
  cc <- aggregateNet(cc);                            cat("  aggregateNet done\n")
  cc
}

cellchat.pre <- run_pipeline(cellchat.pre, "PRE (subtypes)")
cellchat.on  <- run_pipeline(cellchat.on,  "ON  (subtypes)")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — Merge
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 6: Merge ────────────────────────────────────────────────────\n")

cellchat.merged <- mergeCellChat(
  list(cellchat.pre, cellchat.on),
  add.names  = c("Pre-treatment", "On-treatment"),
  cell.prefix = TRUE
)
cat("  Merged.\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7 — Figures
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 7: Generating figures ───────────────────────────────────────\n")

group_size.pre <- as.numeric(table(cellchat.pre@idents))
group_size.on  <- as.numeric(table(cellchat.on@idents))

render_base <- function(path, w, h, expr) {
  png(path, width = w, height = h, units = "in", res = 180, bg = "white")
  force(expr); dev.off()
  cat(sprintf("  saved: %s\n", basename(path)))
}

# Circle plots — count
render_base(file.path(out_dir, "circle_pre_count.png"), 10, 10, {
  netVisual_circle(cellchat.pre@net$count,
                   vertex.weight = group_size.pre, weight.scale = TRUE,
                   label.edge = FALSE,
                   title.name = "Pre-treatment: interaction count (subtypes)")
})

render_base(file.path(out_dir, "circle_on_count.png"), 10, 10, {
  netVisual_circle(cellchat.on@net$count,
                   vertex.weight = group_size.on, weight.scale = TRUE,
                   label.edge = FALSE,
                   title.name = "On-treatment: interaction count (subtypes)")
})

# Circle plots — weight
render_base(file.path(out_dir, "circle_pre_weight.png"), 10, 10, {
  netVisual_circle(cellchat.pre@net$weight,
                   vertex.weight = group_size.pre, weight.scale = TRUE,
                   label.edge = FALSE,
                   title.name = "Pre-treatment: interaction weight (subtypes)")
})

render_base(file.path(out_dir, "circle_on_weight.png"), 10, 10, {
  netVisual_circle(cellchat.on@net$weight,
                   vertex.weight = group_size.on, weight.scale = TRUE,
                   label.edge = FALSE,
                   title.name = "On-treatment: interaction weight (subtypes)")
})

# Differential plots
for (measure in c("count", "weight")) {
  pdf(file.path(out_dir, sprintf("diff_%s.pdf", measure)), width = 10, height = 10)
  netVisual_diffInteraction(cellchat.merged, weight.scale = TRUE, measure = measure,
                            title.name = sprintf("Differential %s (On − Pre, subtypes)", measure))
  dev.off()
  render_base(file.path(out_dir, sprintf("diff_%s.png", measure)), 10, 10, {
    netVisual_diffInteraction(cellchat.merged, weight.scale = TRUE, measure = measure,
                              title.name = sprintf("Differential %s (On − Pre, subtypes)", measure))
  })
}

# Barplot
total_pre <- sum(cellchat.pre@net$count, na.rm = TRUE)
total_on  <- sum(cellchat.on@net$count,  na.rm = TRUE)
p_bar <- ggplot(
  data.frame(Condition = c("Pre-treatment","On-treatment"),
             Interactions = c(total_pre, total_on)),
  aes(x = Condition, y = Interactions, fill = Condition)
) +
  geom_col(width = 0.55) +
  geom_text(aes(label = Interactions), vjust = -0.4, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Pre-treatment" = "#2166AC", "On-treatment" = "#B2182B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Total interactions (subtypes)", y = "Count", x = NULL) +
  theme_bw(base_size = 13) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
ggsave(file.path(out_dir, "total_interactions_barplot.png"), p_bar,
       width = 4, height = 4.5, dpi = 180)
ggsave(file.path(out_dir, "total_interactions_barplot.pdf"), p_bar, width = 4, height = 4.5)
cat("  saved: total_interactions_barplot.{png,pdf}\n")

# Bubble plot — epithelial × immune/fibroblast subtypes
# Adjust SOURCE_CELLS / TARGET_CELLS to focus on interactions of interest.
# Full subtype list is in results/tables/ or run: levels(cellchat.pre@idents)
SOURCE_CELLS <- c("Epi Stem-like KRT4+", "Epi Progenitor NETO2+",
                  "Epi Metabolic IFI44L+", "Epi Invasive IGF2+",
                  "mCAF LRRC15+", "mCAF COL4A1+", "ssCAF CXCL14+")
TARGET_CELLS <- c("Mac SPP1+", "Mac C1QC+", "Mono CD14+",
                  "T CD8+/GZMK+", "Tex CD8+/PDCD1+",
                  "Treg FOXP3+", "T CD4+/CD40LG+")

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
      axis.text.x  = element_text(size = 11, angle = 45, hjust = 1),
      axis.text.y  = element_text(size = 11),
      axis.title   = element_text(size = 11),
      legend.text  = element_text(size = 10),
      legend.title = element_text(size = 11),
      strip.text   = element_text(size = 11, face = "bold")
    ),
  error = function(e) {
    message("Bubble plot error: ", conditionMessage(e))
    ggplot() +
      annotate("text", x=0.5, y=0.5, label=paste("Bubble error:", conditionMessage(e))) +
      theme_void()
  }
)
ggsave(file.path(out_dir, "bubble_comparison.png"), p_bubble,
       width = 22, height = 8, dpi = 180, bg = "white")
ggsave(file.path(out_dir, "bubble_comparison.pdf"), p_bubble, width = 22, height = 8)
cat("  saved: bubble_comparison.{png,pdf}\n")

# ── Panel ──────────────────────────────────────────────────────────────────
cat("\nAssembling panel ...\n")

load_grob <- function(fname) {
  path <- file.path(out_dir, fname)
  if (!file.exists(path)) return(textGrob(sprintf("(missing: %s)", fname)))
  rasterGrob(readPNG(path), interpolate = TRUE)
}

desc <- list(
  A = "A. Pre-treatment: interaction count\n(number of significant L-R pairs between subtypes)",
  B = "B. On-treatment: interaction count\n(number of significant L-R pairs between subtypes)",
  C = "C. Differential count (On − Pre):\nred = gained on-treatment, blue = lost",
  D = "D. Differential weight (On − Pre):\nred = stronger on-treatment, blue = weaker",
  E = "E. Pre-treatment: interaction weight\n(mean communication probability)",
  F = "F. On-treatment: interaction weight\n(mean communication probability)",
  G = "G. Total L-R interactions per condition\n(DEG-filtered DB, subtype-level)",
  H = "H. Bubble plot: DEG-filtered L-R pairs across conditions\n(Epi subtypes + CAFs → Myeloid + T cell subtypes)"
)

make_panel <- function(fname, lbl) {
  arrangeGrob(load_grob(fname),
              textGrob(lbl, x = 0, just = "left", gp = gpar(fontsize = 7.5, col = "#333333")),
              ncol = 1, heights = c(0.91, 0.09))
}

pA <- make_panel("circle_pre_count.png",  desc$A)
pB <- make_panel("circle_on_count.png",   desc$B)
pC <- make_panel("diff_count.png",        desc$C)
pD <- make_panel("diff_weight.png",       desc$D)
pE <- make_panel("circle_pre_weight.png", desc$E)
pF <- make_panel("circle_on_weight.png",  desc$F)
pG <- make_panel("barplot_panel.png",     desc$G)

# Check if barplot_panel.png exists (use the barplot png instead)
if (!file.exists(file.path(out_dir, "barplot_panel.png"))) {
  file.copy(file.path(out_dir, "total_interactions_barplot.png"),
            file.path(out_dir, "barplot_panel.png"))
}
pG <- make_panel("total_interactions_barplot.png", desc$G)
pH <- make_panel("bubble_comparison.png", desc$H)

layout_mat <- rbind(c(1,2,3,4), c(5,6,7,9), c(8,8,8,8))

panel <- arrangeGrob(
  pA, pB, pC, pD,
  pE, pF, pG,
  pH,
  rectGrob(gp = gpar(col = NA, fill = NA)),
  layout_matrix = layout_mat,
  heights = c(1, 1, 0.7),
  top = textGrob(
    "CellChat DEG comparison: Pre vs On-treatment  [subtype resolution]",
    gp = gpar(fontface = "bold", fontsize = 14)
  )
)

ggsave(file.path(out_dir, "panel_all_results.png"), panel,
       width = 22, height = 18, dpi = 180, bg = "white")
ggsave(file.path(out_dir, "panel_all_results.pdf"), panel, width = 22, height = 18)
cat("  Panel saved: panel_all_results.{png,pdf}\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 8 — Save RDS
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Section 8: Saving RDS ───────────────────────────────────────────────\n")
saveRDS(cellchat.pre,    file.path(rds_dir, "cellchat_deg_pre_subtypes.rds"))
saveRDS(cellchat.on,     file.path(rds_dir, "cellchat_deg_on_subtypes.rds"))
saveRDS(cellchat.merged, file.path(rds_dir, "cellchat_deg_on_pre_subtypes_merged.rds"))
cat("  Saved: cellchat_deg_{pre,on}_subtypes.rds  +  merged\n")

cat(sprintf("\nTotal interactions — Pre: %d  |  On: %d\n", total_pre, total_on))
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_cellchat_deg_on_pre_subtypes.sessionInfo.txt"))
})
