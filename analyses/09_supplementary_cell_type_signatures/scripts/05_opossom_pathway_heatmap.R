#!/usr/bin/env Rscript
# opossom_pathway_heatmap.R
#
# Heatmap: oposSOM Tirosh/Bagaev/Cybersort pathway scores
#          rows    = ~54 pathways (Fibroblasts, T/NK, Macrophages)
#          columns = 54 Wang CRC subtypes (ORDERED_DISPLAY)
#          values  = row-z-scored mean AddModuleScore per subtype
#
# Gene sets: opossom.genesets$hsapiens (Ensembl IDs)
# Symbol mapping: env$gene.info$names from the SOM RData
# Output: results/figures/opossom_pathways/opossom_pathway_heatmap.{png,pdf}

suppressPackageStartupMessages({
  library(Seurat)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results", "figures", "opossom_pathways")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load Ensembl → symbol mapping from SOM object ──────────────────────────
cat("Loading symbol mapping from SOM...\n")
som_path <- file.path(crc_base, "results", "SOM",
                      "wang_som_10_24_pre - Results", "rds",
                      "wang_som_10_24_pre.RData")
load(som_path)
id2sym <- env$gene.info$names   # named: names=EnsemblID, values=symbol
cat(sprintf("  %d Ensembl -> symbol mappings\n", length(id2sym)))
rm(env); gc()

# ── 2. Load oposSOM gene sets ─────────────────────────────────────────────────
cat("Loading oposSOM gene sets...\n")
load(file.path(Sys.getenv("CRC_ROOT", "."), "data/external/opossom.genesets.RData"))
gs_hs <- opossom.genesets$hsapiens
rm(opossom.genesets); gc()
cat(sprintf("  %d human gene sets available\n", length(gs_hs)))

# ── 3. Define pathway panels ───────────────────────────────────────────────────
FIBROBLAST_PATHWAYS <- c(
  "Bagaev_Cancer_associated_fibroblasts",
  "Tirosh Fibroblasts_CAF1",
  "Tirosh Fibroblasts_CAF2",
  "Tirosh Fibroblasts_CAF3",
  "Tirosh Fibroblasts_CAF4",
  "Tirosh Fibroblasts_CAF5",
  "Tirosh Fibroblasts_CAF6",
  "Tirosh Fibroblasts_CAF7",
  "Tirosh Fibroblasts_CAF8",
  "Tirosh Fibroblasts_CAF9",
  "Tirosh Fibroblasts_CAF10",
  "Tirosh Fibroblasts_Complement",
  "Tirosh Fibroblasts_Stress",
  "Tirosh Fibroblasts_Hypoxia",
  "Tirosh Fibroblasts_Cell-cycle",
  "Tirosh Fibroblasts_Interferon",
  "Tirosh Fibroblasts_Myofibroblasts",
  "Tirosh Fibroblasts_PI16+",
  "Tirosh Fibroblasts_Metal-response",
  "Tirosh Fibroblasts_MHC-II/Cytokine",
  "Tirosh Fibroblasts_MHC-II",
  "Tirosh Fibroblasts_Lipid-metabolism",
  "Tirosh Fibroblasts_Pericyte-like"
)

TNK_PATHWAYS <- c(
  "Cybersort_Neutrophils",
  "Cybersort_NK cells active",
  "Cybersort_NK cells resting",
  "Cybersort_T-cells CD4 memory active",
  "Cybersort_T-cells CD4 memory resting",
  "Cybersort_T-cells CD4 naive",
  "Cybersort_T-cells CD8",
  "Cybersort_T-cells follicular helper",
  "Cybersort_T-cells gamma delta",
  "Cybersort_T-cells regulatory",
  "Tirosh CD4-Tcells_T_reg",
  "Tirosh CD4-Tcells_Naive1",
  "Tirosh CD4-Tcells_Naive2",
  "Tirosh CD4-Tcells_Cell_cycle",
  "Tirosh CD4-Tcells_Cytotoxic",
  "Tirosh CD4-Tcells_Dysfunction",
  "Tirosh CD4-Tcells_Interferon",
  "Tirosh CD4-Tcells_Glycolysis/MYC",
  "Tirosh CD4-Tcells_Stress/HSP",
  "Tirosh CD8-Tcells_Cytotoxic",
  "Tirosh CD8-Tcells_Cell_cycle",
  "Tirosh CD8-Tcells_Memory/Naive1",
  "Tirosh CD8-Tcells_Naive2",
  "Tirosh CD8-Tcells_Naive3",
  "Tirosh CD8-Tcells_Interferon",
  "Tirosh CD8-Tcells_Glycolysis/MYC",
  "Tirosh CD8-Tcells_Chromatin",
  "Tirosh CD8-Tcells_Dysfunction"
)

MAC_PATHWAYS <- c(
  "Cybersort_Macrophages M0",
  "Cybersort_Macrophages M1",
  "Cybersort_Macrophages M2",
  "Tirosh Macrophages_Lipid-associated",
  "Tirosh Macrophages_Monocyte/Secreted",
  "Tirosh Macrophages_Interferon",
  "Tirosh Macrophages_MES/Glycolysis",
  "Tirosh Macrophages_MAC1",
  "Tirosh Macrophages_MAC2",
  "Tirosh Macrophages_MAC3",
  "Tirosh Macrophages_Proteasomal-degradation",
  "Tirosh Macrophages_Stress/HSP",
  "Tirosh Macrophages_MYC/Mitochondria"
)

ALL_PATHWAYS <- c(FIBROBLAST_PATHWAYS, TNK_PATHWAYS, MAC_PATHWAYS)

ensembl_to_symbols <- function(ensembl_ids, id2sym) {
  syms <- id2sym[ensembl_ids]
  syms <- syms[!is.na(syms) & syms != ""]
  unique(as.character(syms))
}

# ── 4. Load Wang CRC object ────────────────────────────────────────────────────
cat("Loading Wang CRC...\n")
sc <- readRDS(file.path(crc_base, "data", "rds", "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))
DefaultAssay(sc) <- "RNA"
all_genes <- rownames(sc)

# ── 5. Score each pathway ──────────────────────────────────────────────────────
cat("Scoring", length(ALL_PATHWAYS), "pathways...\n")
score_cols <- character(0)

for (pw in ALL_PATHWAYS) {
  if (!pw %in% names(gs_hs)) {
    cat(sprintf("  SKIP (not found): %s\n", pw))
    next
  }
  gene_ids  <- gs_hs[[pw]]$genes
  gene_syms <- ensembl_to_symbols(gene_ids, id2sym)
  gene_syms <- intersect(gene_syms, all_genes)
  if (length(gene_syms) < 5) {
    cat(sprintf("  SKIP (<5 genes): %-52s [%d found]\n", pw, length(gene_syms)))
    next
  }
  col_safe <- paste0("pw_", gsub("[^A-Za-z0-9]", "_", pw))
  sc <- AddModuleScore(sc, features = list(gene_syms), name = col_safe,
                       nbin = 24, ctrl = 100, verbose = FALSE)
  col_name <- paste0(col_safe, "1")
  score_cols <- c(score_cols, setNames(col_name, pw))
  cat(sprintf("  OK  %-52s  %d genes\n", pw, length(gene_syms)))
}
cat(sprintf("Scored: %d / %d pathways\n", length(score_cols), length(ALL_PATHWAYS)))

# ── 6. Subtype display labels ──────────────────────────────────────────────────
display_vals <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
unmapped <- is.na(display_vals)
display_vals[unmapped] <- as.character(sc$subtype_final)[unmapped]
sc$subtype_display <- factor(display_vals, levels = ORDERED_DISPLAY)

# ── 7. Mean score per subtype ──────────────────────────────────────────────────
cat("Aggregating per subtype...\n")
subtypes <- levels(sc$subtype_display)
subtypes <- subtypes[subtypes %in% sc$subtype_display]

score_mat <- sapply(subtypes, function(st) {
  cells <- sc$subtype_display == st
  colMeans(sc@meta.data[cells, score_cols, drop = FALSE], na.rm = TRUE)
})
rownames(score_mat) <- names(score_cols)

z_mat <- t(scale(t(score_mat)))
z_mat[is.nan(z_mat)] <- 0

# ── 8. Row annotation: compartment ────────────────────────────────────────────
scored_pws  <- names(score_cols)
compartment <- ifelse(scored_pws %in% FIBROBLAST_PATHWAYS, "Fibroblasts",
               ifelse(scored_pws %in% TNK_PATHWAYS,        "T / NK cells",
                                                            "Macrophages"))

COMP_COLS <- c(
  "Fibroblasts"  = "#4DAC26",
  "T / NK cells" = "#2166AC",
  "Macrophages"  = "#D6604D"
)

row_ann <- rowAnnotation(
  "Compartment" = compartment,
  col = list("Compartment" = COMP_COLS),
  show_annotation_name = FALSE,
  width = unit(5, "mm"),
  annotation_legend_param = list(title_gp = gpar(fontsize = 9),
                                 labels_gp = gpar(fontsize = 8))
)

# ── 9. Column annotation: cell type ───────────────────────────────────────────
celltype_map <- setNames(as.character(sc$celltype), as.character(sc$subtype_display))
col_ct <- celltype_map[subtypes]

col_ann <- HeatmapAnnotation(
  "Cell type" = col_ct,
  col = list("Cell type" = CELLTYPE_PALETTE),
  annotation_name_gp = gpar(fontsize = 8),
  show_legend = TRUE,
  height = unit(5, "mm"),
  annotation_legend_param = list(title_gp  = gpar(fontsize = 9),
                                 labels_gp = gpar(fontsize = 8),
                                 ncol = 2)
)

# ── 10. Row split by compartment ──────────────────────────────────────────────
row_split <- factor(compartment,
                    levels = c("Fibroblasts", "T / NK cells", "Macrophages"))

# ── 11. Color scale ────────────────────────────────────────────────────────────
RDBU    <- rev(brewer.pal(11, "RdBu"))
col_fun <- colorRamp2(c(-2, 0, 2), c(RDBU[1], "white", RDBU[11]))

# ── 12. Draw heatmap ──────────────────────────────────────────────────────────
cat("Drawing heatmap...\n")

ht <- Heatmap(
  z_mat,
  name                 = "Z-score",
  col                  = col_fun,
  cluster_rows         = TRUE,
  cluster_columns      = FALSE,
  cluster_row_slices   = FALSE,
  row_split            = row_split,
  row_gap              = unit(3, "mm"),
  column_names_rot     = 45,
  column_names_gp      = gpar(fontsize = 9),
  row_names_gp         = gpar(fontsize = 9),
  rect_gp              = gpar(col = "white", lwd = 0.5),
  top_annotation       = col_ann,
  left_annotation      = row_ann,
  heatmap_legend_param = list(
    title_gp      = gpar(fontsize = 9),
    labels_gp     = gpar(fontsize = 8),
    legend_height = unit(3, "cm")
  )
)

out_base <- file.path(out_dir, "opossom_pathway_heatmap")

png(paste0(out_base, ".png"), width = 7200, height = 4000, res = 200)
draw(ht, merge_legend = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right")
dev.off()

pdf(paste0(out_base, ".pdf"), width = 36, height = 20)
draw(ht, merge_legend = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right")
dev.off()

write.csv(score_mat, file.path(out_dir, "opossom_pathway_scores.csv"))
write.csv(z_mat,     file.path(out_dir, "opossom_pathway_zscores.csv"))

cat(sprintf("Done. %d pathways x %d subtypes\n", nrow(z_mat), ncol(z_mat)))
cat("Output:", out_base, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_opossom_pathway_heatmap.sessionInfo.txt"))
})
