#!/usr/bin/env Rscript
# som_wang_subtypes.R
#
# Runs oposSOM on Wang CRC data grouped by 54 fine subtypes (ORDERED_DISPLAY).
# Metacell approach: k-means within each subtype_display label (~1 per 10 cells, min 5).
# After opossom.run(), injects Tirosh/Cybersort/Bagaev gene sets and runs
# pipeline.genesetStatisticSamples() to populate env$samples.GSZ.scores.
# Aggregates per-metacell GSZ scores to per-subtype means, then builds heatmap.
#
# Output: results/figures/opossom_pathways/opossom_pathway_heatmap.{png,pdf}
#         results/tables/opossom_pathways/opossom_pathway_gszscores.csv
#         results/SOM/wang_subtypes_gsz_env.RData

suppressPackageStartupMessages({
  library(oposSOM)
  library(Seurat)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr/manuscript_figure_utils.R"))

fig_dir <- file.path(crc_base, "results/figures/opossom_pathways")
tbl_dir <- file.path(crc_base, "results/tables/opossom_pathways")
som_dir <- file.path(crc_base, "results/SOM")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load Seurat object ──────────────────────────────────────────────────────
cat("Loading Wang CRC...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
DefaultAssay(sc) <- "RNA"
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

# ── 2. Map subtype_final → short display names ────────────────────────────────
display_vals <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
unmapped     <- is.na(display_vals)
display_vals[unmapped] <- as.character(sc$subtype_final)[unmapped]
sc$subtype_display <- display_vals

# Keep only subtypes present in ORDERED_DISPLAY
labels <- sc$subtype_display
names(labels) <- colnames(sc)
labels <- labels[labels %in% ORDERED_DISPLAY]
cat(sprintf("  %d cells in %d ORDERED_DISPLAY subtypes\n",
            length(labels), length(unique(labels))))

# ── 3. Build metacells per subtype ────────────────────────────────────────────
cat("Building metacells (k-means per subtype)...\n")
subtype_sizes <- table(labels)
all_expr      <- GetAssayData(sc, layer = "data")  # 18k x 61k sparse; subset per subtype

metacell_list <- vector("list", length(subtype_sizes))
names(metacell_list) <- names(subtype_sizes)

for (x in names(subtype_sizes)) {
  mc.cells   <- names(which(labels == x))
  expr       <- as.matrix(all_expr[, mc.cells, drop = FALSE])
  n_cells    <- ncol(expr)                              # actual count after subsetting
  n_k        <- max(1L, min(ceiling(n_cells / 10L), n_cells))
  n_k        <- max(n_k, min(5L, n_cells))              # at least 5 (or all if fewer)
  cat(sprintf("  %s: %d cells -> %d metacells\n", x, n_cells, n_k))

  if (n_k >= n_cells) {
    expr_mc          <- expr
    colnames(expr_mc) <- paste0(x, "_k", seq_len(n_cells))
  } else {
    set.seed(42L)
    km               <- suppressWarnings(
                          kmeans(t(expr), centers = n_k, nstart = 3L, iter.max = 30L))
    expr_mc          <- t(km$centers)
    colnames(expr_mc) <- paste0(x, "_k", seq_len(n_k))
    rownames(expr_mc) <- rownames(expr)
  }
  metacell_list[[x]] <- expr_mc
}

metacell.data <- do.call(cbind, metacell_list)
cat(sprintf("  Metacell matrix: %d genes x %d metacells\n",
            nrow(metacell.data), ncol(metacell.data)))

# ── 4. Order metacells by ORDERED_DISPLAY ────────────────────────────────────
group_of_mc   <- sub("_k[0-9]+$", "", colnames(metacell.data))
subtype_rank  <- setNames(seq_along(ORDERED_DISPLAY), ORDERED_DISPLAY)
mc_order      <- order(subtype_rank[group_of_mc], na.last = TRUE)
metacell.data <- metacell.data[, mc_order]
group_of_mc   <- group_of_mc[mc_order]

# ── 5. Create oposSOM env ─────────────────────────────────────────────────────
cat("Setting up oposSOM env...\n")
env <- opossom.new(list(
  dataset.name          = "wang_subtypes_gsz",
  database.host         = "https://apr2022.archive.ensembl.org/",
  dim.1stLvlSom         = 60,
  standard.spot.modules = "overexpression",
  spot.coresize.modules = 2,
  spot.threshold.modules = 0.92,
  activated.modules     = list(
    "reporting"                = FALSE,
    "primary.analysis"         = TRUE,
    "sample.similarity.analysis" = FALSE,
    "geneset.analysis"         = FALSE,
    "geneset.analysis.exact"   = FALSE,
    "group.analysis"           = FALSE,
    "difference.analysis"      = FALSE
  )
))

env$indata       <- metacell.data
env$group.labels <- group_of_mc

# ── 6. Run oposSOM (trains SOM; geneset analysis disabled for speed) ──────────
cat("Running opossom.run() — this takes ~20-40 min...\n")
old_wd <- getwd()
setwd(som_dir)
env <- opossom.run(env)
setwd(old_wd)
cat("  SOM training complete.\n")

# ── 7. Define target gene sets ────────────────────────────────────────────────
FIBROBLAST_PATHWAYS <- c(
  "Bagaev_Cancer_associated_fibroblasts",
  "Tirosh Fibroblasts_CAF1", "Tirosh Fibroblasts_CAF2", "Tirosh Fibroblasts_CAF3",
  "Tirosh Fibroblasts_CAF4", "Tirosh Fibroblasts_CAF5", "Tirosh Fibroblasts_CAF6",
  "Tirosh Fibroblasts_CAF7", "Tirosh Fibroblasts_CAF8", "Tirosh Fibroblasts_CAF9",
  "Tirosh Fibroblasts_CAF10", "Tirosh Fibroblasts_Complement",
  "Tirosh Fibroblasts_Stress", "Tirosh Fibroblasts_Hypoxia",
  "Tirosh Fibroblasts_Cell-cycle", "Tirosh Fibroblasts_Interferon",
  "Tirosh Fibroblasts_Myofibroblasts", "Tirosh Fibroblasts_PI16+",
  "Tirosh Fibroblasts_Metal-response", "Tirosh Fibroblasts_MHC-II/Cytokine",
  "Tirosh Fibroblasts_MHC-II", "Tirosh Fibroblasts_Lipid-metabolism",
  "Tirosh Fibroblasts_Pericyte-like"
)

TNK_PATHWAYS <- c(
  "Cybersort_Neutrophils", "Cybersort_NK cells active", "Cybersort_NK cells resting",
  "Cybersort_T-cells CD4 memory active", "Cybersort_T-cells CD4 memory resting",
  "Cybersort_T-cells CD4 naive", "Cybersort_T-cells CD8",
  "Cybersort_T-cells follicular helper", "Cybersort_T-cells gamma delta",
  "Cybersort_T-cells regulatory",
  "Tirosh CD4-Tcells_T_reg", "Tirosh CD4-Tcells_Naive1", "Tirosh CD4-Tcells_Naive2",
  "Tirosh CD4-Tcells_Cell_cycle", "Tirosh CD4-Tcells_Cytotoxic",
  "Tirosh CD4-Tcells_Dysfunction", "Tirosh CD4-Tcells_Interferon",
  "Tirosh CD4-Tcells_Glycolysis/MYC", "Tirosh CD4-Tcells_Stress/HSP",
  "Tirosh CD8-Tcells_Cytotoxic", "Tirosh CD8-Tcells_Cell_cycle",
  "Tirosh CD8-Tcells_Memory/Naive1", "Tirosh CD8-Tcells_Naive2",
  "Tirosh CD8-Tcells_Naive3", "Tirosh CD8-Tcells_Interferon",
  "Tirosh CD8-Tcells_Glycolysis/MYC", "Tirosh CD8-Tcells_Chromatin",
  "Tirosh CD8-Tcells_Dysfunction"
)

MAC_PATHWAYS <- c(
  "Cybersort_Macrophages M0", "Cybersort_Macrophages M1", "Cybersort_Macrophages M2",
  "Tirosh Macrophages_Lipid-associated", "Tirosh Macrophages_Monocyte/Secreted",
  "Tirosh Macrophages_Interferon", "Tirosh Macrophages_MES/Glycolysis",
  "Tirosh Macrophages_MAC1", "Tirosh Macrophages_MAC2", "Tirosh Macrophages_MAC3",
  "Tirosh Macrophages_Proteasomal-degradation", "Tirosh Macrophages_Stress/HSP",
  "Tirosh Macrophages_MYC/Mitochondria"
)

ALL_PATHWAYS <- c(FIBROBLAST_PATHWAYS, TNK_PATHWAYS, MAC_PATHWAYS)

# ── 8. Inject gene sets (Ensembl IDs from opossom.genesets$hsapiens) ──────────
cat("Loading opossom.genesets...\n")
load(file.path(Sys.getenv("CRC_ROOT", "."), "data/external/opossom.genesets.RData"))
gs_hs <- opossom.genesets$hsapiens
rm(opossom.genesets); gc()

target_gs <- list()
missing_pw <- character(0)
for (pw in ALL_PATHWAYS) {
  if (pw %in% names(gs_hs)) {
    target_gs[[pw]] <- list(Genes = gs_hs[[pw]]$genes, Type = "custom")
  } else {
    missing_pw <- c(missing_pw, pw)
    cat(sprintf("  MISSING: %s\n", pw))
  }
}
cat(sprintf("  %d / %d pathways found\n", length(target_gs), length(ALL_PATHWAYS)))

env$gs.def.list <- target_gs

# ── 9. Compute GSZ scores for target pathways ─────────────────────────────────
cat("Running pipeline.genesetStatisticSamples()...\n")
env <- pipeline.genesetStatisticSamples(env)

gsz_mc <- env$samples.GSZ.scores   # pathways × metacells
cat(sprintf("  GSZ scores: %d pathways x %d metacells\n", nrow(gsz_mc), ncol(gsz_mc)))

# Save env for future use
env_path <- file.path(som_dir, "wang_subtypes_gsz_env.RData")
save(env, file = env_path)
cat(sprintf("  Env saved to %s\n", env_path))

# ── 10. Aggregate metacell GSZ scores → per-subtype mean ─────────────────────
mc_labels <- sub("_k[0-9]+$", "", colnames(gsz_mc))
subtypes_present <- intersect(ORDERED_DISPLAY, unique(mc_labels))

gsz_sub <- sapply(subtypes_present, function(st) {
  cols <- which(mc_labels == st)
  rowMeans(gsz_mc[, cols, drop = FALSE])
})
cat(sprintf("  Aggregated: %d pathways x %d subtypes\n", nrow(gsz_sub), ncol(gsz_sub)))

write.csv(gsz_sub, file.path(tbl_dir, "opossom_pathway_gszscores.csv"))

# ── 11. Z-score rows for heatmap ──────────────────────────────────────────────
z_mat <- t(scale(t(gsz_sub)))
z_mat[is.nan(z_mat)] <- 0

# ── 12. Annotations ───────────────────────────────────────────────────────────
# Row: compartment split
scored_pws  <- rownames(z_mat)
compartment <- ifelse(scored_pws %in% FIBROBLAST_PATHWAYS, "Fibroblasts",
               ifelse(scored_pws %in% TNK_PATHWAYS,        "T / NK cells",
                                                            "Macrophages"))
row_split <- factor(compartment,
                    levels = c("Fibroblasts", "T / NK cells", "Macrophages"))

COMP_COLS <- c("Fibroblasts" = "#4DAC26", "T / NK cells" = "#2166AC",
               "Macrophages" = "#D6604D")

row_ann <- rowAnnotation(
  "Compartment" = compartment,
  col = list("Compartment" = COMP_COLS),
  show_annotation_name = FALSE,
  width = unit(5, "mm"),
  annotation_legend_param = list(title_gp  = gpar(fontsize = 9),
                                 labels_gp = gpar(fontsize = 8))
)

# Column: cell type
celltype_map <- setNames(as.character(sc$celltype),
                         as.character(sc$subtype_display))
col_ct <- celltype_map[subtypes_present]

# Recode to match CELLTYPE_PALETTE keys
col_ct[col_ct == "B & plasma cells"] <- "B & plasma cells"
col_ct[col_ct == "T & NK cells"]     <- "T & NK cells"

ct_palette_use <- CELLTYPE_PALETTE[names(CELLTYPE_PALETTE) %in% unique(col_ct)]

col_ann <- HeatmapAnnotation(
  "Cell type" = col_ct,
  col = list("Cell type" = ct_palette_use),
  annotation_name_gp = gpar(fontsize = 8),
  height = unit(5, "mm"),
  annotation_legend_param = list(title_gp  = gpar(fontsize = 9),
                                 labels_gp = gpar(fontsize = 8),
                                 ncol = 2)
)

# ── 13. Color scale ────────────────────────────────────────────────────────────
RDBU    <- rev(brewer.pal(11, "RdBu"))
col_fun <- colorRamp2(c(-2, 0, 2), c(RDBU[1], "white", RDBU[11]))

# ── 14. Draw heatmap ──────────────────────────────────────────────────────────
cat("Drawing heatmap...\n")
ht <- Heatmap(
  z_mat,
  name                  = "Z-score",
  col                   = col_fun,
  cluster_rows          = TRUE,
  cluster_columns       = FALSE,
  cluster_row_slices    = FALSE,
  row_split             = row_split,
  row_gap               = unit(3, "mm"),
  column_names_rot      = 45,
  column_names_gp       = gpar(fontsize = 9),
  row_names_gp          = gpar(fontsize = 9),
  rect_gp               = gpar(col = "white", lwd = 0.5),
  top_annotation        = col_ann,
  left_annotation       = row_ann,
  heatmap_legend_param  = list(
    title_gp      = gpar(fontsize = 9),
    labels_gp     = gpar(fontsize = 8),
    legend_height = unit(3, "cm")
  )
)

out_base <- file.path(fig_dir, "opossom_pathway_heatmap")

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

cat(sprintf("Done. %d pathways x %d subtypes\n", nrow(z_mat), ncol(z_mat)))
cat("Output:", out_base, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_som_wang_subtypes.sessionInfo.txt"))
})
