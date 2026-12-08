#!/usr/bin/env Rscript
# REPRODUCIBILITY NOTE: the original run had no set.seed(); random step: RunHarmony() (uses the global RNG when no seed is set).
# The seed used is unknown, so re-running can give slightly different results than the published outputs.
# oldham_gse335831_validation.R
#
# Loads GSE335831 (Oldham et al. 2026), integrates all 4 treatment conditions,
# clusters, identifies myeloid cells, scores the 6 Fig G modules with original
# mouse gene names, and reproduces the module x condition heatmap (Fig G).
#
# Conditions: Fitc=ctrl | FcgrII=aFcRIIB | Ctla4=ipi | Combo=combo
#
# Outputs: results/figures/oldham_validation/

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(RColorBrewer)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
raw_dir  <- file.path(crc_base, "papers", "raw", "GSE335831")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

RDBU <- rev(brewer.pal(11, "RdBu"))

# ── Sample metadata ───────────────────────────────────────────────────────────
SAMPLES <- data.frame(
  prefix    = c("GSM9821781_Fitc", "GSM9821783_FcgrII",
                "GSM9821782_Ctla4", "GSM9821784_Combo"),
  condition = c("ctrl", "aFcRIIB", "ipi", "combo"),
  stringsAsFactors = FALSE
)
COND_ORDER <- c("ctrl", "aFcRIIB", "ipi", "combo")
COND_COLS  <- c(ctrl="#888888", aFcRIIB="#2166AC", ipi="#E08214", combo="#B2182B")

# ── Oldham Fig G modules — original mouse gene names ─────────────────────────
OLDHAM_MODULES_MOUSE <- list(
  "DC3 & MoDC" = c("Ccl22","Mreg","Ccr7","Fscn1","Relb","Cd40","Ccl5",
                    "Cd274","Il7r","Cd80","Cd209a"),
  "Monocytes"  = c("Sell","Ifitm6","Adgre4","Ace","Hp"),
  "M1-like"    = c("Ly6i","Arg2","Nos2","Mmp8","Ptgs2","Egln3","Clec4e"),
  "ISG"        = c("Ifit1","Ifit2","Isg15","Oas3","Rsad2","Cxcl10"),
  "MHCII"      = c("H2-Aa","H2-Ab1","H2-Eb1","H2-DMb1","Cd74","Ciita"),
  "M2-like / Trm & Prolif" = c("Trem2","Mrc1","Il10rb","C1qa","C1qb","Apoe",
                                 "Csf1r","Siglec1","Tgfbr1","Tgfbr2","Folr2",
                                 "Timp2","Nrp1","Gas6","Cbr2","Cd163","Lyve1",
                                 "Top2a","Mki67","Mcm6","Cdc20")
)

TREATMENT_LABEL <- c(
  "DC3 & MoDC"             = "combo",
  "Monocytes"              = "ctrl",
  "M1-like"                = "combo",
  "ISG"                    = "combo",
  "MHCII"                  = "combo",
  "M2-like / Trm & Prolif" = "aFcRIIB"
)

MODULE_FILL <- c(
  "DC3 & MoDC"             = "#6BAED6",
  "Monocytes"              = "#9ECAE1",
  "M1-like"                = "#FC8D59",
  "ISG"                    = "#74C476",
  "MHCII"                  = "#AE8DC1",
  "M2-like / Trm & Prolif" = "#BDBDBD"
)

# ════════════════════════════════════════════════════════════════════════════════
# PHASE 1 — Load, QC, merge
# ════════════════════════════════════════════════════════════════════════════════
merged_path <- file.path(rds_dir, "oldham_gse335831_merged.rds")

if (!file.exists(merged_path)) {
  cat("Phase 1: Loading samples ...\n")
  objs <- lapply(seq_len(nrow(SAMPLES)), function(i) {
    pfx  <- SAMPLES$prefix[i]
    cond <- SAMPLES$condition[i]
    cat(sprintf("  Loading %s (%s) ...\n", pfx, cond))

    mtx <- ReadMtx(
      mtx      = file.path(raw_dir, paste0(pfx, "_matrix.mtx.gz")),
      cells    = file.path(raw_dir, paste0(pfx, "_barcodes.tsv.gz")),
      features = file.path(raw_dir, paste0(pfx, "_features.tsv.gz"))
    )
    so <- CreateSeuratObject(counts = mtx, project = cond,
                             min.cells = 3, min.features = 200)
    so$condition <- cond
    so$sample    <- pfx

    # Mitochondrial QC (mouse mito genes start with "mt-")
    so[["pct_mito"]] <- PercentageFeatureSet(so, pattern = "^mt-")
    cat(sprintf("    %d cells before QC\n", ncol(so)))

    # Filter: remove low-quality cells
    so <- subset(so,
                 subset = nFeature_RNA > 200 &
                          nFeature_RNA < 6000 &
                          pct_mito    < 15)
    cat(sprintf("    %d cells after QC\n", ncol(so)))
    so
  })

  cat("Merging ...\n")
  merged <- merge(objs[[1]], y = objs[-1],
                  add.cell.ids = SAMPLES$condition,
                  project = "Oldham2026")
  merged$condition <- factor(merged$condition, levels = COND_ORDER)
  cat(sprintf("  Total: %d cells\n", ncol(merged)))

  saveRDS(merged, merged_path)
  cat("  Saved: oldham_gse335831_merged.rds\n")
} else {
  cat("Loading merged object ...\n")
  merged <- readRDS(merged_path)
  cat(sprintf("  %d cells | conditions: %s\n",
      ncol(merged), paste(levels(merged$condition), collapse=", ")))
}

# ════════════════════════════════════════════════════════════════════════════════
# PHASE 2 — Normalize, integrate with Harmony, cluster
# ════════════════════════════════════════════════════════════════════════════════
int_path <- file.path(rds_dir, "oldham_gse335831_integrated.rds")

if (!file.exists(int_path)) {
  cat("Phase 2: Normalizing and integrating ...\n")
  merged <- NormalizeData(merged, verbose = FALSE)
  merged <- FindVariableFeatures(merged, nfeatures = 3000, verbose = FALSE)
  merged <- ScaleData(merged, verbose = FALSE)
  merged <- RunPCA(merged, npcs = 30, verbose = FALSE)
  cat("  Running Harmony ...\n")
  merged <- RunHarmony(merged, group.by.vars = "condition",
                       reduction = "pca", reduction.save = "harmony",
                       verbose = FALSE)
  merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:20,
                          verbose = FALSE)
  merged <- FindClusters(merged, resolution = 0.5, verbose = FALSE)
  merged <- RunUMAP(merged, reduction = "harmony", dims = 1:20,
                    verbose = FALSE)
  cat(sprintf("  %d clusters found\n", length(unique(merged$seurat_clusters))))

  saveRDS(merged, int_path)
  cat("  Saved: oldham_gse335831_integrated.rds\n")
} else {
  cat("Loading integrated object ...\n")
  merged <- readRDS(int_path)
  cat(sprintf("  %d clusters | %d cells\n",
      length(unique(merged$seurat_clusters)), ncol(merged)))
}

# ── UMAP: condition + cluster ─────────────────────────────────────────────────
p_umap_cond <- DimPlot(merged, group.by = "condition",
                        cols = COND_COLS, pt.size = 0.3) +
  ggtitle("UMAP — by condition") +
  theme(plot.title = element_text(hjust=0.5, face="bold"))

p_umap_clust <- DimPlot(merged, group.by = "seurat_clusters",
                         label = TRUE, pt.size = 0.3) +
  ggtitle("UMAP — clusters") +
  theme(plot.title = element_text(hjust=0.5, face="bold"))

ggsave(file.path(out_dir, "umap_condition_cluster.png"),
       p_umap_cond + p_umap_clust,
       width = 14, height = 6, dpi = 180, bg = "white")
cat("  Saved: umap_condition_cluster.png\n")

# ════════════════════════════════════════════════════════════════════════════════
# PHASE 3 — Identify myeloid clusters
# ════════════════════════════════════════════════════════════════════════════════
mye_path <- file.path(rds_dir, "oldham_gse335831_myeloid.rds")

if (file.exists(mye_path)) {
  cat("Loading myeloid object ...\n")
  mye <- readRDS(mye_path)
  cat(sprintf("  %d myeloid cells | %d sub-clusters\n",
      ncol(mye), length(unique(mye$seurat_clusters))))
} else {
cat("Phase 3: Identifying myeloid clusters ...\n")

MYELOID_MARKERS <- c("Csf1r","Adgre1","Itgam","Cd68","S100a8")
TCELL_MARKERS   <- c("Cd3e","Cd3d","Cd8a","Cd4")
BCELL_MARKERS   <- c("Cd19","Ms4a1")
NK_MARKERS      <- c("Nkg7","Klrb1c")

# Dot plot for cell type assignment
marker_genes <- intersect(c(MYELOID_MARKERS, TCELL_MARKERS, BCELL_MARKERS, NK_MARKERS),
                          rownames(merged))
p_markers <- DotPlot(merged, features = marker_genes,
                     group.by = "seurat_clusters", dot.scale = 5) +
  coord_flip() +
  scale_color_gradientn(colors = RDBU, name = "Avg expr") +
  labs(title = "Cell-type markers by cluster") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(hjust=0.5, face="bold"),
        axis.text.x = element_text(angle=45, hjust=1))

ggsave(file.path(out_dir, "cluster_marker_dotplot.png"),
       p_markers, width = 12, height = 6, dpi = 180, bg = "white")
cat("  Saved: cluster_marker_dotplot.png\n")

# Score myeloid signature per cell and flag myeloid clusters
merged <- AddModuleScore(merged,
  features = list(intersect(MYELOID_MARKERS, rownames(merged))),
  name = "myeloid_sig")
colnames(merged@meta.data)[colnames(merged@meta.data) == "myeloid_sig1"] <- "myeloid_score"

# Identify myeloid clusters: clusters where mean myeloid score > 0
clust_mye_score <- merged@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(mean_mye = mean(myeloid_score), .groups = "drop")
myeloid_clusters <- clust_mye_score$seurat_clusters[clust_mye_score$mean_mye > 0]
cat(sprintf("  Myeloid clusters: %s\n", paste(sort(myeloid_clusters), collapse=", ")))

mye_path <- file.path(rds_dir, "oldham_gse335831_myeloid.rds")

mye <- subset(merged, subset = seurat_clusters %in% myeloid_clusters)
mye$condition <- factor(mye$condition, levels = COND_ORDER)
mye <- JoinLayers(mye)   # collapse per-sample layers into single data layer
cat(sprintf("  Myeloid cells: %d\n", ncol(mye)))

# Re-cluster myeloid subset
mye <- FindVariableFeatures(mye, nfeatures = 2000, verbose = FALSE)
mye <- ScaleData(mye, verbose = FALSE)
mye <- RunPCA(mye, npcs = 20, verbose = FALSE)
mye <- RunHarmony(mye, group.by.vars = "condition",
                  reduction = "pca", reduction.save = "harmony",
                  verbose = FALSE)
mye <- FindNeighbors(mye, reduction = "harmony", dims = 1:15, verbose = FALSE)
mye <- FindClusters(mye, resolution = 0.4, verbose = FALSE)
mye <- RunUMAP(mye, reduction = "harmony", dims = 1:15, verbose = FALSE)
cat(sprintf("  Myeloid sub-clusters: %d\n", length(unique(mye$seurat_clusters))))

p_mye_cond  <- DimPlot(mye, group.by = "condition", cols = COND_COLS, pt.size = 0.5) +
  ggtitle("Myeloid UMAP — condition")
p_mye_clust <- DimPlot(mye, group.by = "seurat_clusters", label=TRUE, pt.size=0.5) +
  ggtitle("Myeloid UMAP — clusters")
ggsave(file.path(out_dir, "umap_myeloid.png"),
       p_mye_cond + p_mye_clust,
       width = 14, height = 6, dpi = 180, bg = "white")
cat("  Saved: umap_myeloid.png\n")

saveRDS(mye, mye_path)
cat("  Saved: oldham_gse335831_myeloid.rds\n")
} # end else (mye_path not found)

# ════════════════════════════════════════════════════════════════════════════════
# PHASE 4 — Fig G reproduction: per-condition mean expression heatmap
# ════════════════════════════════════════════════════════════════════════════════
cat("Phase 4: Reproducing Fig G heatmap ...\n")

# All Fig G genes in order
all_fig_genes <- unlist(OLDHAM_MODULES_MOUSE)
fig_genes_found <- intersect(all_fig_genes, rownames(mye))
cat(sprintf("  Fig G genes found: %d / %d\n", length(fig_genes_found), length(all_fig_genes)))

missing <- setdiff(all_fig_genes, rownames(mye))
if (length(missing)) cat(sprintf("  Missing: %s\n", paste(missing, collapse=", ")))

# Per-condition mean log-norm expression for each Fig G gene
expr_mat <- GetAssayData(mye, assay = "RNA", layer = "data")
cond_vec  <- as.character(mye$condition)

heat_mat <- do.call(cbind, lapply(COND_ORDER, function(cond) {
  cells <- which(cond_vec == cond)
  rowMeans(expr_mat[fig_genes_found, cells, drop = FALSE])
}))
colnames(heat_mat) <- COND_ORDER

# Row z-score (same as Fig G)
heat_z <- t(scale(t(heat_mat)))
heat_z[is.nan(heat_z)] <- 0

# Clamp to [-2, 2] for display
heat_z <- pmin(pmax(heat_z, -2), 2)

# Build row annotation (module membership)
row_ann <- data.frame(
  Module = rep(names(OLDHAM_MODULES_MOUSE),
               sapply(OLDHAM_MODULES_MOUSE, function(g) length(intersect(g, rownames(heat_z))))),
  row.names = fig_genes_found,
  stringsAsFactors = FALSE
)
row_ann$Module <- factor(row_ann$Module, levels = names(OLDHAM_MODULES_MOUSE))

ann_colors <- list(
  Module    = setNames(MODULE_FILL, names(OLDHAM_MODULES_MOUSE)),
  Condition = COND_COLS
)

# Column annotation
col_ann <- data.frame(Condition = factor(COND_ORDER, levels = COND_ORDER),
                      row.names = COND_ORDER)

png(file.path(out_dir, "figG_reproduction_heatmap.png"),
    width = 600, height = 1400, res = 150, bg = "white")
pheatmap(
  heat_z,
  color            = colorRampPalette(RDBU)(100),
  breaks           = seq(-2, 2, length.out = 101),
  cluster_rows     = FALSE,
  cluster_cols     = FALSE,
  annotation_row   = row_ann,
  annotation_col   = col_ann,
  annotation_colors = ann_colors,
  gaps_row         = cumsum(sapply(OLDHAM_MODULES_MOUSE,
                                   function(g) length(intersect(g, rownames(heat_z))))),
  fontsize_row     = 7,
  fontsize_col     = 10,
  main             = "Oldham Fig G — reproduction\nMouse myeloid cells, per-condition mean, row z-scored"
)
dev.off()
cat("  Saved: figG_reproduction_heatmap.png\n")

# ════════════════════════════════════════════════════════════════════════════════
# PHASE 5 — Module scores: UMAP + violin per condition
# ════════════════════════════════════════════════════════════════════════════════
cat("Phase 5: Scoring modules ...\n")

score_cols <- character(0)
for (mod in names(OLDHAM_MODULES_MOUSE)) {
  g_in <- intersect(OLDHAM_MODULES_MOUSE[[mod]], rownames(mye))
  cat(sprintf("  %-26s  %d/%d genes\n", mod, length(g_in), length(OLDHAM_MODULES_MOUSE[[mod]])))
  if (length(g_in) >= 3) {
    col <- gsub("[^A-Za-z0-9]", "_", mod)
    mye <- AddModuleScore(mye, features = list(g_in), name = col)
    score_col <- paste0(col, "1")
    colnames(mye@meta.data)[colnames(mye@meta.data) == score_col] <- paste0(col, "_score")
    score_cols <- c(score_cols, paste0(col, "_score"))
  }
}

# Violin: module scores per condition
vln_list <- lapply(seq_along(score_cols), function(i) {
  col <- score_cols[i]
  lab <- names(OLDHAM_MODULES_MOUSE)[i]
  ggplot(mye@meta.data, aes(x = condition, y = .data[[col]], fill = condition)) +
    geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
    geom_boxplot(width = 0.08, outlier.size = 0, fill = "white", alpha = 0.7) +
    scale_fill_manual(values = COND_COLS, guide = "none") +
    labs(x = NULL, y = "Module score", title = lab) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(hjust=0.5, face="bold", size=9),
          axis.text.x = element_text(angle=35, hjust=1, size=8))
})

ggsave(file.path(out_dir, "module_scores_by_condition.png"),
       wrap_plots(vln_list, ncol = 3),
       width = 12, height = 10, dpi = 180, bg = "white")
cat("  Saved: module_scores_by_condition.png\n")

# UMAP colored by ISG and M2 module scores (key FcgR markers)
isg_col  <- score_cols[grepl("ISG", score_cols)]
m2_col   <- score_cols[grepl("M2", score_cols)]
dc3_col  <- score_cols[grepl("DC3", score_cols)]

umaps <- lapply(c(isg_col, m2_col, dc3_col), function(col) {
  FeaturePlot(mye, features = col, pt.size = 0.3,
              cols = c("lightgrey","#FDAE61","#B2182B")) +
    theme(plot.title = element_text(hjust=0.5, size=9))
})

ggsave(file.path(out_dir, "umap_key_module_scores.png"),
       wrap_plots(umaps, nrow = 1),
       width = 15, height = 5, dpi = 180, bg = "white")
cat("  Saved: umap_key_module_scores.png\n")

cat("\nDone. Outputs in:", out_dir, "\n")
cat(sprintf("Myeloid cells analysed: %d across %d conditions\n",
    ncol(mye), length(COND_ORDER)))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_oldham_gse335831_validation.sessionInfo.txt"))
})
