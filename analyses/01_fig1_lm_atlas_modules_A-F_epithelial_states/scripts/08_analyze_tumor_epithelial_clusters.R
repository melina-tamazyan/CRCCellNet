# The names derived here are exploratory and are not saved; the final names are set by
# 09_annotate_tumor_epithelial.R, which writes Tumor_Epithelial_annotated.rds.
# Tumor epithelial: markers, heatmap, CytoTRACE/stemness, functional naming.
# Uses statistically guided cluster_new from cluster_tumor_epithelial_compare.R.

library(Seurat)
library(ggplot2)
library(pheatmap)

if (requireNamespace("future", quietly = TRUE)) {
  options(future.globals.maxSize = 8 * 1024^3)
  future::plan("sequential")
}

rds_in <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_clustered.rds")
fig_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial/annotation")
dir.create(path.expand(fig_dir), recursive = TRUE, showWarnings = FALSE)

signature_programs <- list(
  stem = c("DKK4", "ALDH1A1", "LGR5", "SOX9", "ASCL2"),
  progenitor = c("ECM1", "ANXA1", "KRT19", "CLDN4", "EPCAM"),
  metabolic = c("ISG15", "IFIT1", "IFI44", "MX1", "OAS1"),
  invasive = c("CXCL8", "MMP1", "S100A4", "VIM", "FN1")
)
anchor_genes <- c(stem = "DKK4", progenitor = "ECM1", metabolic = "ISG15", invasive = "CXCL8")
program_titles <- c(
  stem = "Epi Stem-like",
  progenitor = "Epi Progenitor",
  metabolic = "Epi Metabolic",
  invasive = "Epi Invasive"
)

get_expr <- function(obj, genes, cells = colnames(obj)) {
  genes <- intersect(genes, rownames(obj))
  if (length(genes) == 0) {
    return(rep(0, length(cells)))
  }
  m <- GetAssayData(obj, assay = "RNA", layer = "data")[genes, cells, drop = FALSE]
  if (length(genes) == 1) {
    return(as.numeric(m[1, ]))
  }
  colMeans(as.matrix(m))
}

assign_program_labels <- function(obj, cluster_col = "cluster_new") {
  clusters <- sort(unique(as.character(obj@meta.data[[cluster_col]])))
  prog_mat <- matrix(NA_real_, nrow = length(clusters), ncol = length(signature_programs),
                     dimnames = list(clusters, names(signature_programs)))
  anchor_mat <- matrix(NA_real_, nrow = length(clusters), ncol = length(anchor_genes),
                       dimnames = list(clusters, names(anchor_genes)))

  for (cl in clusters) {
    cells <- colnames(obj)[as.character(obj@meta.data[[cluster_col]]) == cl]
    for (prog in names(signature_programs)) {
      prog_mat[cl, prog] <- mean(get_expr(obj, signature_programs[[prog]], cells))
    }
    for (prog in names(anchor_genes)) {
      g <- anchor_genes[[prog]]
      anchor_mat[cl, prog] <- mean(get_expr(obj, g, cells))
    }
  }

  used <- character(0)
  label_map <- character(length(clusters))
  names(label_map) <- clusters
  for (cl in clusters) {
    prog <- names(anchor_mat[cl, ])[which.max(anchor_mat[cl, ])]
    if (prog %in% used) {
      avail <- setdiff(colnames(anchor_mat), used)
      if (length(avail)) {
        prog <- avail[which.max(anchor_mat[cl, avail])]
      } else {
        prog <- names(anchor_mat[cl, ])[which.max(anchor_mat[cl, ])]
      }
    }
    used <- c(used, prog)
    label_map[cl] <- program_titles[[prog]]
  }

  list(program_scores = prog_mat, anchor_scores = anchor_mat, label_map = label_map)
}

run_cytotrace <- function(obj, cluster_col = "cluster_new", max_cells = 5000L) {
  if (!requireNamespace("CytoTRACE", quietly = TRUE)) {
    return(NULL)
  }
  set.seed(42)
  cells <- colnames(obj)
  if (length(cells) > max_cells) {
    cells <- unlist(lapply(split(cells, obj@meta.data[[cluster_col]]), function(v) {
      n <- min(length(v), max(50L, round(max_cells * length(v) / ncol(obj))))
      sample(v, n)
    }))
    cells <- unique(cells)[seq_len(min(length(cells), max_cells))]
  }
  sub <- subset(obj, cells = cells)
  expr <- as.data.frame(as.matrix(GetAssayData(sub, assay = "RNA", layer = "data")))
  res <- CytoTRACE::CytoTRACE(expr)
  full <- rep(NA_real_, ncol(obj))
  names(full) <- colnames(obj)
  full[names(res$CytoTRACE)] <- res$CytoTRACE
  full
}

ep <- readRDS(path.expand(rds_in))
DefaultAssay(ep) <- "RNA"
if (!"cluster_new" %in% colnames(ep@meta.data)) {
  stop("cluster_new not found; run cluster_tumor_epithelial_compare.R first.")
}
Idents(ep) <- ep$cluster_new

# ---- Differential expression (significant markers) ----
markers_file <- file.path(fig_dir, "findallmarkers_significant.csv")
force_markers <- TRUE
if (file.exists(markers_file) && !force_markers) {
  markers <- read.csv(markers_file, stringsAsFactors = FALSE, row.names = NULL)
  markers$cluster <- as.character(markers$cluster)
  cat("Loaded existing markers:", markers_file, "\n")
} else {
  markers <- FindAllMarkers(
    ep,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    verbose = FALSE
  )
  markers <- markers[markers$p_val_adj < 0.05, ]
  markers <- markers[order(markers$cluster, markers$p_val_adj, -markers$avg_log2FC), ]
  write.csv(markers, markers_file, row.names = FALSE)
}

top5 <- do.call(rbind, lapply(split(markers, markers$cluster), function(df) {
  head(df[order(df$p_val_adj, -df$avg_log2FC), ], 5)
}))
top5$rank <- ave(seq_len(nrow(top5)), top5$cluster, FUN = seq_along)
write.csv(top5, file.path(fig_dir, "top5_markers_per_cluster.csv"), row.names = FALSE)
cat("Top markers per cluster:\n")
print(top5[, c("cluster", "gene", "p_val_adj", "avg_log2FC", "pct.1")])

# ---- Heatmap (top 5 per cluster) ----
heat_genes <- unique(top5$gene)
cells_hm <- unlist(lapply(split(colnames(ep), ep$cluster_new), function(v) {
  if (length(v) > 400) sample(v, 400) else v
}))
ep_hm <- subset(ep, cells = cells_hm)
mat <- GetAssayData(ep_hm, assay = "RNA", layer = "data")[heat_genes, , drop = FALSE]
mat <- t(scale(t(as.matrix(mat))))
mat[is.na(mat)] <- 0
ann <- data.frame(cluster = ep_hm$cluster_new, row.names = colnames(ep_hm))
ord <- order(ann$cluster)
png(file.path(fig_dir, "heatmap_top5_markers.png"), width = 1200, height = 900, res = 120)
pheatmap(
  mat[, ord, drop = FALSE],
  annotation_col = ann[ord, , drop = FALSE],
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  fontsize_row = 9,
  main = "Top 5 significant markers per cluster (scaled expression)"
)
dev.off()

# Seurat heatmap alternative
if (length(heat_genes) > 0) {
  ep_hm <- ScaleData(ep_hm, features = heat_genes, verbose = FALSE)
  hm_feats <- intersect(heat_genes, rownames(GetAssayData(ep_hm, layer = "scale.data")))
  if (length(hm_feats) > 0) {
    p_hm <- DoHeatmap(ep_hm, features = hm_feats, group.by = "cluster_new", size = 3) +
      ggtitle("Top 5 markers per cluster (new UMAP clustering)")
    ggsave(file.path(fig_dir, "heatmap_top5_markers_seurat.pdf"), p_hm, width = 12, height = 10)
  }
}

# ---- Program scores + naming ----
label_fit <- assign_program_labels(ep)
write.csv(label_fit$program_scores, file.path(fig_dir, "program_module_scores_by_cluster.csv"))
write.csv(label_fit$anchor_scores, file.path(fig_dir, "anchor_gene_scores_by_cluster.csv"))

cluster_names <- character(length(label_fit$label_map))
names(cluster_names) <- names(label_fit$label_map)
for (cl in names(label_fit$label_map)) {
  prog <- names(label_fit$anchor_scores[cl, ])[which.max(label_fit$anchor_scores[cl, ])]
  anchor_g <- anchor_genes[[prog]]
  if (!anchor_g %in% rownames(ep)) {
    anchor_g <- top5$gene[top5$cluster == cl][1]
  }
  # Small hepatic cluster (ALB/FGG) — label explicitly
  hepatic <- c("ALB", "FGG", "GC", "CRP", "VTN")
  if (sum(hepatic %in% top5$gene[top5$cluster == cl]) >= 3) {
    hep_g <- intersect(hepatic, top5$gene[top5$cluster == cl])[1]
    cluster_names[cl] <- paste0("Epi Hepatocyte-like ", hep_g, "+")
  } else {
    cluster_names[cl] <- paste0(label_fit$label_map[cl], " ", anchor_g, "+")
  }
}
ep$epi_subtype_named <- unname(cluster_names[as.character(ep$cluster_new)])
ep$epi_program <- unname(label_fit$label_map[as.character(ep$cluster_new)])

# Legacy Tu annotation crosswalk
if ("cluster_old" %in% colnames(ep@meta.data)) {
  tab_old <- as.data.frame.matrix(table(ep$cluster_old, ep$epi_subtype_named))
  write.csv(tab_old, file.path(fig_dir, "crosstab_cluster_old_vs_epi_named.csv"))
}

# ---- CytoTRACE or stemness proxy ----
cyto <- run_cytotrace(ep)
if (!is.null(cyto)) {
  ep$CytoTRACE <- unname(cyto[colnames(ep)])
  ep$stemness_score <- ep$CytoTRACE
  cat("CytoTRACE completed.\n")
} else {
  stem_genes <- unique(unlist(signature_programs[c("stem", "progenitor")]))
  stem_genes <- intersect(stem_genes, rownames(ep))
  ep$stemness_score <- unname(get_expr(ep, stem_genes))
  ep$CytoTRACE <- NA_real_
  cat("CytoTRACE not installed; using stem/progenitor module mean as stemness_score.\n")
}

write.csv(
  aggregate(stemness_score ~ cluster_new + epi_subtype_named, ep@meta.data, mean),
  file.path(fig_dir, "stemness_by_cluster.csv"),
  row.names = FALSE
)

p_umap_cl <- DimPlot(ep, reduction = "umap", group.by = "cluster_new", label = TRUE, pt.size = 0.3) +
  ggtitle("Tumor epithelial clusters (new UMAP)")
p_umap_name <- DimPlot(ep, reduction = "umap", group.by = "epi_subtype_named", label = TRUE, pt.size = 0.3, repel = TRUE) +
  ggtitle("Named epithelial states (markers + programs)")
p_stem <- FeaturePlot(ep, features = "stemness_score", pt.size = 0.3) +
  ggtitle("Stemness (CytoTRACE or proxy)")
ggsave(file.path(fig_dir, "umap_cluster_new.png"), p_umap_cl, width = 10, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_epi_subtype_named.png"), p_umap_name, width = 12, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_stemness_score.png"), p_stem, width = 10, height = 8, dpi = 150)

for (g in unique(c(unlist(anchor_genes), head(top5$gene, 12)))) {
  if (g %in% rownames(ep)) {
    p <- FeaturePlot(ep, features = g, pt.size = 0.25) + ggtitle(g)
    ggsave(file.path(fig_dir, paste0("feature_", g, ".png")), p, width = 8, height = 7, dpi = 150)
  }
}

# DotPlot top markers + anchors
dot_feats <- unique(c(unlist(anchor_genes), top5$gene))
dot_feats <- intersect(dot_feats, rownames(ep))
p_dot <- DotPlot(ep, features = dot_feats, group.by = "epi_subtype_named") +
  RotatedAxis() + ggtitle("Anchor genes and top markers")
ggsave(file.path(fig_dir, "dotplot_named_subtypes.png"), p_dot, width = 12, height = 6, dpi = 150)

mapping <- data.frame(
  cluster_new = names(cluster_names),
  epi_subtype_named = unname(cluster_names),
  epi_program = label_fit$label_map[names(cluster_names)],
  top_marker = vapply(names(cluster_names), function(cl) top5$gene[top5$cluster == cl][1], character(1)),
  mean_stemness = vapply(names(cluster_names), function(cl) {
    mean(ep$stemness_score[as.character(ep$cluster_new) == cl], na.rm = TRUE)
  }, numeric(1)),
  stringsAsFactors = FALSE
)
write.csv(mapping, file.path(fig_dir, "cluster_annotation_mapping.csv"), row.names = FALSE)
cat("\nFinal cluster naming:\n")
print(mapping)

cat("Figures:", path.expand(fig_dir), "\n")

# Thesis-style boxplot + UMAP (violin/boxplot with Wilcox vs stem-like)
plot_script <- path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "scr/plot_tumor_epithelial_stemness_figures.R"))
if (file.exists(plot_script)) {
  source(plot_script, local = TRUE)
}

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "08_analyze_tumor_epithelial_clusters.sessionInfo.txt"))
})
