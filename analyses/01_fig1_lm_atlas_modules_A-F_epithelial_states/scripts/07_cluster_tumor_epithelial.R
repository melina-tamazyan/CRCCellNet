# Re-cluster Tumor / Epithelial cells with statistically guided parameters.
# PCs: variance 90%, elbow, JackStraw (p < 0.05), consensus max(elbow, jackstraw) capped at 90% variance.
# Resolution: silhouette coefficient on PCA space (subsampled), min cluster size filter.

library(Seurat)
library(ggplot2)
library(cluster)
if (requireNamespace("future", quietly = TRUE)) {
  options(future.globals.maxSize = 8 * 1024^3)
  future::plan("sequential")
}

select_pcs <- function(stdev) {
  pct_var <- (stdev^2) / sum(stdev^2) * 100
  cum_var <- cumsum(pct_var)
  n_pcs_90 <- which(cum_var >= 90)[1]
  n_pcs_95 <- which(cum_var >= 95)[1]
  x <- seq_along(stdev)
  y <- stdev
  line <- c(y[1], y[length(y)])
  dist <- abs((line[2] - line[1]) * x - (length(x) - 1) * y + length(x) * y[1] - y[length(y)]) /
    sqrt((line[2] - line[1])^2 + (length(x) - 1)^2)
  n_pcs_elbow <- which.max(dist)
  list(pct_var = pct_var, cum_var = cum_var, n_pcs_90 = n_pcs_90, n_pcs_95 = n_pcs_95, n_pcs_elbow = n_pcs_elbow)
}

run_jackstraw_pcs <- function(obj, stdev, fig_dir, seed = 42L) {
  js_dims <- min(30L, length(stdev))
  n_js_cells <- min(5000L, ncol(obj))
  set.seed(seed)
  js_cells <- sample(colnames(obj), n_js_cells)
  obj_js <- subset(obj, cells = js_cells)
  obj_js <- ScaleData(obj_js, verbose = FALSE)
  obj_js <- RunPCA(obj_js, npcs = js_dims, verbose = FALSE)
  obj_js <- JackStraw(obj_js, num.replicate = 100, dims = js_dims, verbose = FALSE)
  obj_js <- ScoreJackStraw(obj_js, dims = 1:js_dims, verbose = FALSE)
  js_p <- as.numeric(obj_js[["pca"]]@jackstraw$empirical.p.values)[seq_len(js_dims)]
  sig_pcs <- which(js_p < 0.05)
  n_pcs_jackstraw <- if (length(sig_pcs) > 0) max(sig_pcs) else NA_integer_
  png(file.path(fig_dir, "jackstraw_plot.png"), width = 800, height = 600, res = 120)
  print(JackStrawPlot(obj_js, dims = 1:js_dims) + NoLegend())
  dev.off()
  rm(obj_js)
  gc(verbose = FALSE)
  if (!is.finite(n_pcs_jackstraw) || n_pcs_jackstraw < 1) {
    n_pcs_jackstraw <- which.max(select_pcs(stdev)$pct_var)
  }
  n_pcs_jackstraw
}

find_resolution_by_silhouette <- function(obj, dims, graph.name = "RNA_snn",
                                          res_grid = seq(0.05, 0.6, by = 0.05),
                                          max_cells_sil = 5000L,
                                          min_cells_per_cluster = 20L) {
  set.seed(42)
  cells <- colnames(obj)
  if (length(cells) > max_cells_sil) {
    cells <- sample(cells, max_cells_sil)
  }
  emb <- Embeddings(obj, "pca")[, dims, drop = FALSE]
  emb <- emb[cells, , drop = FALSE]
  d <- dist(emb)

  fits <- lapply(res_grid, function(res) {
    sub <- subset(obj, cells = cells)
    sub <- FindNeighbors(sub, dims = dims, reduction = "pca", verbose = FALSE)
    sub <- FindClusters(sub, resolution = res, graph.name = graph.name, verbose = FALSE)
    cl <- as.integer(factor(sub$seurat_clusters))
    tab <- table(cl)
    if (length(tab) < 2L || any(tab < min_cells_per_cluster)) {
      return(data.frame(
        resolution = res, mean_silhouette = NA_real_, n_clusters = length(tab),
        stringsAsFactors = FALSE
      ))
    }
    sil <- silhouette(cl, d)
    data.frame(
      resolution = res,
      mean_silhouette = mean(sil[, 3]),
      n_clusters = length(tab),
      stringsAsFactors = FALSE
    )
  })
  fits_df <- do.call(rbind, fits)
  fits_df <- fits_df[is.finite(fits_df$mean_silhouette), ]
  if (nrow(fits_df) == 0) {
    return(list(
      resolution = 0.3, n_clusters = NA_integer_, mean_silhouette = NA_real_,
      method = "default_fallback", fits = fits_df
    ))
  }
  best <- fits_df[which.max(fits_df$mean_silhouette), , drop = FALSE]
  list(
    resolution = best$resolution,
    n_clusters = as.integer(best$n_clusters),
    mean_silhouette = best$mean_silhouette,
    method = "silhouette_pca",
    fits = fits_df
  )
}

rds_in <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial.rds")
rds_out <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_clustered.rds")
fig_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial/clustering")
dir.create(path.expand(fig_dir), recursive = TRUE, showWarnings = FALSE)

cluster_res <- 0.3
old_dims <- 1:10

ep <- readRDS(path.expand(rds_in))
DefaultAssay(ep) <- "RNA"

if ("seurat_clusters" %in% colnames(ep@meta.data)) {
  ep$seurat_clusters_global_old <- as.character(ep$seurat_clusters)
}
if ("cluster" %in% colnames(ep@meta.data)) {
  ep$cluster_old <- as.character(ep$cluster)
}
if ("RNA_snn_res.0.2" %in% colnames(ep@meta.data)) {
  ep$RNA_snn_res_0.2_old <- as.character(ep[["RNA_snn_res.0.2"]])
}

if (length(VariableFeatures(ep)) == 0) {
  ep <- FindVariableFeatures(ep, verbose = FALSE)
}
ep <- ScaleData(ep, verbose = FALSE)
npcs <- min(50L, ncol(ep) - 1L, nrow(ep) - 1L)
npcs <- max(npcs, 10L)
ep <- RunPCA(ep, npcs = npcs, verbose = FALSE)

stdev <- ep[["pca"]]@stdev
pc <- select_pcs(stdev)
n_pcs_jackstraw <- run_jackstraw_pcs(ep, stdev, fig_dir)
n_pcs_use <- min(max(pc$n_pcs_elbow, n_pcs_jackstraw), pc$n_pcs_90, length(stdev))
n_pcs_use <- max(n_pcs_use, min(5L, length(stdev)))
dims_new <- seq_len(n_pcs_use)

pc_stats <- data.frame(
  method = c("variance_90pct", "variance_95pct", "elbow_knee", "jackstraw_p05", "chosen_for_clustering"),
  n_pcs = c(pc$n_pcs_90, pc$n_pcs_95, pc$n_pcs_elbow, n_pcs_jackstraw, n_pcs_use),
  dims = c(
    paste0("1:", pc$n_pcs_90),
    paste0("1:", pc$n_pcs_95),
    paste0("1:", pc$n_pcs_elbow),
    paste0("1:", n_pcs_jackstraw),
    paste0("1:", n_pcs_use)
  )
)
write.csv(pc_stats, file.path(fig_dir, "clustering_pc_selection.csv"), row.names = FALSE)
cat("PC selection for clustering:\n")
print(pc_stats)

# Legacy reference clustering
ep <- FindNeighbors(ep, dims = old_dims, reduction = "pca", verbose = FALSE)
ep <- FindClusters(ep, resolution = cluster_res, verbose = FALSE)
ep$cluster_old_method <- as.character(ep$seurat_clusters)

# Statistically guided clustering (no fixed cluster count)
ep <- FindNeighbors(ep, dims = dims_new, reduction = "pca", verbose = FALSE)
res_fit <- find_resolution_by_silhouette(ep, dims = dims_new)
cluster_res_new <- res_fit$resolution
cluster_method_new <- res_fit$method
ep <- FindClusters(ep, resolution = cluster_res_new, verbose = FALSE)
ep$cluster_new <- as.character(ep$seurat_clusters)

write.csv(res_fit$fits, file.path(fig_dir, "resolution_silhouette_scan.csv"), row.names = FALSE)

cat(sprintf(
  "cluster_new: %d clusters via %s (res %.3f, mean silhouette %.3f, dims 1:%d)\n",
  length(unique(ep$cluster_new)), cluster_method_new, cluster_res_new,
  res_fit$mean_silhouette, max(dims_new)
))
print(table(ep$cluster_new))

ep <- RunUMAP(ep, dims = dims_new, verbose = FALSE)

save_crosstab <- function(old_col, new_col, path) {
  if (!old_col %in% colnames(ep@meta.data)) {
    return(invisible(NULL))
  }
  tab <- table(old = ep@meta.data[[old_col]], new = ep@meta.data[[new_col]])
  write.csv(as.data.frame.matrix(tab), path, row.names = TRUE)
  cat("Crosstab written:", path, "\n")
  print(tab)
}

save_crosstab("cluster_old", "cluster_new", file.path(fig_dir, "crosstab_cluster_old_vs_cluster_new.csv"))
save_crosstab("cluster_old_method", "cluster_new", file.path(fig_dir, "crosstab_old_method_vs_cluster_new.csv"))
save_crosstab("seurat_clusters_global_old", "cluster_new", file.path(fig_dir, "crosstab_global_seurat_vs_cluster_new.csv"))
if ("cluster_old" %in% colnames(ep@meta.data)) {
  save_crosstab("cluster_old", "cluster_old_method", file.path(fig_dir, "crosstab_cluster_old_vs_old_method.csv"))
}

agreement <- function(a, b) {
  mean(as.character(a) == as.character(b), na.rm = TRUE)
}
summary_cmp <- data.frame(
  comparison = c(
    "cluster_old vs cluster_new",
    "cluster_old_method vs cluster_new",
    "seurat_clusters_global_old vs cluster_new",
    "cluster_old vs cluster_old_method"
  ),
  agreement_fraction = c(
    if ("cluster_old" %in% colnames(ep@meta.data)) agreement(ep$cluster_old, ep$cluster_new) else NA,
    agreement(ep$cluster_old_method, ep$cluster_new),
    if ("seurat_clusters_global_old" %in% colnames(ep@meta.data)) {
      agreement(ep$seurat_clusters_global_old, ep$cluster_new)
    } else NA,
    if ("cluster_old" %in% colnames(ep@meta.data)) {
      agreement(ep$cluster_old, ep$cluster_old_method)
    } else NA
  ),
  n_cells = ncol(ep),
  cluster_resolution_old_method = cluster_res,
  cluster_resolution_new = cluster_res_new,
  cluster_method_new = cluster_method_new,
  mean_silhouette = res_fit$mean_silhouette,
  n_clusters_new = length(unique(ep$cluster_new)),
  old_method_dims = paste(old_dims, collapse = ","),
  new_method_dims = paste(dims_new, collapse = ","),
  stringsAsFactors = FALSE
)
write.csv(summary_cmp, file.path(fig_dir, "clustering_comparison_summary.csv"), row.names = FALSE)
cat("\nComparison summary:\n")
print(summary_cmp)

p_new <- DimPlot(ep, reduction = "umap", group.by = "cluster_new", label = TRUE, pt.size = 0.3) +
  ggtitle(sprintf(
    "cluster_new (k=%d, %s, res %.3f, dims 1:%d)",
    length(unique(ep$cluster_new)), cluster_method_new, cluster_res_new, max(dims_new)
  ))
p_old_method <- DimPlot(ep, reduction = "umap", group.by = "cluster_old_method", label = TRUE, pt.size = 0.3) +
  ggtitle(paste0("cluster_old_method (dims 1:10, res ", cluster_res, ")"))

ggsave(file.path(fig_dir, "umap_cluster_new.png"), p_new, width = 10, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_cluster_old_method.png"), p_old_method, width = 10, height = 8, dpi = 150)

if ("cluster_old" %in% colnames(ep@meta.data)) {
  p_old <- DimPlot(ep, reduction = "umap", group.by = "cluster_old", label = TRUE, pt.size = 0.3) +
    ggtitle("cluster_old (metadata from atlas)")
  ggsave(file.path(fig_dir, "umap_cluster_old.png"), p_old, width = 10, height = 8, dpi = 150)
}

if ("subtype" %in% colnames(ep@meta.data)) {
  p_sub <- DimPlot(ep, reduction = "umap", group.by = "subtype", label = TRUE, pt.size = 0.3) +
    ggtitle("subtype (atlas)")
  ggsave(file.path(fig_dir, "umap_subtype.png"), p_sub, width = 10, height = 8, dpi = 150)
}

png(file.path(fig_dir, "elbow_plot.png"), width = 800, height = 600, res = 120)
print(ElbowPlot(ep, ndims = min(50L, length(stdev))) + NoLegend())
dev.off()

saveRDS(ep, path.expand(rds_out))
cat("Saved:", path.expand(rds_out), "\n")
cat("Figures:", path.expand(fig_dir), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_cluster_tumor_epithelial.sessionInfo.txt"))
})
