# Re-run UMAP on wang_subtypes_tme_atlas with data-driven PC selection.
# Methods: cumulative variance, elbow (knee), JackStraw significance.

library(Seurat)
library(ggplot2)
if (requireNamespace("future", quietly = TRUE)) {
  options(future.globals.maxSize = 8 * 1024^3)
  future::plan("sequential")
}

rds_in <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas.rds")
rds_out <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_umap.rds")
fig_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/wang_subtypes_tme_atlas")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(path.expand(rds_in))
DefaultAssay(obj) <- "RNA"

# Use existing PCA when present (avoid re-scaling 60k+ cells)
if (!"pca" %in% Reductions(obj)) {
  if (length(VariableFeatures(obj)) == 0) {
    obj <- FindVariableFeatures(obj, verbose = FALSE)
  }
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
}

stdev <- obj[["pca"]]@stdev
pct_var <- (stdev^2) / sum(stdev^2) * 100
cum_var <- cumsum(pct_var)

# 1) PCs needed for 90% and 95% of variance
n_pcs_90 <- which(cum_var >= 90)[1]
n_pcs_95 <- which(cum_var >= 95)[1]

# 2) Elbow (maximum distance to line between first and last PC)
x <- seq_along(stdev)
y <- stdev
line <- c(y[1], y[length(y)])
dist <- abs((line[2] - line[1]) * x - (length(x) - 1) * y + length(x) * y[1] - y[length(y)]) /
  sqrt((line[2] - line[1])^2 + (length(x) - 1)^2)
n_pcs_elbow <- which.max(dist)

# 3) JackStraw on stratified subsample (full object is too slow)
js_dims <- min(30L, length(stdev))
n_js_cells <- min(5000L, ncol(obj))
set.seed(42)
if (ncol(obj) > n_js_cells && "celltype" %in% colnames(obj@meta.data)) {
  js_cells <- unlist(lapply(split(colnames(obj), obj$celltype), function(cells) {
    sample(cells, size = min(length(cells), max(1L, round(n_js_cells * length(cells) / ncol(obj)))), replace = FALSE)
  }))
  js_cells <- unique(js_cells)[seq_len(min(length(js_cells), n_js_cells))]
} else {
  js_cells <- sample(colnames(obj), n_js_cells)
}
obj_js <- subset(obj, cells = js_cells)
obj_js <- ScaleData(obj_js, verbose = FALSE)
obj_js <- RunPCA(obj_js, npcs = js_dims, verbose = FALSE)
obj_js <- JackStraw(obj_js, num.replicate = 100, dims = js_dims, verbose = FALSE)
obj_js <- ScoreJackStraw(obj_js, dims = 1:js_dims, verbose = FALSE)
js_p <- obj_js[["pca"]]@jackstraw$empirical.p.values
js_p <- as.numeric(js_p)[seq_len(js_dims)]
sig_pcs <- which(js_p < 0.05)
n_pcs_jackstraw <- if (length(sig_pcs) > 0) max(sig_pcs) else NA_integer_
if (!is.finite(n_pcs_jackstraw) || n_pcs_jackstraw < 1) {
  n_pcs_jackstraw <- n_pcs_elbow
}
png(file.path(fig_dir, "jackstraw_plot.png"), width = 800, height = 600, res = 120)
print(JackStrawPlot(obj_js, dims = 1:js_dims) + NoLegend())
dev.off()
rm(obj_js)
gc(verbose = FALSE)

# Conservative consensus: use max of elbow and jackstraw, capped at 90% variance PC count
n_pcs_use <- min(max(n_pcs_elbow, n_pcs_jackstraw), n_pcs_90, length(stdev))
n_pcs_use <- max(n_pcs_use, 5L)
dims_use <- 1:n_pcs_use

dim_stats <- data.frame(
  method = c("variance_90pct", "variance_95pct", "elbow_knee", "jackstraw_p05", "chosen"),
  n_pcs = c(n_pcs_90, n_pcs_95, n_pcs_elbow, n_pcs_jackstraw, n_pcs_use),
  dims = c(
    paste0("1:", n_pcs_90),
    paste0("1:", n_pcs_95),
    paste0("1:", n_pcs_elbow),
    paste0("1:", n_pcs_jackstraw),
    paste0("1:", n_pcs_use)
  )
)
write.csv(dim_stats, file.path(fig_dir, "pc_selection_stats.csv"), row.names = FALSE)

cat("PC selection summary:\n")
print(dim_stats)
cat(sprintf("Using dims %s for neighbors/UMAP\n", paste(dims_use, collapse = ",")))

pdf(file.path(fig_dir, "pc_selection_diagnostics.pdf"), width = 10, height = 4)
par(mfrow = c(1, 3))
plot(pct_var, type = "b", xlab = "PC", ylab = "% variance", main = "Per-PC variance")
abline(v = n_pcs_use, col = "red", lty = 2)
plot(cum_var, type = "b", xlab = "PC", ylab = "Cumulative %", main = "Cumulative variance")
abline(h = c(90, 95), col = "gray", lty = 3)
abline(v = c(n_pcs_90, n_pcs_95), col = c("blue", "darkgreen"), lty = 2)
plot(stdev, type = "b", xlab = "PC", ylab = "Stdev", main = "Elbow plot")
abline(v = n_pcs_elbow, col = "red", lty = 2)
dev.off()

png(file.path(fig_dir, "elbow_plot.png"), width = 800, height = 600, res = 120)
print(ElbowPlot(obj, ndims = min(50L, length(stdev))) + NoLegend())
dev.off()

obj <- FindNeighbors(obj, dims = dims_use, verbose = FALSE)
obj <- RunUMAP(obj, dims = dims_use, verbose = FALSE)

p_subtype <- DimPlot(obj, reduction = "umap", group.by = "subtype", pt.size = 0.3, label = TRUE) +
  ggtitle(paste0("subtype (dims ", min(dims_use), ":", max(dims_use), ")"))
p_celltype <- DimPlot(obj, reduction = "umap", group.by = "celltype", pt.size = 0.3, label = TRUE) +
  ggtitle(paste0("celltype (dims ", min(dims_use), ":", max(dims_use), ")"))

ggsave(file.path(fig_dir, "umap_subtype.png"), p_subtype, width = 10, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_celltype.png"), p_celltype, width = 10, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_subtype.pdf"), p_subtype, width = 10, height = 8)
ggsave(file.path(fig_dir, "umap_celltype.pdf"), p_celltype, width = 10, height = 8)

saveRDS(obj, path.expand(rds_out))
cat("Saved object:", path.expand(rds_out), "\n")
cat("Figures:", path.expand(fig_dir), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_run_umap_wang_subtypes_tme_atlas.sessionInfo.txt"))
})
