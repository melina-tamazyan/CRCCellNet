# Per-celltype UMAP on wang_subtypes_tme_atlas with data-driven PC selection.
# Methods per subset: cumulative variance, elbow (knee), JackStraw significance.

library(Seurat)
library(ggplot2)
if (requireNamespace("future", quietly = TRUE)) {
  options(future.globals.maxSize = 8 * 1024^3)
  future::plan("sequential")
}

slugify <- function(x) {
  s <- gsub("[^A-Za-z0-9]+", "_", x)
  gsub("^_|_$", "", s)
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

  list(
    pct_var = pct_var,
    cum_var = cum_var,
    n_pcs_90 = n_pcs_90,
    n_pcs_95 = n_pcs_95,
    n_pcs_elbow = n_pcs_elbow
  )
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
  n_pcs_jackstraw
}

rds_in <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas.rds")
rds_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype")
fig_root <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/wang_subtypes_tme_atlas_by_celltype")
dir.create(path.expand(rds_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(path.expand(fig_root), recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(path.expand(rds_in))
DefaultAssay(obj) <- "RNA"
celltype_vec <- as.character(obj@meta.data$celltype)
celltypes <- sort(unique(celltype_vec))
min_cells <- 50L

all_stats <- list()

for (ct in celltypes) {
  cat("\n==========", ct, "==========\n")
  ct_slug <- slugify(ct)
  fig_dir <- file.path(path.expand(fig_root), ct_slug)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  cells_keep <- colnames(obj)[celltype_vec == ct]
  obj_ct <- subset(obj, cells = cells_keep)
  n_cells <- ncol(obj_ct)

  if (n_cells < min_cells) {
    cat(sprintf("Skipping %s: only %d cells (min %d)\n", ct, n_cells, min_cells))
    all_stats[[ct]] <- data.frame(
      celltype = ct, n_cells = n_cells, status = "skipped_too_few_cells",
      method = NA_character_, n_pcs = NA_integer_, dims = NA_character_
    )
    next
  }

  if (length(VariableFeatures(obj_ct)) == 0) {
    obj_ct <- FindVariableFeatures(obj_ct, verbose = FALSE)
  }
  obj_ct <- ScaleData(obj_ct, verbose = FALSE)
  npcs <- min(50L, n_cells - 1L, nrow(obj_ct) - 1L)
  npcs <- max(npcs, 10L)
  obj_ct <- RunPCA(obj_ct, npcs = npcs, verbose = FALSE)

  stdev <- obj_ct[["pca"]]@stdev
  pc <- select_pcs(stdev)
  n_pcs_jackstraw <- run_jackstraw_pcs(obj_ct, stdev, fig_dir)
  if (!is.finite(n_pcs_jackstraw) || n_pcs_jackstraw < 1) {
    n_pcs_jackstraw <- pc$n_pcs_elbow
  }

  n_pcs_use <- min(max(pc$n_pcs_elbow, n_pcs_jackstraw), pc$n_pcs_90, length(stdev))
  n_pcs_use <- max(n_pcs_use, min(5L, length(stdev)))
  dims_use <- seq_len(n_pcs_use)

  dim_stats <- data.frame(
    celltype = ct,
    n_cells = n_cells,
    status = "ok",
    method = c("variance_90pct", "variance_95pct", "elbow_knee", "jackstraw_p05", "chosen"),
    n_pcs = c(pc$n_pcs_90, pc$n_pcs_95, pc$n_pcs_elbow, n_pcs_jackstraw, n_pcs_use),
    dims = c(
      paste0("1:", pc$n_pcs_90),
      paste0("1:", pc$n_pcs_95),
      paste0("1:", pc$n_pcs_elbow),
      paste0("1:", n_pcs_jackstraw),
      paste0("1:", n_pcs_use)
    ),
    stringsAsFactors = FALSE
  )
  write.csv(dim_stats, file.path(fig_dir, "pc_selection_stats.csv"), row.names = FALSE)
  all_stats[[ct]] <- dim_stats

  cat("PC selection summary:\n")
  print(dim_stats)
  cat(sprintf("Using dims %s for neighbors/UMAP\n", paste(dims_use, collapse = ",")))

  pdf(file.path(fig_dir, "pc_selection_diagnostics.pdf"), width = 10, height = 4)
  par(mfrow = c(1, 3))
  plot(pc$pct_var, type = "b", xlab = "PC", ylab = "% variance", main = "Per-PC variance")
  abline(v = n_pcs_use, col = "red", lty = 2)
  plot(pc$cum_var, type = "b", xlab = "PC", ylab = "Cumulative %", main = "Cumulative variance")
  abline(h = c(90, 95), col = "gray", lty = 3)
  abline(v = c(pc$n_pcs_90, pc$n_pcs_95), col = c("blue", "darkgreen"), lty = 2)
  plot(stdev, type = "b", xlab = "PC", ylab = "Stdev", main = "Elbow plot")
  abline(v = pc$n_pcs_elbow, col = "red", lty = 2)
  dev.off()

  png(file.path(fig_dir, "elbow_plot.png"), width = 800, height = 600, res = 120)
  print(ElbowPlot(obj_ct, ndims = min(50L, length(stdev))) + NoLegend())
  dev.off()

  obj_ct <- FindNeighbors(obj_ct, dims = dims_use, verbose = FALSE)
  obj_ct <- RunUMAP(obj_ct, dims = dims_use, verbose = FALSE)

  p_subtype <- DimPlot(obj_ct, reduction = "umap", group.by = "subtype", pt.size = 0.3, label = TRUE) +
    ggtitle(paste0(ct, " — subtype (dims ", min(dims_use), ":", max(dims_use), ")"))
  p_sample <- NULL
  if ("sample" %in% colnames(obj_ct@meta.data)) {
    p_sample <- DimPlot(obj_ct, reduction = "umap", group.by = "sample", pt.size = 0.3) +
      ggtitle(paste0(ct, " — sample (dims ", min(dims_use), ":", max(dims_use), ")"))
  }

  ggsave(file.path(fig_dir, "umap_subtype.png"), p_subtype, width = 10, height = 8, dpi = 150)
  ggsave(file.path(fig_dir, "umap_subtype.pdf"), p_subtype, width = 10, height = 8)
  if (!is.null(p_sample)) {
    ggsave(file.path(fig_dir, "umap_sample.png"), p_sample, width = 10, height = 8, dpi = 150)
    ggsave(file.path(fig_dir, "umap_sample.pdf"), p_sample, width = 10, height = 8)
  }

  rds_out <- file.path(path.expand(rds_dir), paste0(ct_slug, ".rds"))
  saveRDS(obj_ct, rds_out)
  cat("Saved:", rds_out, "\n")
  rm(obj_ct)
  gc(verbose = FALSE)
}

report <- do.call(rbind, all_stats)
report_path <- file.path(path.expand(fig_root), "pc_selection_report_all_celltypes.csv")
write.csv(report, report_path, row.names = FALSE)

summary_wide <- report[report$method == "chosen", c("celltype", "n_cells", "n_pcs", "dims")]
summary_path <- file.path(path.expand(fig_root), "pc_selection_summary_chosen.csv")
write.csv(summary_wide, summary_path, row.names = FALSE)

cat("\n=== Combined PC selection report ===\n")
print(summary_wide)
cat("\nFull report:", report_path, "\n")
cat("Summary (chosen dims):", summary_path, "\n")
cat("Figures root:", path.expand(fig_root), "\n")
cat("RDS per celltype:", path.expand(rds_dir), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_run_umap_wang_subtypes_tme_atlas_by_celltype.sessionInfo.txt"))
})
