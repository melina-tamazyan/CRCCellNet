suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

# ── CytoTRACE v1 implementation (Gulati et al. 2020 Science) ─────────────────
# Algorithm: gene count score (GCS) smoothed via KNN in PCA space.
# mat      : genes x cells, normalized log counts
# k        : neighbours for KNN smoothing
# n_genes  : number of top GCS-correlated genes to use
run_cytotrace1 <- function(mat, k = 10, n_genes = 200, seed = 42) {
  cat("  Step 1: gene count score ...\n")
  nGenes <- colSums(mat > 0)

  cat("  Step 2: Spearman correlations (slow) ...\n")
  # Rank-transform cells (columns) once to speed up correlation
  mat_rank <- apply(mat, 2, rank)
  nG_rank  <- rank(nGenes)
  # Pearson on ranks == Spearman; use vectorised crossprod
  n <- ncol(mat)
  cors <- as.vector(
    (crossprod(t(mat_rank), nG_rank) / n -
       rowMeans(mat_rank) * mean(nG_rank)) /
      (apply(mat_rank, 1, sd) * sd(nG_rank))
  )
  names(cors) <- rownames(mat)
  cors[is.na(cors)] <- 0

  cat("  Step 3: top", n_genes, "GCS-correlated genes ...\n")
  gcs_genes <- names(sort(cors, decreasing = TRUE))[seq_len(n_genes)]

  cat("  Step 4: raw CytoTRACE score ...\n")
  ct_raw <- colMeans(mat[gcs_genes, , drop = FALSE])

  cat("  Step 5: KNN smoothing (k=", k, ") ...\n")
  # Use PCA embeddings if available, else top-gene expression matrix
  if (!requireNamespace("RANN", quietly = TRUE))
    install.packages("RANN", repos = "https://cloud.r-project.org", quiet = TRUE)
  library(RANN)

  # Build KNN from expression of gcs_genes (cells x genes)
  emb <- t(mat[gcs_genes, , drop = FALSE])
  nn  <- RANN::nn2(emb, k = k + 1)$nn.idx  # k+1 includes self
  ct_smooth <- vapply(seq_len(nrow(nn)), function(i) {
    mean(ct_raw[nn[i, -1]])  # exclude self (column 1)
  }, numeric(1))
  names(ct_smooth) <- colnames(mat)

  cat("  Step 6: normalise to [0, 1] ...\n")
  rng <- range(ct_smooth, na.rm = TRUE)
  ct_norm <- (ct_smooth - rng[1]) / (rng[2] - rng[1])

  list(
    CytoTRACE = ct_norm,
    GCS_raw   = ct_raw,
    nGenes    = nGenes,
    gcsGenes  = gcs_genes
  )
}

crc_base <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_in   <- file.path(crc_base, "data", "rds",
                      "wang_subtypes_tme_atlas_by_celltype",
                      "Tumor_Epithelial_annotated.rds")
rds_out  <- file.path(crc_base, "data", "rds",
                      "wang_subtypes_tme_atlas_by_celltype",
                      "Tumor_Epithelial_cytotrace1.rds")
fig_dir  <- file.path(crc_base, "results", "figures", "epithelial", "cytotrace1")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cluster_palette <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)

cat("Loading Tumor_Epithelial_annotated.rds ...\n")
ep <- readRDS(rds_in)
DefaultAssay(ep) <- "RNA"
cat("  Cells:", ncol(ep), "| Genes:", nrow(ep), "\n")

# CytoTRACE v1 requires a genes x cells matrix of normalised counts
mat <- as.matrix(GetAssayData(ep, assay = "RNA", layer = "data"))
cat("  Matrix size:", nrow(mat), "x", ncol(mat), "\n")

cat("Running CytoTRACE v1 (single core, ~5-15 min) ...\n")
ct_result <- run_cytotrace1(mat, k = 10, n_genes = 200)

# ct_result$CytoTRACE: named vector, 0=differentiated 1=undifferentiated
scores <- ct_result$CytoTRACE[colnames(ep)]
ep$CytoTRACE1_Score <- scores
cat("  Score range:", round(min(scores, na.rm = TRUE), 3),
    "-", round(max(scores, na.rm = TRUE), 3), "\n")

# ── Boxplot ───────────────────────────────────────────────────────────────────
box_df <- data.frame(
  Phenotype = factor(as.character(ep$epi_subtype_named)),
  Score     = scores
)
med <- tapply(box_df$Score, box_df$Phenotype, median, na.rm = TRUE)
box_df$Phenotype <- factor(box_df$Phenotype, levels = names(sort(med, decreasing = TRUE)))

p_box <- ggplot(box_df, aes(x = Phenotype, y = Score, fill = Phenotype)) +
  geom_jitter(width = 0.15, size = 0.1, alpha = 0.35) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = "white", alpha = 0.7, color = "black") +
  scale_fill_manual(values = cluster_palette, na.value = "grey80") +
  scale_y_continuous(name = "CytoTRACE score  (0 = differentiated, 1 = stem-like)",
                     limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  theme_classic() +
  theme(axis.text.x     = element_text(angle = 40, hjust = 1, size = 11, face = "bold"),
        legend.position = "none",
        plot.title      = element_text(hjust = 0.5, face = "bold")) +
  ggtitle("CytoTRACE — developmental potency")

ggsave(file.path(fig_dir, "boxplot_cytotrace1_by_subtype.png"),
       p_box, width = 8, height = 6, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "boxplot_cytotrace1_by_subtype.pdf"),
       p_box, width = 8, height = 6)
cat("Saved boxplot\n")

# ── UMAP coloured by CytoTRACE score ─────────────────────────────────────────
p_umap <- FeaturePlot(ep, features = "CytoTRACE1_Score",
                       pt.size = 0.3, order = TRUE, reduction = "umap") +
  scale_color_gradientn(
    colors = rev(RColorBrewer::brewer.pal(11, "RdBu")),
    name   = "CytoTRACE\nscore",
    limits = c(0, 1)
  ) +
  ggtitle("CytoTRACE score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(fig_dir, "umap_cytotrace1_score.png"),
       p_umap, width = 8, height = 7, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "umap_cytotrace1_score.pdf"),
       p_umap, width = 8, height = 7)
cat("Saved UMAP\n")

# ── Violin ────────────────────────────────────────────────────────────────────
p_vln <- ggplot(box_df, aes(x = Phenotype, y = Score, fill = Phenotype)) +
  geom_violin(trim = FALSE, alpha = 0.85, color = NA) +
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", alpha = 0.7) +
  scale_fill_manual(values = cluster_palette) +
  theme_classic(base_size = 11) +
  theme(axis.text.x     = element_text(angle = 40, hjust = 1),
        legend.position = "none",
        plot.title      = element_text(hjust = 0.5, face = "bold")) +
  labs(x = NULL, y = "CytoTRACE score",
       title = "Developmental potency by epithelial state (CytoTRACE)")

ggsave(file.path(fig_dir, "violin_cytotrace1_by_subtype.png"),
       p_vln, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "violin_cytotrace1_by_subtype.pdf"),
       p_vln, width = 8, height = 5)
cat("Saved violin\n")

# ── Save scores CSV ───────────────────────────────────────────────────────────
score_df <- data.frame(
  cell      = colnames(ep),
  subtype   = as.character(ep$epi_subtype_named),
  cytotrace = scores,
  nGenes    = ct_result$nGenes[colnames(ep)],
  row.names = NULL,
  stringsAsFactors = FALSE
)
write.csv(score_df, file.path(fig_dir, "cytotrace1_scores.csv"), row.names = FALSE)
write.csv(data.frame(gene = ct_result$gcsGenes),
          file.path(fig_dir, "cytotrace1_gcsGenes.csv"), row.names = FALSE)
cat("Saved scores CSV\n")

# ── Save updated RDS ──────────────────────────────────────────────────────────
saveRDS(ep, rds_out)
cat("Saved RDS:", rds_out, "\n")

cat("\nDone. Outputs in:\n  ", fig_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "10_run_cytotrace1_tumor_epithelial.sessionInfo.txt"))
})
