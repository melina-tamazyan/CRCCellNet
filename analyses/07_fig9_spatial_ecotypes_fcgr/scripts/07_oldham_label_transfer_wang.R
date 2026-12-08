#!/usr/bin/env Rscript
# oldham_label_transfer_wang.R
#
# Label transfer: Oldham 2026 mouse myeloid (4 conditions) → Wang CRC human.
# Mouse gene names uppercased to approximate human orthologs.
# Transfers condition labels (ctrl/aFcRIIB/ipi/combo) and prediction scores.
#
# Outputs:
#   wang_umap_condition_transfer.png  — UMAP colored by predicted condition
#                                        (grey = low confidence)
#   wang_umap_condition_scores.png    — 4 panels, one score per condition (RdBu)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

RDBU      <- rev(brewer.pal(11, "RdBu"))
COND_ORDER <- c("ctrl","aFcRIIB","ipi","combo")
COND_COLS  <- c(ctrl="#888888", aFcRIIB="#2166AC", ipi="#E08214", combo="#B2182B")
CONF_THRESHOLD  <- 0.40   # prediction.score.max below this → grey on condition UMAP
anchors_path    <- file.path(rds_dir, "oldham_wang_anchors.rds")
predictions_csv <- file.path(rds_dir, "oldham_wang_predictions.csv")

# ── Load reference: Oldham mouse myeloid ─────────────────────────────────────
cat("Loading Oldham myeloid reference ...\n")
mye <- readRDS(file.path(rds_dir, "oldham_gse335831_myeloid.rds"))
mye$condition <- factor(mye$condition, levels = COND_ORDER)
cat(sprintf("  %d cells | conditions: %s\n",
    ncol(mye), paste(levels(mye$condition), collapse=", ")))

# Convert mouse gene names → human (uppercase)
# Most 1:1 orthologs share the same name; MHC (H2-*) won't match HLA-* but
# all other module genes and the bulk of the transcriptome will overlap.
cat("Converting mouse gene names to uppercase ...\n")
mye_h <- mye
new_names <- toupper(rownames(mye_h))
# De-duplicate: if two mouse genes map to the same uppercase name, keep first
dup_mask <- duplicated(new_names)
cat(sprintf("  %d / %d gene names unique after toupper()\n",
    sum(!dup_mask), length(new_names)))
mye_h <- mye_h[!dup_mask, ]
rownames(mye_h[["RNA"]]) <- toupper(rownames(mye_h[["RNA"]]))

mye_h <- NormalizeData(mye_h, verbose = FALSE)
mye_h <- FindVariableFeatures(mye_h, nfeatures = 2000, verbose = FALSE)
mye_h <- ScaleData(mye_h, verbose = FALSE)
mye_h <- RunPCA(mye_h, npcs = 30, verbose = FALSE)

# ── Load query: Wang CRC ──────────────────────────────────────────────────────
cat("Loading Wang CRC query ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
DefaultAssay(sc) <- "RNA"

# Shared genes between reference (uppercased mouse) and human Wang
shared <- intersect(rownames(mye_h), rownames(sc))
cat(sprintf("  Shared genes after name conversion: %d\n", length(shared)))

# ── Find transfer anchors (cached) ───────────────────────────────────────────
if (file.exists(anchors_path)) {
  cat("Loading cached anchors ...\n")
  anchors <- readRDS(anchors_path)
  cat(sprintf("  %d anchors\n", nrow(anchors@anchors)))
} else {
  cat("Finding transfer anchors (this takes ~5 min) ...\n")
  anchors <- FindTransferAnchors(
    reference            = mye_h,
    query                = sc,
    features             = shared,
    dims                 = 1:30,
    reduction            = "pcaproject",
    normalization.method = "LogNormalize",
    verbose              = FALSE
  )
  cat(sprintf("  %d anchors found\n", nrow(anchors@anchors)))
  saveRDS(anchors, anchors_path)
  cat("  Cached: oldham_wang_anchors.rds\n")
}

# ── Transfer condition labels ─────────────────────────────────────────────────
cat("Transferring condition labels ...\n")
predictions <- TransferData(
  anchorset = anchors,
  refdata   = mye_h$condition,
  dims      = 1:30,
  verbose   = FALSE
)
sc <- AddMetaData(sc, metadata = predictions)

# Save predictions as CSV for downstream scripts
write.csv(predictions, predictions_csv, row.names = TRUE)
cat("  Saved: oldham_wang_predictions.csv\n")

# Summary
cat("Prediction distribution:\n")
print(table(sc$predicted.id))
cat(sprintf("  Median max score: %.3f\n", median(sc$prediction.score.max, na.rm=TRUE)))
cat(sprintf("  Cells >= %.2f confidence: %d / %d\n",
    CONF_THRESHOLD,
    sum(sc$prediction.score.max >= CONF_THRESHOLD, na.rm=TRUE),
    ncol(sc)))

# ── UMAP coordinates ──────────────────────────────────────────────────────────
umap_df <- as.data.frame(Embeddings(sc, "umap"))
colnames(umap_df) <- c("UMAP_1","UMAP_2")
umap_df$pred_id    <- sc$predicted.id
umap_df$conf       <- sc$prediction.score.max
umap_df$high_conf  <- umap_df$conf >= CONF_THRESHOLD

# ── Plot 1: condition UMAP (grey = low confidence) ───────────────────────────
cat("Plotting condition UMAP ...\n")

# Low-confidence cells in grey, high-confidence colored by predicted condition
df_lo <- umap_df[!umap_df$high_conf, ]
df_hi <- umap_df[ umap_df$high_conf, ]
df_hi$color <- COND_COLS[df_hi$pred_id]

p_cond <- ggplot() +
  geom_point(data = df_lo, aes(UMAP_1, UMAP_2),
             color = "grey88", size = 0.4, shape = 16) +
  geom_point(data = df_hi, aes(UMAP_1, UMAP_2, color = pred_id),
             size = 0.8, shape = 16, alpha = 0.7) +
  scale_color_manual(values = COND_COLS, name = "Predicted\ncondition") +
  guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  labs(
    title    = "Wang CRC — predicted Oldham treatment condition",
    subtitle = sprintf("Label transfer from mouse myeloid reference (Oldham 2026)\nGrey = prediction score < %.2f  |  %d / %d cells labeled",
                       CONF_THRESHOLD,
                       sum(umap_df$high_conf), nrow(umap_df))
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey45"),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "wang_umap_condition_transfer.png"),
       p_cond, width = 10, height = 7, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "wang_umap_condition_transfer.pdf"),
       p_cond, width = 10, height = 7, bg = "white")
cat("  Saved: wang_umap_condition_transfer.{png,pdf}\n")

# ── Plot 2: per-condition score panels (RdBu, full UMAP) ─────────────────────
cat("Plotting per-condition score panels ...\n")

score_panels <- lapply(COND_ORDER, function(cond) {
  score_col <- paste0("prediction.score.", cond)
  scores    <- sc@meta.data[[score_col]]
  lim       <- quantile(scores, 0.99, na.rm = TRUE)

  df        <- umap_df
  df$score  <- scores
  df        <- df[order(df$score), ]

  ggplot(df, aes(UMAP_1, UMAP_2, color = score)) +
    geom_point(size = 1.5, stroke = 0, shape = 16) +
    scale_color_gradientn(
      colors = RDBU,
      limits = c(0, lim),
      oob    = scales::squish,
      name   = "Score"
    ) +
    labs(
      title    = cond,
      subtitle = sprintf("median = %.3f", median(scores, na.rm=TRUE))
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title        = element_text(face = "bold", hjust = 0.5, size = 13,
                                       color = COND_COLS[cond]),
      plot.subtitle     = element_text(hjust = 0.5, size = 8, color = "grey45"),
      legend.position   = "right",
      legend.key.height = unit(0.5, "cm"),
      legend.text       = element_text(size = 8)
    )
})

panel_scores <- wrap_plots(score_panels, nrow = 1) +
  plot_annotation(
    title    = "Wang CRC — Oldham condition prediction scores (label transfer)",
    subtitle = "Each panel = probability of resembling that mouse treatment condition",
    theme    = theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey45")
    )
  )

ggsave(file.path(out_dir, "wang_umap_condition_scores.png"),
       panel_scores, width = 22, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "wang_umap_condition_scores.pdf"),
       panel_scores, width = 22, height = 6, bg = "white")
cat("  Saved: wang_umap_condition_scores.{png,pdf}\n")

cat("\nDone. Outputs in:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_oldham_label_transfer_wang.sessionInfo.txt"))
})
