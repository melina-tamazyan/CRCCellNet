# CytoTRACE 2 potency boxplot + UMAP (uses package if installed, else saved wang_ep_cyto2.csv).

library(Seurat)
library(ggplot2)

fig_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial/cytotrace2")
rds_in <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_annotated.rds")
rds_out <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_cytotrace2.rds")
cyto_csv <- file.path(Sys.getenv("CRC_ROOT", "."), "data/csv/wang_ep_cyto2.csv")
dir.create(path.expand(fig_dir), recursive = TRUE, showWarnings = FALSE)

ep <- readRDS(path.expand(rds_in))
DefaultAssay(ep) <- "RNA"

run_cytotrace2_fresh <- function() {
  if (!requireNamespace("CytoTRACE2", quietly = TRUE)) {
    return(NULL)
  }
  library(CytoTRACE2)
  expr <- as.data.frame(as.matrix(GetAssayData(ep, assay = "RNA", layer = "counts")))
  cat("Running CytoTRACE 2 on", ncol(expr), "cells...\n")
  res <- cytotrace2(expr, species = "human")
  res
}

cyto <- run_cytotrace2_fresh()
if (is.null(cyto)) {
  cat("CytoTRACE2 not installed; loading prior results:", cyto_csv, "\n")
  cyto <- read.csv(path.expand(cyto_csv), row.names = 1, check.names = FALSE)
}

cells <- intersect(colnames(ep), rownames(cyto))
if (length(cells) < 1000) {
  stop("Too few overlapping cells between Seurat object and CytoTRACE2 results.")
}
cat("Matched cells:", length(cells), "/", ncol(ep), "\n")

cyto <- cyto[cells, , drop = FALSE]
ep <- subset(ep, cells = cells)

ep$CytoTRACE2_Score <- cyto$CytoTRACE2_Score
ep$CytoTRACE2_Potency <- cyto$CytoTRACE2_Potency
if ("CytoTRACE2_Relative" %in% colnames(cyto)) {
  ep$CytoTRACE2_Relative <- cyto$CytoTRACE2_Relative
}
ep$stemness_score <- ep$CytoTRACE2_Score

pheno_col <- "cluster_new"
if (!pheno_col %in% colnames(ep@meta.data)) {
  pheno_col <- "epi_subtype_named"
}

box_df <- data.frame(
  Phenotype = as.character(ep@meta.data[[pheno_col]]),
  Potency_score = ep$CytoTRACE2_Score
)
cluster_levels <- sort(unique(as.character(box_df$Phenotype)))
box_df$Phenotype <- factor(box_df$Phenotype, levels = cluster_levels)
cat("Plotting all clusters:", paste(cluster_levels, collapse = ", "), "\n")
print(table(box_df$Phenotype))

cluster_palette <- c(
  "0" = "#FFF2AE", "1" = "#FDBF6F", "2" = "#B2DF8A", "3" = "#CAB2D6",
  "4" = "#FB9A99"
)

p_potency <- ggplot(box_df, aes(x = Phenotype, y = Potency_score, fill = Phenotype)) +
  geom_jitter(width = 0.15, size = 0.12, alpha = 0.35) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = "white", alpha = 0.75, color = "black") +
  scale_fill_manual(values = cluster_palette, na.value = "grey70") +
  scale_y_continuous(
    name = "Potency score",
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    sec.axis = sec_axis(
      ~.,
      breaks = c(0.05, 0.15, 0.3, 0.5, 0.7, 0.9),
      labels = c("Differentiated", "Unipotent", "Oligopotent", "Multipotent", "Pluripotent", "Totipotent")
    )
  ) +
  labs(title = "CytoTRACE 2 — potency score by cluster") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 12, face = "bold"),
    legend.position = "none"
  )

ggsave(file.path(fig_dir, "boxplot_potency_score_by_cluster.png"), p_potency, width = 9, height = 7, dpi = 150)
ggsave(file.path(fig_dir, "boxplot_potency_score_by_cluster.pdf"), p_potency, width = 9, height = 7)

if ("umap" %in% Reductions(ep)) {
  p_umap <- FeaturePlot(ep, features = "CytoTRACE2_Score", pt.size = 0.5, order = TRUE) +
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdBu"))) +
    ggtitle("CytoTRACE 2 potency score on UMAP")
  ggsave(file.path(fig_dir, "umap_cytotrace2_potency_score.png"), p_umap, width = 10, height = 8, dpi = 150)
}

if (requireNamespace("CytoTRACE2", quietly = TRUE)) {
  library(CytoTRACE2)
  expr <- as.data.frame(as.matrix(GetAssayData(ep, assay = "RNA", layer = "counts")))
  annotation <- data.frame(Phenotype = as.character(ep@meta.data[[pheno_col]]))
  rownames(annotation) <- colnames(ep)
  plots <- plotData(cytotrace2_result = cyto, annotation = annotation, expression_data = expr)
  if (!is.null(plots$CytoTRACE2_Boxplot_byPheno)) {
    ggsave(file.path(fig_dir, "CytoTRACE2_Boxplot_byPheno.png"), plots$CytoTRACE2_Boxplot_byPheno, width = 8, height = 7, dpi = 150)
  }
}

write.csv(cyto, file.path(fig_dir, "cytotrace2_scores_used.csv"))
saveRDS(ep, path.expand(rds_out))
cat("Saved:", path.expand(rds_out), "\n")
cat("Boxplot:", file.path(fig_dir, "boxplot_potency_score_by_cluster.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "13_plot_cytotrace2_potency_boxplot.sessionInfo.txt"))
})
