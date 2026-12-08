# Violin/boxplot + UMAP for epithelial stemness (CytoTRACE or proxy), thesis style.

library(Seurat)
library(ggplot2)
if (!requireNamespace("ggpubr", quietly = TRUE)) {
  install.packages("ggpubr", repos = "https://cloud.r-project.org", quiet = TRUE)
}
library(ggpubr)

rds_in <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_annotated.rds")
fig_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial/annotation")
dir.create(path.expand(fig_dir), recursive = TRUE, showWarnings = FALSE)

# use the object of the calling script (08_analyze_tumor_epithelial_clusters.R) if there is one
if (!exists("ep", inherits = FALSE)) ep <- readRDS(path.expand(rds_in))
DefaultAssay(ep) <- "RNA"

if (!"stemness_score" %in% colnames(ep@meta.data)) {
  stop("stemness_score not found; run analyze_tumor_epithelial_clusters.R first.")
}
if (!"epi_subtype_named" %in% colnames(ep@meta.data)) {
  ep$epi_subtype_named <- paste0("Cluster ", ep$cluster_new)
}

score_col <- "stemness_score"
score_label <- if (any(is.finite(ep$CytoTRACE))) "CytoTRACE" else "Stemness score"

epi_palette <- c(
  "Epi Stem-like DKK4+" = "#FDBF6F",
  "Epi Progenitor ECM1+" = "#5549A1",
  "Epi Metabolic ISG15+" = "#A60644",
  "Epi Invasive CXCL8+" = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3",
  "Epi Hepatocyte-like FGG+" = "#E78AC3"
)

present <- unique(as.character(ep$epi_subtype_named))
target_order <- c(
  "Epi Stem-like DKK4+",
  "Epi Progenitor ECM1+",
  "Epi Metabolic ISG15+",
  "Epi Invasive CXCL8+",
  "Epi Hepatocyte-like ALB+",
  "Epi Hepatocyte-like FGG+"
)
target_order <- intersect(target_order, present)
extra <- setdiff(present, target_order)
target_order <- c(target_order, extra)

boxplot_data <- data.frame(
  subtype = factor(as.character(ep$epi_subtype_named), levels = target_order),
  score = as.numeric(ep@meta.data[[score_col]])
)

stem_label <- "Epi Stem-like DKK4+"
comparisons <- list()
if (stem_label %in% present) {
  others <- setdiff(target_order, stem_label)
  comparisons <- lapply(others, function(x) c(stem_label, x))
  names(comparisons) <- NULL
}

p_box <- ggplot(boxplot_data, aes(x = subtype, y = score, fill = subtype)) +
  geom_violin(trim = FALSE, alpha = 1, color = NA) +
  geom_boxplot(
    width = 0.3, outlier.shape = NA,
    color = "black", fill = "white", alpha = 0.5
  ) +
  scale_fill_manual(values = epi_palette, drop = FALSE) +
  labs(x = NULL, y = score_label, title = paste0(score_label, " by epithelial state")) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, face = "bold"),
    legend.position = "none"
  )

if (length(comparisons) > 0) {
  p_box <- p_box +
    stat_compare_means(
      comparisons = comparisons,
      label = "p.signif",
      method = "wilcox.test"
    )
}

ggsave(
  file.path(fig_dir, "boxplot_cytotrace_stemness.png"),
  p_box, width = 11, height = 7, dpi = 150
)
ggsave(
  file.path(fig_dir, "boxplot_cytotrace_stemness.pdf"),
  p_box, width = 11, height = 7
)

cols_use <- epi_palette[intersect(names(epi_palette), target_order)]
if (length(extra) > 0) {
  extra_cols <- setNames(
    colorRampPalette(c("#CCCCCC", "#666666"))(length(extra)),
    extra
  )
  cols_use <- c(cols_use, extra_cols)
}

p_umap_subtype <- DimPlot(
  ep, reduction = "umap", group.by = "epi_subtype_named",
  cols = cols_use, pt.size = 1.5, label = TRUE, repel = TRUE
) + ggtitle("Epithelial subtypes (new UMAP clustering)")

ggsave(file.path(fig_dir, "umap_epi_subtype_named_thesis.png"), p_umap_subtype, width = 10, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_epi_subtype_named_thesis.pdf"), p_umap_subtype, width = 10, height = 8)

p_umap_stem <- FeaturePlot(
  ep, features = score_col, pt.size = 1.5, order = TRUE
) +
  scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdBu"))) +
  ggtitle(paste0(score_label, " on UMAP"))

ggsave(file.path(fig_dir, "umap_cytotrace_stemness_thesis.png"), p_umap_stem, width = 10, height = 8, dpi = 150)
ggsave(file.path(fig_dir, "umap_cytotrace_stemness_thesis.pdf"), p_umap_stem, width = 10, height = 8)

cat("Saved:\n")
cat(" ", file.path(fig_dir, "boxplot_cytotrace_stemness.png"), "\n")
cat(" ", file.path(fig_dir, "umap_epi_subtype_named_thesis.png"), "\n")
cat(" ", file.path(fig_dir, "umap_cytotrace_stemness_thesis.png"), "\n")
