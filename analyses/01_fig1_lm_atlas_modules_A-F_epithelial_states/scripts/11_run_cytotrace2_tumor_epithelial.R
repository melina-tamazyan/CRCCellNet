# CytoTRACE 2 on tumor epithelial cells + potency score boxplot (thesis style).

library(Seurat)
library(ggplot2)

if (!requireNamespace("CytoTRACE2", quietly = TRUE)) {
  if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools", repos = "https://cloud.r-project.org", quiet = TRUE)
  }
  message("Installing CytoTRACE2 from GitHub (may take several minutes)...")
  devtools::install_github("digitalcytometry/cytotrace2", subdir = "cytotrace2_r", upgrade = "never")
}
library(CytoTRACE2)

rds_in  <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_annotated.rds")
rds_out <- file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_cytotrace2.rds")
fig_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results/figures/epithelial/cytotrace2")
dir.create(path.expand(fig_dir), recursive = TRUE, showWarnings = FALSE)

ep <- readRDS(path.expand(rds_in))
DefaultAssay(ep) <- "RNA"

# Raw counts required by CytoTRACE 2
expr <- as.data.frame(as.matrix(GetAssayData(ep, assay = "RNA", layer = "counts")))
cat("Expression matrix:", nrow(expr), "genes x", ncol(expr), "cells\n")

cat("Running CytoTRACE 2 (this may take 10-30+ min for ~18k cells)...\n")
cytotrace2_result <- cytotrace2(expr, species = "human")

# Phenotype = cluster ID (matches previous 0/1/2/3 style plots)
pheno_col <- "epi_subtype_named"
annotation <- data.frame(Phenotype = as.character(ep@meta.data[[pheno_col]]))
rownames(annotation) <- colnames(ep)

plots <- plotData(
  cytotrace2_result = cytotrace2_result,
  annotation = annotation,
  expression_data = expr
)

# Save official CytoTRACE2 plots
for (nm in names(plots)) {
  p <- plots[[nm]]
  if (inherits(p, "ggplot")) {
    ggsave(file.path(fig_dir, paste0(nm, ".png")), p, width = 10, height = 8, dpi = 150)
    ggsave(file.path(fig_dir, paste0(nm, ".pdf")), p, width = 10, height = 8)
  }
}

# Merge scores into Seurat object
ct <- cytotrace2_result[match(colnames(ep), rownames(cytotrace2_result)), , drop = FALSE]
ep$CytoTRACE2_Score <- ct$CytoTRACE2_Score
ep$CytoTRACE2_Potency <- ct$CytoTRACE2_Potency
ep$CytoTRACE2_Relative <- ct$CytoTRACE2_Relative
ep$stemness_score <- ep$CytoTRACE2_Score

write.csv(cytotrace2_result, file.path(fig_dir, "cytotrace2_result.csv"))
write.csv(ct, file.path(fig_dir, "cytotrace2_result_matched_cells.csv"))

# Custom boxplot with potency axis labels (like CytoTRACE 2 web / previous analysis)
cluster_palette <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)
box_df <- data.frame(
  Phenotype = factor(as.character(ep$epi_subtype_named)),
  Potency_score = ep$CytoTRACE2_Score
)
# Order clusters by median potency (CytoTRACE 2 convention)
med <- tapply(box_df$Potency_score, box_df$Phenotype, median, na.rm = TRUE)
box_df$Phenotype <- factor(box_df$Phenotype, levels = names(sort(med, decreasing = TRUE)))

p_potency <- ggplot(box_df, aes(x = Phenotype, y = Potency_score, fill = Phenotype)) +
  geom_jitter(width = 0.15, size = 0.15, alpha = 0.4) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = "white", alpha = 0.7, color = "black") +
  scale_fill_manual(values = cluster_palette, na.value = "grey80") +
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
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 12, face = "bold"),
    legend.position = "none"
  )

ggsave(file.path(fig_dir, "boxplot_potency_score_by_cluster.png"), p_potency, width = 8, height = 7, dpi = 150)
ggsave(file.path(fig_dir, "boxplot_potency_score_by_cluster.pdf"), p_potency, width = 8, height = 7)

# UMAP with CytoTRACE2 score on existing embedding
if ("umap" %in% Reductions(ep)) {
  umap_emb <- Embeddings(ep, "umap")
  if (!is.null(plots$CytoTRACE2_Potency_UMAP)) {
    plots$CytoTRACE2_Potency_UMAP[[1]]$data$umap_1 <- umap_emb[rownames(plots$CytoTRACE2_Potency_UMAP[[1]]$data), 1]
    plots$CytoTRACE2_Potency_UMAP[[1]]$data$umap_2 <- umap_emb[rownames(plots$CytoTRACE2_Potency_UMAP[[1]]$data), 2]
    ggsave(
      file.path(fig_dir, "CytoTRACE2_Potency_UMAP_projected.png"),
      plots$CytoTRACE2_Potency_UMAP[[1]], width = 10, height = 8, dpi = 150
    )
  }
  p_umap <- FeaturePlot(ep, features = "CytoTRACE2_Score", pt.size = 0.5, order = TRUE) +
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdBu"))) +
    ggtitle("CytoTRACE 2 potency score")
  ggsave(file.path(fig_dir, "umap_cytotrace2_potency_score.png"), p_umap, width = 10, height = 8, dpi = 150)
}

saveRDS(ep, path.expand(rds_out))
cat("CytoTRACE 2 complete.\n")
cat("RDS:", path.expand(rds_out), "\n")
cat("Figures:", path.expand(fig_dir), "\n")
if (!is.null(plots$CytoTRACE2_Boxplot_byPheno)) {
  cat("Official boxplot: CytoTRACE2_Boxplot_byPheno.png\n")
}

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "11_run_cytotrace2_tumor_epithelial.sessionInfo.txt"))
})
