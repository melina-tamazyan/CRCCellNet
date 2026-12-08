suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

source(path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R")))

crc_base <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_in   <- file.path(crc_base, "data", "rds",
                      "wang_subtypes_tme_atlas_by_celltype",
                      "Tumor_Epithelial_annotated.rds")
out_dir  <- file.path(crc_base, "results", "figures", "epi_trajectory")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

EPI_PALETTE <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)

# ── 1. Install CytoTRACE2 if needed ──────────────────────────────────────────
if (!requireNamespace("CytoTRACE2", quietly = TRUE)) {
  cat("Installing CytoTRACE2 from GitHub ...\n")
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", quiet = TRUE)
  remotes::install_github("digitalcytometry/cytotrace2",
                          subdir  = "cytotrace2_r",
                          upgrade = "never",
                          quiet   = FALSE)
}
suppressPackageStartupMessages(library(CytoTRACE2))

# ── 2. Load epithelial object ─────────────────────────────────────────────────
cat("Loading Tumor_Epithelial_annotated.rds ...\n")
ep <- readRDS(rds_in)
DefaultAssay(ep) <- "RNA"
ep$epi_subtype_named <- factor(as.character(ep$epi_subtype_named),
                               levels = names(EPI_PALETTE))
cat("Cells:", ncol(ep), "\n")
print(table(ep$epi_subtype_named))

# ── 3. Re-run PCA → neighbours → clusters (dims=1:15, res=0.05) → UMAP ───────
cat("Re-running PCA + clustering (dims=1:15, res=0.05) + UMAP ...\n")
ep <- NormalizeData(ep, verbose = FALSE)
ep <- FindVariableFeatures(ep, nfeatures = 2000, verbose = FALSE)
ep <- ScaleData(ep, features = VariableFeatures(ep), verbose = FALSE)
ep <- RunPCA(ep, npcs = 20, verbose = FALSE)
ep <- FindNeighbors(ep, dims = 1:15, reduction = "pca", verbose = FALSE)
ep <- FindClusters(ep, resolution = 0.05, verbose = FALSE)
ep <- RunUMAP(ep, dims = 1:15, verbose = FALSE)
cat("Clusters found:", length(unique(Idents(ep))), "\n")
cat("Cluster sizes:\n"); print(table(Idents(ep)))

# ── 4. Base UMAP plots (subtype + cluster) ───────────────────────────────────
p_sub <- DimPlot(ep, reduction = "umap", group.by = "epi_subtype_named",
                 cols = EPI_PALETTE, label = TRUE, repel = TRUE,
                 label.size = 3, pt.size = 1.5) +
  ggtitle("Epi — subtype") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_cl <- DimPlot(ep, reduction = "umap", group.by = "seurat_clusters",
                label = TRUE, repel = TRUE, pt.size = 1.5) +
  ggtitle("Epi — clusters (res=0.05)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_base <- p_cl | p_sub
ggsave(file.path(out_dir, "epi_umap_base.png"),  p_base, width = 16, height = 7, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "epi_umap_base.pdf"),  p_base, width = 16, height = 7, bg = "white")
cat("Saved epi_umap_base\n")

# ── 5. CytoTRACE 2 ───────────────────────────────────────────────────────────
cat("Running CytoTRACE 2 (may take 10-30 min)...\n")
expr <- as.data.frame(as.matrix(GetAssayData(ep, assay = "RNA", layer = "counts")))
cat("  Input:", nrow(expr), "genes x", ncol(expr), "cells\n")

cytotrace2_result <- cytotrace2(expr, species = "human")

annotation <- data.frame(Phenotype = as.character(ep$epi_subtype_named))
rownames(annotation) <- colnames(ep)

ct_plots <- plotData(
  cytotrace2_result = cytotrace2_result,
  annotation        = annotation,
  expression_data   = expr
)

for (nm in names(ct_plots)) {
  p <- ct_plots[[nm]]
  if (inherits(p, "ggplot")) {
    ggsave(file.path(out_dir, paste0("cytotrace2_", nm, ".png")), p, width = 10, height = 8, dpi = 150)
    ggsave(file.path(out_dir, paste0("cytotrace2_", nm, ".pdf")), p, width = 10, height = 8)
  }
}

# Merge scores into Seurat object
ct_mat <- cytotrace2_result[match(colnames(ep), rownames(cytotrace2_result)), , drop = FALSE]
ep$CytoTRACE2_Score    <- ct_mat$CytoTRACE2_Score
ep$CytoTRACE2_Potency  <- ct_mat$CytoTRACE2_Potency
ep$CytoTRACE2_Relative <- ct_mat$CytoTRACE2_Relative

# UMAP coloured by CytoTRACE2 score on our new embedding
p_ct_umap <- FeaturePlot(ep, features = "CytoTRACE2_Score", reduction = "umap",
                         pt.size = 1.5, order = TRUE) +
  scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdBu"))) +
  ggtitle("CytoTRACE 2 — potency score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, "epi_umap_cytotrace2_score.png"), p_ct_umap, width = 8, height = 7, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "epi_umap_cytotrace2_score.pdf"), p_ct_umap, width = 8, height = 7, bg = "white")

# Potency boxplot ordered by median score
box_df <- data.frame(
  Subtype = factor(as.character(ep$epi_subtype_named), levels = names(EPI_PALETTE)),
  Score   = ep$CytoTRACE2_Score
)
med_order <- names(sort(tapply(box_df$Score, box_df$Subtype, median, na.rm = TRUE), decreasing = TRUE))
box_df$Subtype <- factor(box_df$Subtype, levels = med_order)

p_box <- ggplot(box_df, aes(x = Subtype, y = Score, fill = Subtype)) +
  geom_jitter(width = 0.15, size = 0.15, alpha = 0.35, color = "grey40") +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = "white", alpha = 0.7, color = "black") +
  scale_fill_manual(values = EPI_PALETTE, na.value = "grey80") +
  scale_y_continuous(
    name = "Potency score", limits = c(0, 1), breaks = seq(0, 1, 0.2),
    sec.axis = sec_axis(~., breaks = c(0.05, 0.15, 0.3, 0.5, 0.7, 0.9),
      labels = c("Differentiated","Unipotent","Oligopotent","Multipotent","Pluripotent","Totipotent"))
  ) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, face = "bold"),
        legend.position = "none") +
  labs(x = NULL)
ggsave(file.path(out_dir, "epi_boxplot_cytotrace2.png"), p_box, width = 8, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "epi_boxplot_cytotrace2.pdf"), p_box, width = 8, height = 6, bg = "white")
cat("Saved CytoTRACE2 plots\n")

write.csv(cytotrace2_result, file.path(out_dir, "cytotrace2_result.csv"))

# ── 6. Save CytoTRACE2 Seurat object ─────────────────────────────────────────
rds_ct2 <- file.path(crc_base, "data", "rds",
                     "wang_subtypes_tme_atlas_by_celltype",
                     "Tumor_Epithelial_cytotrace2.rds")
saveRDS(ep, rds_ct2)
cat("Saved CytoTRACE2 object:", rds_ct2, "\n")

# ── 7. Monocle 3 ─────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(monocle3)
  library(SeuratWrappers)
})
cat("Running Monocle 3 ...\n")

cds <- as.cell_data_set(ep)
fData(cds)$gene_short_name <- rownames(fData(cds))

cat("  Clustering cells for partitions ...\n")
cds <- cluster_cells(cds, resolution = 1e-3)

# Force single partition to connect all subtypes in one graph
cds@clusters$UMAP$partitions <- setNames(
  rep(factor(1), ncol(cds)), colnames(cds))
cds@clusters$UMAP$clusters   <- setNames(
  as.character(ep$epi_subtype_named), colnames(ep))

cat("  Learning trajectory graph ...\n")
cds <- learn_graph(cds, use_partition = FALSE, verbose = FALSE)

# Root = Epi Stem-like KRT4+ (highest potency)
root_cells <- which(colData(cds)$epi_subtype_named == "Epi Stem-like KRT4+")
closest_v  <- as.matrix(cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex)
root_node  <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
  as.numeric(names(which.max(table(closest_v[root_cells, ]))))]
cat("  Root node:", root_node, "\n")
cds <- order_cells(cds, root_pr_nodes = root_node)
cat("  Pseudotime range:", round(min(pseudotime(cds)), 2),
    "-", round(max(pseudotime(cds)[is.finite(pseudotime(cds))]), 2), "\n")

# Add pseudotime to Seurat
ep$pseudotime <- pseudotime(cds)[colnames(ep)]

saveRDS(cds, file.path(out_dir, "monocle3_cds.rds"))
cat("  Saved monocle3_cds.rds\n")

# ── 8. Monocle 3 plots ────────────────────────────────────────────────────────
cat("Generating Monocle 3 plots ...\n")

p_pseudo <- plot_cells(cds,
  color_cells_by = "pseudotime", label_cell_groups = FALSE,
  label_leaves = TRUE, label_branch_points = TRUE,
  graph_label_size = 3, cell_size = 0.6,
  trajectory_graph_color = "black", trajectory_graph_segment_size = 0.6) +
  scale_color_viridis_c(option = "C", name = "Pseudotime") +
  ggtitle("Tumor epithelial — pseudotime") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_traj <- plot_cells(cds,
  color_cells_by = "epi_subtype_named", label_cell_groups = FALSE,
  label_leaves = FALSE, label_branch_points = FALSE,
  cell_size = 0.6,
  trajectory_graph_color = "grey30", trajectory_graph_segment_size = 0.5) +
  scale_color_manual(values = EPI_PALETTE, name = "Subtype") +
  ggtitle("Tumor epithelial — subtype + trajectory") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

p_monocle_panel <- p_traj | p_pseudo
ggsave(file.path(out_dir, "monocle3_umap_pseudotime.png"),       p_pseudo,       width = 7,  height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "monocle3_umap_pseudotime.pdf"),       p_pseudo,       width = 7,  height = 6, bg = "white")
ggsave(file.path(out_dir, "monocle3_umap_subtype_trajectory.png"), p_traj,       width = 8,  height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "monocle3_umap_subtype_trajectory.pdf"), p_traj,       width = 8,  height = 6, bg = "white")
ggsave(file.path(out_dir, "monocle3_umap_panel.png"),              p_monocle_panel, width = 14, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "monocle3_umap_panel.pdf"),              p_monocle_panel, width = 14, height = 6, bg = "white")

# Pseudotime violin per subtype
pt_df <- data.frame(
  pseudotime  = pseudotime(cds),
  epi_subtype = factor(as.character(colData(cds)$epi_subtype_named), levels = names(EPI_PALETTE))
)
pt_df <- pt_df[is.finite(pt_df$pseudotime), ]

p_vln <- ggplot(pt_df, aes(x = epi_subtype, y = pseudotime, fill = epi_subtype)) +
  geom_violin(trim = FALSE, alpha = 0.85, color = NA) +
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", alpha = 0.7) +
  scale_fill_manual(values = EPI_PALETTE) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "none") +
  labs(x = NULL, y = "Pseudotime", title = "Pseudotime by epithelial state") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out_dir, "monocle3_violin_pseudotime.png"), p_vln, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "monocle3_violin_pseudotime.pdf"), p_vln, width = 8, height = 5, bg = "white")

write.csv(pt_df, file.path(out_dir, "monocle3_pseudotime_per_cell.csv"), row.names = TRUE)

# ── 9. Combined summary panel (subtype + CytoTRACE2 + pseudotime) ────────────
p_summary <- (p_sub | p_ct_umap | p_pseudo) +
  plot_annotation(
    title = "Tumor epithelial — subtype / potency / pseudotime",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))
  )
ggsave(file.path(out_dir, "epi_summary_panel.png"), p_summary, width = 21, height = 7, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "epi_summary_panel.pdf"), p_summary, width = 21, height = 7, bg = "white")
cat("Saved epi_summary_panel\n")

# Save final Seurat with pseudotime
saveRDS(ep, file.path(crc_base, "data", "rds",
                      "wang_subtypes_tme_atlas_by_celltype",
                      "Tumor_Epithelial_cytotrace2.rds"))

cat("\nDone. Outputs in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "15_epi_trajectory_cytotrace2_monocle3.sessionInfo.txt"))
})
