# Monocle 3 pseudotime trajectory for Tumor Epithelial subclusters.
# Root: Epi Stem-like KRT4+ (highest CytoTRACE2 potency).
# Outputs UMAP coloured by pseudotime and by subtype, with trajectory overlay.

suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(SeuratWrappers)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

# ── Paths ────────────────────────────────────────────────────────────────────
crc_base  <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_dir   <- file.path(crc_base, "data", "rds", "wang_subtypes_tme_atlas_by_celltype")
out_dir   <- file.path(crc_base, "results", "figures", "epithelial", "monocle3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

EPI_PALETTE <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)

# ── 1. Load Seurat object ────────────────────────────────────────────────────
cat("Loading Tumor_Epithelial_annotated.rds ...\n")
seu <- readRDS(file.path(rds_dir, "Tumor_Epithelial_annotated.rds"))
DefaultAssay(seu) <- "RNA"

# Ensure subtype factor order
seu$epi_subtype_named <- factor(seu$epi_subtype_named, levels = names(EPI_PALETTE))
cat("Cells per subtype:\n"); print(table(seu$epi_subtype_named))

# ── 2. Convert to Monocle3 CellDataSet (transfers UMAP from Seurat) ──────────
cat("Converting to CellDataSet ...\n")
cds <- as.cell_data_set(seu)

# Transfer gene names to feature data (required by monocle3)
fData(cds)$gene_short_name <- rownames(fData(cds))

# ── 3. Cluster cells (use existing Seurat clusters to guide partitions) ───────
cat("Clustering cells for graph ...\n")
cds <- cluster_cells(cds, resolution = 1e-3)

# Force single partition so learn_graph connects all subtypes
colData(cds)$monocle_partition <- factor(1)
recreate_partition <- c(rep(1, length(cds@colData@rownames)))
names(recreate_partition) <- cds@colData@rownames
cds@clusters$UMAP$partitions <- recreate_partition

# Assign Seurat cluster IDs as monocle clusters for reference
list_cluster <- seu@meta.data$epi_subtype_named
names(list_cluster) <- colnames(seu)
cds@clusters$UMAP$clusters <- list_cluster

# ── 4. Learn trajectory graph ────────────────────────────────────────────────
cat("Learning trajectory graph ...\n")
cds <- learn_graph(cds, use_partition = FALSE, verbose = FALSE)

# ── 5. Set root to Epi Stem-like KRT4+ (highest developmental potency) ───────
get_root_node <- function(cds, root_subtype = "Epi Stem-like KRT4+",
                          cell_col = "epi_subtype_named") {
  cell_ids <- which(colData(cds)[[cell_col]] == root_subtype)
  if (length(cell_ids) == 0) stop("Root subtype not found: ", root_subtype)
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), , drop = FALSE])
  root_node <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(closest_vertex[cell_ids, ]))))]
  cat("Root principal graph node:", root_node, "\n")
  root_node
}

root_node <- get_root_node(cds)
cds <- order_cells(cds, root_pr_nodes = root_node)
cat("Pseudotime computed. Range:", round(min(pseudotime(cds)), 2),
    "–", round(max(pseudotime(cds)[is.finite(pseudotime(cds))]), 2), "\n")

# ── 6. Save CDS ──────────────────────────────────────────────────────────────
saveRDS(cds, file.path(out_dir, "monocle3_cds.rds"))
cat("Saved CDS\n")

# Add pseudotime back to Seurat object
seu$pseudotime <- pseudotime(cds)[colnames(seu)]

# ── 7. Plot: UMAP coloured by pseudotime + trajectory ───────────────────────
cat("Generating plots ...\n")

p_pseudo <- plot_cells(
  cds,
  color_cells_by       = "pseudotime",
  label_cell_groups    = FALSE,
  label_leaves         = TRUE,
  label_branch_points  = TRUE,
  graph_label_size     = 3,
  cell_size            = 0.4,
  trajectory_graph_color = "black",
  trajectory_graph_segment_size = 0.6
) +
  scale_color_viridis_c(option = "C", name = "Pseudotime") +
  ggtitle("Tumor epithelial — pseudotime") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "right")

# ── 8. Plot: UMAP coloured by subtype + trajectory ──────────────────────────
p_subtype <- plot_cells(
  cds,
  color_cells_by       = "epi_subtype_named",
  label_cell_groups    = FALSE,
  label_leaves         = FALSE,
  label_branch_points  = FALSE,
  cell_size            = 0.4,
  trajectory_graph_color = "grey30",
  trajectory_graph_segment_size = 0.5
) +
  scale_color_manual(values = EPI_PALETTE, name = "Subtype") +
  ggtitle("Tumor epithelial — subtypes + trajectory") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "right")

# ── 9. Combined panel ────────────────────────────────────────────────────────
p_combined <- p_subtype | p_pseudo
p_combined <- p_combined + plot_annotation(tag_levels = "a")

ggsave(file.path(out_dir, "umap_pseudotime.png"),
       p_pseudo, width = 7, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "umap_pseudotime.pdf"),
       p_pseudo, width = 7, height = 6, bg = "white")

ggsave(file.path(out_dir, "umap_subtype_trajectory.png"),
       p_subtype, width = 8, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "umap_subtype_trajectory.pdf"),
       p_subtype, width = 8, height = 6, bg = "white")

ggsave(file.path(out_dir, "umap_pseudotime_combined.png"),
       p_combined, width = 14, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "umap_pseudotime_combined.pdf"),
       p_combined, width = 14, height = 6, bg = "white")

cat("Saved plots\n")

# ── 10. Pseudotime distribution per subtype ──────────────────────────────────
pt_df <- data.frame(
  pseudotime    = pseudotime(cds),
  epi_subtype   = colData(cds)$epi_subtype_named,
  stringsAsFactors = FALSE
)
pt_df <- pt_df[is.finite(pt_df$pseudotime), ]
pt_df$epi_subtype <- factor(pt_df$epi_subtype, levels = names(EPI_PALETTE))

p_violin <- ggplot(pt_df, aes(x = epi_subtype, y = pseudotime, fill = epi_subtype)) +
  geom_violin(trim = FALSE, alpha = 0.85, color = NA) +
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", alpha = 0.7) +
  scale_fill_manual(values = EPI_PALETTE) +
  theme_classic(base_size = 11) +
  theme(axis.text.x  = element_text(angle = 40, hjust = 1),
        legend.position = "none") +
  labs(x = NULL, y = "Pseudotime", title = "Pseudotime distribution by epithelial state") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, "violin_pseudotime_by_subtype.png"),
       p_violin, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "violin_pseudotime_by_subtype.pdf"),
       p_violin, width = 8, height = 5, bg = "white")
cat("Saved pseudotime violin\n")

# Save pseudotime table
write.csv(pt_df, file.path(out_dir, "pseudotime_per_cell.csv"), row.names = TRUE)

cat("\n✓ Done. Outputs in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "14_monocle3_tumor_epithelial.sessionInfo.txt"))
})
