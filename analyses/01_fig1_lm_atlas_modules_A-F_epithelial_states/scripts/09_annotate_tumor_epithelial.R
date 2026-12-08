# Annotate Tumor_Epithelial_clustered.rds with user-defined subtype names,
# generate barplots, UMAP, and the integrated manuscript figure.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

source(path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R")))

# ── Paths ────────────────────────────────────────────────────────────────────
crc_base   <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_dir    <- file.path(crc_base, "data", "rds", "wang_subtypes_tme_atlas_by_celltype")
out_annot  <- file.path(crc_base, "results", "figures", "epithelial", "annotation")
out_ms     <- file.path(crc_base, "results", "figures", "manuscript", "integrated_celltype")
dir.create(out_annot, recursive = TRUE, showWarnings = FALSE)
dir.create(out_ms,    recursive = TRUE, showWarnings = FALSE)

# ── Cluster → name mapping ───────────────────────────────────────────────────
EPI_NAMES <- c(
  "0" = "Epi Stem-like KRT4+",
  "1" = "Epi Progenitor NETO2+",
  "2" = "Epi Metabolic IFI44L+",
  "3" = "Epi Invasive IGF2+",
  "4" = "Epi Hepatocyte-like ALB+"
)

EPI_PALETTE <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)

# Merge into global palette so utils functions pick up the colours
MANUSCRIPT_PALETTE <<- c(EPI_PALETTE, MANUSCRIPT_PALETTE[
  !names(MANUSCRIPT_PALETTE) %in% names(EPI_PALETTE)
])

# ── 1. Load clustered RDS ────────────────────────────────────────────────────
cat("Loading Tumor_Epithelial_clustered.rds ...\n")
obj <- readRDS(file.path(rds_dir, "Tumor_Epithelial_clustered.rds"))
DefaultAssay(obj) <- "RNA"

# Find the cluster column (cluster_new preferred, fall back to seurat_clusters)
cl_col <- intersect(c("cluster_new", "seurat_clusters"), colnames(obj@meta.data))[1]
cat("Cluster column:", cl_col, "\n")
cat("Clusters found:", paste(sort(unique(as.character(obj@meta.data[[cl_col]]))), collapse = ", "), "\n")

# ── 2. Apply names ───────────────────────────────────────────────────────────
obj@meta.data$epi_subtype_named <- unname(EPI_NAMES[as.character(obj@meta.data[[cl_col]])])
obj@meta.data$epi_subtype_named <- factor(obj@meta.data$epi_subtype_named, levels = EPI_NAMES)
cat("Cell counts per subtype:\n")
print(table(obj$epi_subtype_named))

# ── 3. Save annotated RDS ────────────────────────────────────────────────────
out_rds <- file.path(rds_dir, "Tumor_Epithelial_annotated.rds")
saveRDS(obj, out_rds)
cat("Saved annotated RDS →", out_rds, "\n")

# ── 4. UMAP ──────────────────────────────────────────────────────────────────
p_umap <- DimPlot(
  obj, reduction = "umap", group.by = "epi_subtype_named",
  cols = EPI_PALETTE, pt.size = 0.4,
  label = TRUE, repel = TRUE, label.box = TRUE, label.size = 3
) +
  ggtitle("Tumor epithelial cells — subtypes") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "right"
  )

ggsave(file.path(out_annot, "umap_epi_subtype_named.png"),
       p_umap, width = 8, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_annot, "umap_epi_subtype_named.pdf"),
       p_umap, width = 8, height = 6, bg = "white")
cat("Saved UMAP\n")

# ── 5. Barplots (count + percent by sample) ──────────────────────────────────
# Determine sample column
sample_col <- intersect(c("subset", "orig.ident", "sample"), colnames(obj@meta.data))[1]
cat("Sample column:", sample_col, "\n")

df_bar <- as.data.frame(table(obj@meta.data[[sample_col]], obj@meta.data$epi_subtype_named))
colnames(df_bar) <- c("sample", "subtype", "count")
df_bar$subtype <- factor(df_bar$subtype, levels = names(EPI_PALETTE))

p_count <- ggplot(df_bar, aes(x = sample, y = count, fill = subtype)) +
  geom_bar(stat = "identity", position = "stack",
           width = 0.6, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = EPI_PALETTE, drop = FALSE) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  labs(x = NULL, y = "Count", fill = NULL)

p_pct <- ggplot(df_bar, aes(x = sample, y = count, fill = subtype)) +
  geom_bar(stat = "identity", position = "fill",
           width = 0.6, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = EPI_PALETTE, drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.key.size = unit(0.3, "cm")) +
  labs(x = NULL, y = "Percentage", fill = "Subtype")

p_bars <- p_count | p_pct
ggsave(file.path(out_annot, "barplots_epi_subtypes.png"),
       p_bars, width = 12, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_annot, "barplots_epi_subtypes.pdf"),
       p_bars, width = 12, height = 5, bg = "white")
cat("Saved barplots\n")

# ── 6. Add module scores ──────────────────────────────────────────────────────
cat("Adding signature scores ...\n")
obj <- add_all_scores(obj)

cat("Loading D-cluster spot lists ...\n")
spot_lists <- load_dcluster_spots()
cat("Loaded", length(spot_lists), "D-cluster spot lists\n")
obj <- add_dcluster_scores(obj, spot_lists)

# ── 7. Integrated manuscript figure (mirrors make_manuscript_integrated_celltype_figures.R) ──
cat("Building integrated figure ...\n")
group_col <- "epi_subtype_named"

pa <- make_panel_umap(obj, group_col, "Tumor epithelial cells — subtypes")
pb <- plot_count_bar(obj@meta.data, group_col)
pc <- plot_percent_bar(obj@meta.data, group_col)
pd <- make_feature_umap(obj, "ON_score",  SCORE_LABELS["ON_score"])
pe <- make_feature_umap(obj, "PD_score",  SCORE_LABELS["PD_score"])
pf <- make_feature_umap(obj, "LM_score",  SCORE_LABELS["LM_score"])
pg <- make_feature_umap(obj, "LMM_score", SCORE_LABELS["LMM_score"])

combined <- (pa | pb | pc) / (pd | pe | pf | pg) +
  plot_layout(widths = c(2.2, 0.65, 0.65), heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "a")

ggsave(file.path(out_ms, "Tumor_Epithelial_integrated.png"),
       combined, width = 15, height = 10, dpi = 200, bg = "white", limitsize = FALSE)
ggsave(file.path(out_ms, "Tumor_Epithelial_integrated.pdf"),
       combined, width = 15, height = 10, bg = "white", limitsize = FALSE)
cat("Saved integrated figure\n")

# ── 8. D-cluster dotplot ──────────────────────────────────────────────────────
p_dot <- plot_dcluster_dotplot(obj, group_col, split_by = "subset")
dot_h <- max(6, 0.25 * length(obj@misc$dcluster_features))
ggsave(file.path(out_ms, "Tumor_Epithelial_dcluster_dotplot.png"),
       p_dot, width = 14, height = dot_h, dpi = 150, limitsize = FALSE)
cat("Saved D-cluster dotplot\n")

cat("\n✓ Done. Output directories:\n")
cat(" ", out_annot, "\n")
cat(" ", out_ms, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "09_annotate_tumor_epithelial.sessionInfo.txt"))
})
