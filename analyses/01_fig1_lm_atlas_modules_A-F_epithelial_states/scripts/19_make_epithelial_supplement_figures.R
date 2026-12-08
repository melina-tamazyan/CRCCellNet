# REPRODUCIBILITY NOTE: the original run had no set.seed(); random step: sample(): up to 400 cells per subtype shown in the heatmap.
# The seed used is unknown, so re-running can give slightly different results than the published outputs.
# Supplement: epithelial top-10 markers heatmap/dotplot + GO (BP) per cluster.
# Uses Tumor_Epithelial_annotated.rds (5 named subtypes) and pre-computed
# markers from epi_cluster_markers_go.R.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
})

if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  stop("Install clusterProfiler and org.Hs.eg.db for GO supplement figures.")
}
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

crc_base    <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_in      <- file.path(crc_base, "data", "rds",
                         "wang_subtypes_tme_atlas_by_celltype",
                         "Tumor_Epithelial_annotated.rds")
markers_file <- file.path(crc_base, "results", "tables",
                          "epi_markers_go", "epi_all_markers.csv")
fig_dir     <- file.path(crc_base, "results", "figures", "manuscript", "supplement")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading annotated epithelial object ...\n")
ep <- readRDS(rds_in)
DefaultAssay(ep) <- "RNA"
Idents(ep) <- ep$epi_subtype_named
cat("  Cells:", ncol(ep), "| Subtypes:", length(levels(Idents(ep))), "\n")

EPI_PALETTE <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)

# ── Markers ───────────────────────────────────────────────────────────────────
cat("Loading markers ...\n")
if (file.exists(markers_file)) {
  markers <- read.csv(markers_file, stringsAsFactors = FALSE)
  cat("  Loaded", nrow(markers), "markers from precomputed file\n")
} else {
  cat("  Precomputed markers not found — running FindAllMarkers ...\n")
  markers <- FindAllMarkers(ep, only.pos = TRUE, min.pct = 0.25,
                            logfc.threshold = 0.25, verbose = FALSE)
  markers <- markers[markers$p_val_adj < 0.05, ]
}

# Map cluster numbers → subtype names if needed
CLUSTER_LABELS <- c(
  "0" = "Epi Stem-like KRT4+",
  "1" = "Epi Progenitor NETO2+",
  "2" = "Epi Metabolic IFI44L+",
  "3" = "Epi Invasive IGF2+",
  "4" = "Epi Hepatocyte-like ALB+"
)
if (all(markers$cluster %in% names(CLUSTER_LABELS))) {
  markers$cluster <- CLUSTER_LABELS[as.character(markers$cluster)]
}
markers$cluster <- as.character(markers$cluster)

top10 <- markers %>%
  group_by(cluster) %>%
  slice_min(order_by = p_val_adj, n = 10, with_ties = FALSE) %>%
  ungroup()
write.csv(top10, file.path(fig_dir, "epithelial_top10_markers_per_cluster.csv"),
          row.names = FALSE)
cat("  Top-10 markers per cluster written\n")

# ── Heatmap — top 10 genes per cluster ────────────────────────────────────────
cat("Building heatmap ...\n")
heat_genes <- unique(top10$gene)

# Subsample cells (400 per subtype max)
cells_hm <- unlist(lapply(
  split(colnames(ep), ep$epi_subtype_named),
  function(v) if (length(v) > 400) sample(v, 400) else v
))
ep_hm <- subset(ep, cells = cells_hm)

mat <- GetAssayData(ep_hm, assay = "RNA", layer = "data")[
  intersect(heat_genes, rownames(ep_hm)), , drop = FALSE]
mat <- t(scale(t(as.matrix(mat))))
mat[is.na(mat)] <- 0

subtype_order <- names(EPI_PALETTE)
ann <- data.frame(
  Subtype = factor(as.character(ep_hm$epi_subtype_named), levels = subtype_order),
  row.names = colnames(ep_hm)
)
ord <- order(ann$Subtype)
ann_colors <- list(Subtype = EPI_PALETTE)

png(file.path(fig_dir, "Supplementary_Fig2_epithelial_top10_heatmap.png"),
    width = 1600, height = 1100, res = 130)
pheatmap(
  mat[, ord, drop = FALSE],
  annotation_col  = ann[ord, , drop = FALSE],
  annotation_colors = ann_colors,
  show_colnames   = FALSE,
  cluster_rows    = TRUE,
  cluster_cols    = FALSE,
  fontsize_row    = 8,
  main            = "Top 10 marker genes per epithelial subtype"
)
dev.off()
cat("  Saved heatmap\n")

# ── Dotplot ───────────────────────────────────────────────────────────────────
p_dot <- DotPlot(ep, features = unique(top10$gene),
                 group.by = "epi_subtype_named",
                 cols = c("lightgrey", "#c0392b"), dot.scale = 5) +
  RotatedAxis() +
  ggtitle("Top 10 markers per epithelial subtype") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(fig_dir, "Supplementary_Fig2_epithelial_top10_dotplot.png"),
       p_dot, width = 16, height = 7, dpi = 150, bg = "white")
cat("  Saved dotplot\n")

# ── Subtype barplots (count + percentage by sample) ───────────────────────────
sample_col <- intersect(c("subset", "orig.ident", "sample"), colnames(ep@meta.data))[1]
cat("  Sample column:", sample_col, "\n")
df_bar <- as.data.frame(table(ep@meta.data[[sample_col]], ep@meta.data$epi_subtype_named))
colnames(df_bar) <- c("sample", "subtype", "count")
df_bar$subtype <- factor(df_bar$subtype, levels = names(EPI_PALETTE))

p_count <- ggplot(df_bar, aes(sample, count, fill = subtype)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6,
           color = "white", linewidth = 0.15) +
  scale_fill_manual(values = EPI_PALETTE, drop = FALSE) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  labs(x = NULL, y = "Count", fill = NULL)

p_pct <- ggplot(df_bar, aes(sample, count, fill = subtype)) +
  geom_bar(stat = "identity", position = "fill", width = 0.6,
           color = "white", linewidth = 0.15) +
  scale_fill_manual(values = EPI_PALETTE, drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.key.size = unit(0.3, "cm")) +
  labs(x = NULL, y = "Percentage", fill = "Subtype")

ggsave(file.path(fig_dir, "Supplementary_epithelial_subtype_barplot_count.png"),
       p_count, width = 7, height = 5, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "Supplementary_epithelial_subtype_barplot_count.pdf"),
       p_count, width = 7, height = 5)
ggsave(file.path(fig_dir, "Supplementary_epithelial_subtype_barplot_percentage.png"),
       p_pct, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "Supplementary_epithelial_subtype_barplot_percentage.pdf"),
       p_pct, width = 8, height = 5)
cat("  Saved barplots\n")

# ── GO:BP per cluster (compareCluster) ───────────────────────────────────────
cat("Running GO enrichment (compareCluster) ...\n")
gene_lists <- lapply(
  split(markers, markers$cluster),
  function(df) head(df$gene[order(-df$avg_log2FC)], 500)
)
gene_lists <- gene_lists[vapply(gene_lists, length, integer(1)) >= 5]

if (length(gene_lists) >= 2) {
  cgo <- compareCluster(
    geneCluster = gene_lists,
    fun         = "enrichGO",
    OrgDb       = org.Hs.eg.db,
    keyType     = "SYMBOL",
    ont         = "BP",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2
  )
  write.csv(as.data.frame(cgo),
            file.path(fig_dir, "epithelial_GO_BP_compareCluster.csv"),
            row.names = FALSE)

  p_go <- dotplot(cgo, showCategory = 8) +
    ggtitle("GO Biological Process — epithelial subtypes") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title  = element_text(hjust = 0.5, face = "bold"))
  ggsave(file.path(fig_dir, "Supplementary_Fig3_epithelial_GO_dotplot.png"),
         p_go, width = 14, height = 9, dpi = 150, bg = "white")
  ggsave(file.path(fig_dir, "Supplementary_Fig3_epithelial_GO_dotplot.pdf"),
         p_go, width = 14, height = 9)
  cat("  Saved GO dotplot\n")
} else {
  cat("  Too few clusters for compareCluster — skipping GO\n")
}

cat("\nDone. Outputs in:", fig_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "19_make_epithelial_supplement_figures.sessionInfo.txt"))
})
