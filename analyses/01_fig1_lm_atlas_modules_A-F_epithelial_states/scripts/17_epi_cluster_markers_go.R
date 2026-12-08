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
                      "Tumor_Epithelial_clustered.rds")
out_dir  <- file.path(crc_base, "results", "figures", "epi_markers_go")
tbl_dir  <- file.path(crc_base, "results", "tables",  "epi_markers_go")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

# ── Install clusterProfiler + org.Hs.eg.db if needed ─────────────────────────
if (!requireNamespace("clusterProfiler", quietly = TRUE) ||
    !requireNamespace("org.Hs.eg.db",    quietly = TRUE) ||
    !requireNamespace("enrichplot",      quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", quiet = TRUE)
  BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot"),
                       ask = FALSE, update = FALSE)
}
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})

# ── 1. Load clustered epi object ──────────────────────────────────────────────
cat("Loading Tumor_Epithelial_clustered.rds ...\n")
ep <- readRDS(rds_in)
DefaultAssay(ep) <- "RNA"
cat("  Cells:", ncol(ep), "| Clusters:", length(levels(Idents(ep))), "\n")
print(table(Idents(ep)))

# Cluster → label map (matches CLUSTER_NAMES in label_transfer script)
cl_levels <- as.character(sort(as.integer(levels(Idents(ep)))))
CLUSTER_LABELS <- c(
  "0" = "Epi Stem-like KRT4+",
  "1" = "Epi Progenitor NETO2+",
  "2" = "Epi Metabolic IFI44L+",
  "3" = "Epi Invasive IGF2+",
  "4" = "Epi Hepatocyte-like ALB+"
)
# Fill any extra clusters not in the map
for (cl in setdiff(cl_levels, names(CLUSTER_LABELS)))
  CLUSTER_LABELS[cl] <- paste0("Cluster_", cl)

cl_label_vec <- CLUSTER_LABELS[as.character(Idents(ep))]
names(cl_label_vec) <- colnames(ep)
ep$cluster_label <- cl_label_vec

EPI_PAL <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)
cl_pal <- resolve_palette(unique(ep$cluster_label), EPI_PAL)

# ── 2. UMAP overview ──────────────────────────────────────────────────────────
p_umap <- DimPlot(ep, reduction = "umap", group.by = "cluster_label",
                  cols = cl_pal, label = TRUE, repel = TRUE,
                  label.size = 3, pt.size = 0.8) +
  ggtitle("Epithelial clusters") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out_dir, "epi_umap_clusters.png"),
       p_umap, width = 9, height = 7, dpi = 200, bg = "white")

# ── 3. FindAllMarkers ─────────────────────────────────────────────────────────
cat("Running FindAllMarkers ...\n")
markers <- FindAllMarkers(ep,
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25,
  test.use        = "wilcox",
  verbose         = FALSE
)
markers$cluster_label <- CLUSTER_LABELS[as.character(markers$cluster)]

write.csv(markers, file.path(tbl_dir, "epi_all_markers.csv"), row.names = FALSE)
cat("  Total markers:", nrow(markers), "\n")

# Top 20 per cluster
top20 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 20) %>%
  ungroup()
write.csv(top20, file.path(tbl_dir, "epi_top20_markers.csv"), row.names = FALSE)

# Top 5 per cluster (for heatmap labels)
top5 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5) %>%
  ungroup()

cat("  Top 5 markers per cluster:\n")
for (cl in cl_levels) {
  genes <- top5$gene[top5$cluster == cl]
  cat("    Cluster", cl, "(", CLUSTER_LABELS[cl], "):", paste(genes, collapse = ", "), "\n")
}

# ── 4. Dot plot — top 5 markers ───────────────────────────────────────────────
top5_genes <- unique(top5$gene)
Idents(ep) <- factor(ep$cluster_label, levels = unique(CLUSTER_LABELS[cl_levels]))

p_dot <- DotPlot(ep, features = top5_genes, cols = c("lightgrey", "#c0392b"),
                 dot.scale = 5) +
  coord_flip() +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
        axis.text.y = element_text(size = 7)) +
  ggtitle("Top 5 markers per cluster") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(out_dir, "epi_dotplot_top5_markers.png"),
       p_dot, width = 12, height = 10, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "epi_dotplot_top5_markers.pdf"),
       p_dot, width = 12, height = 10, bg = "white")
cat("Saved dotplot\n")

# ── 5. Heatmap — top 10 markers ──────────────────────────────────────────────
top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

p_heat <- DoHeatmap(ep,
  features   = unique(top10$gene),
  group.by   = "cluster_label",
  group.colors = cl_pal,
  size       = 3,
  angle      = 35
) + theme(axis.text.y = element_text(size = 6))
ggsave(file.path(out_dir, "epi_heatmap_top10_markers.png"),
       p_heat, width = 14, height = 10, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "epi_heatmap_top10_markers.pdf"),
       p_heat, width = 14, height = 10, bg = "white")
cat("Saved heatmap\n")

# ── 6. GO enrichment per cluster ─────────────────────────────────────────────
cat("Running GO enrichment (BP) per cluster ...\n")

go_results <- list()

for (cl in cl_levels) {
  cl_label <- CLUSTER_LABELS[cl]
  genes_cl <- markers$gene[markers$cluster == cl]

  if (length(genes_cl) < 5) {
    cat("  Cluster", cl, "(", cl_label, "): too few markers, skipping\n")
    next
  }

  # Convert gene symbols to Entrez IDs
  eg <- bitr(genes_cl, fromType = "SYMBOL", toType = "ENTREZID",
             OrgDb = org.Hs.eg.db, drop = TRUE)

  if (nrow(eg) < 5) {
    cat("  Cluster", cl, "(", cl_label, "): too few Entrez IDs, skipping\n")
    next
  }

  go_res <- enrichGO(
    gene         = eg$ENTREZID,
    OrgDb        = org.Hs.eg.db,
    ont          = "BP",
    pAdjustMethod= "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable     = TRUE
  )

  if (is.null(go_res) || nrow(as.data.frame(go_res)) == 0) {
    cat("  Cluster", cl, "(", cl_label, "): no significant GO terms\n")
    next
  }

  go_results[[cl]] <- go_res
  go_df <- as.data.frame(go_res)
  write.csv(go_df,
    file.path(tbl_dir, paste0("go_bp_cluster", cl, "_", gsub("[/ +]", "_", cl_label), ".csv")),
    row.names = FALSE)
  cat("  Cluster", cl, "(", cl_label, "):", nrow(go_df), "GO terms\n")

  # Dotplot — top 15 terms
  n_show <- min(15, nrow(go_df))
  p_go <- dotplot(go_res, showCategory = n_show) +
    ggtitle(paste0("GO:BP — ", cl_label)) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
          axis.text.y = element_text(size = 8))
  ggsave(
    file.path(out_dir, paste0("go_bp_dotplot_cluster", cl, ".png")),
    p_go, width = 10, height = 7, dpi = 200, bg = "white"
  )
  ggsave(
    file.path(out_dir, paste0("go_bp_dotplot_cluster", cl, ".pdf")),
    p_go, width = 10, height = 7, bg = "white"
  )
}

# ── 7. Combined GO panel ──────────────────────────────────────────────────────
if (length(go_results) > 1) {
  cat("Building combined GO panel ...\n")

  # Collect top 5 terms per cluster into one data frame
  go_combined <- do.call(rbind, lapply(names(go_results), function(cl) {
    df <- as.data.frame(go_results[[cl]])
    df <- head(df[order(df$p.adjust), ], 5)
    df$cluster_label <- CLUSTER_LABELS[cl]
    df
  }))

  go_combined$GeneRatio_num <- sapply(go_combined$GeneRatio, function(x) {
    parts <- strsplit(x, "/")[[1]]; as.numeric(parts[1]) / as.numeric(parts[2])
  })
  go_combined$Description <- factor(go_combined$Description,
    levels = rev(unique(go_combined$Description)))
  go_combined$cluster_label <- factor(go_combined$cluster_label,
    levels = unique(CLUSTER_LABELS[cl_levels]))

  p_go_panel <- ggplot(go_combined,
    aes(x = cluster_label, y = Description,
        size = GeneRatio_num, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "#d62728", high = "#aec7e8",
                         name = "adj. p-value") +
    scale_size_continuous(name = "Gene ratio", range = c(2, 8)) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
      axis.text.y = element_text(size = 8),
      legend.position = "right"
    ) +
    labs(x = NULL, y = NULL,
         title = "Top 5 GO:BP terms per epithelial cluster") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  ggsave(file.path(out_dir, "go_bp_combined_panel.png"),
         p_go_panel, width = 14, height = 10, dpi = 200, bg = "white")
  ggsave(file.path(out_dir, "go_bp_combined_panel.pdf"),
         p_go_panel, width = 14, height = 10, bg = "white")
  write.csv(go_combined, file.path(tbl_dir, "go_bp_top5_all_clusters.csv"),
            row.names = FALSE)
  cat("Saved combined GO panel\n")
}

cat("\nDone.\n")
cat("  Figures:", out_dir, "\n")
cat("  Tables: ", tbl_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "17_epi_cluster_markers_go.sessionInfo.txt"))
})
