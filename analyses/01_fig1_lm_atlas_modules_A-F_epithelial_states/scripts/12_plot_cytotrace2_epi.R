suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

crc_base <- path.expand(Sys.getenv("CRC_ROOT", "."))
rds_in   <- file.path(crc_base, "data", "rds",
                      "wang_subtypes_tme_atlas_by_celltype",
                      "Tumor_Epithelial_cytotrace2.rds")
fig_dir  <- file.path(crc_base, "results", "figures", "epithelial", "cytotrace2")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Tumor_Epithelial_cytotrace2.rds ...\n")
ep <- readRDS(rds_in)
DefaultAssay(ep) <- "RNA"
cat("  Cells:", ncol(ep), "\n")
cat("  CytoTRACE2_Score present:", "CytoTRACE2_Score" %in% colnames(ep@meta.data), "\n")
cat("  Score range:", round(min(ep$CytoTRACE2_Score, na.rm = TRUE), 3),
    "-", round(max(ep$CytoTRACE2_Score, na.rm = TRUE), 3), "\n")

cluster_palette <- c(
  "Epi Stem-like KRT4+"      = "#FDBF6F",
  "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644",
  "Epi Invasive IGF2+"       = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3"
)

# ── Potency boxplot ───────────────────────────────────────────────────────────
box_df <- data.frame(
  Phenotype     = factor(as.character(ep$epi_subtype_named)),
  Potency_score = ep$CytoTRACE2_Score
)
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
      labels = c("Differentiated", "Unipotent", "Oligopotent",
                 "Multipotent", "Pluripotent", "Totipotent")
    )
  ) +
  theme_classic() +
  theme(
    axis.text.x     = element_text(angle = 40, hjust = 1, size = 11, face = "bold"),
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5, face = "bold")
  ) +
  ggtitle("CytoTRACE 2 — developmental potency")

ggsave(file.path(fig_dir, "boxplot_potency_score_by_cluster.png"),
       p_potency, width = 8, height = 7, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "boxplot_potency_score_by_cluster.pdf"),
       p_potency, width = 8, height = 7)
cat("Saved boxplot\n")

# ── UMAP coloured by CytoTRACE2 score ────────────────────────────────────────
p_umap_score <- FeaturePlot(ep, features = "CytoTRACE2_Score",
                             pt.size = 0.3, order = TRUE, reduction = "umap") +
  scale_color_gradientn(
    colors = rev(RColorBrewer::brewer.pal(11, "RdBu")),
    name   = "Potency\nscore",
    limits = c(0, 1)
  ) +
  ggtitle("CytoTRACE 2 potency score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(fig_dir, "umap_cytotrace2_potency_score.png"),
       p_umap_score, width = 8, height = 7, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "umap_cytotrace2_potency_score.pdf"),
       p_umap_score, width = 8, height = 7)
cat("Saved potency UMAP\n")

# ── UMAP coloured by subtype ──────────────────────────────────────────────────
p_umap_sub <- DimPlot(ep, reduction = "umap", group.by = "epi_subtype_named",
                       cols = cluster_palette, pt.size = 0.3, label = FALSE) +
  ggtitle("Epithelial subtypes") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.text = element_text(size = 9))

ggsave(file.path(fig_dir, "umap_subtypes.png"),
       p_umap_sub, width = 9, height = 7, dpi = 200, bg = "white")
cat("Saved subtype UMAP\n")

# ── Combined panel ────────────────────────────────────────────────────────────
p_panel <- (p_umap_sub | p_umap_score) / p_potency +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(fig_dir, "cytotrace2_combined_panel.png"),
       p_panel, width = 14, height = 13, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "cytotrace2_combined_panel.pdf"),
       p_panel, width = 14, height = 13)
cat("Saved combined panel\n")

# ── Violin by subtype ─────────────────────────────────────────────────────────
p_vln <- ggplot(box_df, aes(x = Phenotype, y = Potency_score, fill = Phenotype)) +
  geom_violin(trim = FALSE, alpha = 0.85, color = NA) +
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", alpha = 0.7) +
  scale_fill_manual(values = cluster_palette) +
  theme_classic(base_size = 11) +
  theme(axis.text.x  = element_text(angle = 40, hjust = 1),
        legend.position = "none",
        plot.title   = element_text(hjust = 0.5, face = "bold")) +
  labs(x = NULL, y = "CytoTRACE 2 potency score",
       title = "Developmental potency by epithelial state")

ggsave(file.path(fig_dir, "violin_potency_by_subtype.png"),
       p_vln, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "violin_potency_by_subtype.pdf"),
       p_vln, width = 8, height = 5)
cat("Saved violin\n")

# ── Summary table ─────────────────────────────────────────────────────────────
score_df <- data.frame(
  subtype    = as.character(ep$epi_subtype_named),
  score      = ep$CytoTRACE2_Score,
  potency    = as.character(ep$CytoTRACE2_Potency),
  relative   = ep$CytoTRACE2_Relative,
  stringsAsFactors = FALSE
)
write.csv(score_df, file.path(fig_dir, "cytotrace2_scores_used.csv"), row.names = TRUE)
cat("Saved scores CSV\n")

cat("\nDone. Outputs in:\n  ", fig_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "12_plot_cytotrace2_epi.sessionInfo.txt"))
})
