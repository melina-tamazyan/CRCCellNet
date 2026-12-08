#!/usr/bin/env Rscript
# Standalone Fig. 1c: cell-type percentage bar (LM vs pCRC), enlarged axis titles,
# shortened group labels (LM / pCRC). Split out of Fig1_global_atlas_integrated.png
# for separate use. Source object: wang_subtypes_umap_filtered.rds (61,339 cells, 41 subtypes).

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(scales)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr", "manuscript_figure_utils.R"))

out_dir <- file.path(crc_base, "results", "figures", "manuscript", "main")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds"))
meta <- sc@meta.data

# Shorten group labels
meta$subset <- factor(meta$subset,
                       levels = c("Liver Metastases", "Primary CRC"),
                       labels = c("LM", "pCRC"))

df <- as.data.frame(table(meta$subset, meta$celltype))
colnames(df) <- c("subset", "subtype", "count")
df$subtype <- factor(df$subtype, levels = names(resolve_palette(df$subtype, CELLTYPE_PALETTE)))

pc <- ggplot(df, aes(x = subset, y = count, fill = subtype)) +
  geom_bar(stat = "identity", position = "fill", width = 0.55, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = resolve_palette(df$subtype, CELLTYPE_PALETTE), drop = FALSE) +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 22, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 18),
    legend.title = element_text(size = 12),
    legend.text  = element_text(size = 10),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(t = 20, r = 10, b = 10, l = 10)
  ) +
  labs(x = NULL, y = "Percentage", fill = "Subtype")

ggsave(file.path(out_dir, "Fig1c_celltype_percent_bar.png"), pc,
       width = 5.5, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig1c_celltype_percent_bar.pdf"), pc,
       width = 5.5, height = 5, bg = "white")
cat("Saved:", file.path(out_dir, "Fig1c_celltype_percent_bar.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_make_fig1c_percent_bar_standalone.sessionInfo.txt"))
})
