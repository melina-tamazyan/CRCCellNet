#!/usr/bin/env Rscript
# Quick fix: regenerate only the SE x subtype dot plot with correct orientation
# X = ecotypes (SE1-SE9), Y = subtypes (grouped by cell type, Epi at top)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(RColorBrewer)
  library(dplyr)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
raw_dir  <- file.path(crc_base, "papers", "raw")
rds_dir  <- file.path(crc_base, "data", "rds")
out_sc   <- file.path(crc_base, "results", "figures", "spatial_ecotypes", "single_cell")
RDBU     <- rev(brewer.pal(11, "RdBu"))

cat("Loading SE marker gene sets...\n")
se_markers <- readRDS(file.path(raw_dir, "SE_consensus_markers.rds"))
se_names   <- names(se_markers)

cat("Loading wang_subtypes_umap.rds...\n")
sc       <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
feats_sc <- rownames(sc)

cat("Scoring SE modules...\n")
valid_se <- character(0)
for (se in se_names) {
  genes_in <- intersect(se_markers[[se]], feats_sc)
  if (length(genes_in) < 5) next
  pfx <- paste0("SE_", se, "_")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  sc[[se]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_se <- c(valid_se, se)
}
cat(sprintf("  %d SEs scored\n", length(valid_se)))

# Subtype order: Fibros first (bottom of Y) → Epi last (top of Y)
SUBTYPE_ORDER <- c(
  "apCAF CD74+","iCAF CXCL8+","iCAF ISG15+",
  "mCAF COL4A1+","mCAF LRRC15+","ssCAF CXCL14+","ssCAF PI16+",
  "Pericyte CCL2+","Pericyte CD248+","Pericyte ISG15+",
  "SMC vascular RERGL+","SMC vascular WFDC1+","SMC visceral DES+",
  "Fibroblasts_Proliferating",
  "Artery GJA5+","Capillary CA4+","Tip ESM1+",
  "Vein ACKR1+","Lymphatic PROX1+","Endothelial_Proliferating",
  "Mono CD14+","Mono CD16+",
  "DC cDC1 CLEC9A+","DC cDC2 CD1C+","DC mregDC LAMP3+","DC pDC TCF4+",
  "Mac C1QC+","Mac ISG15+","Mac MARCO+","Mac SPP1+",
  "Osteoclast CTSK+","Myeloid_Proliferating",
  "Mast CPA3+","Mast_Proliferating",
  "B naive AFF3+","B mem BANK1+","B germinal RGS13+",
  "Plasma JCHAIN+","B_Proliferating",
  "NK CD16+","NK CD56+",
  "T CD4+/CD40LG+","Tfh NR3C1+","Treg FOXP3+",
  "T CD8+/GZMK+","T CD8+/ISG15+","T CD8+/MT+",
  "Tex CD8+/PDCD1+","T_NK_Proliferating",
  "Epi Stem-like KRT4+","Epi Progenitor NETO2+",
  "Epi Metabolic IFI44L+","Epi Invasive IGF2+",
  "Epi Hepatocyte-like ALB+"
)

GROUP_SIZES <- c(Fibroblasts=14, Endothelial=6, Myeloid=12,
                 Mast=2, B=5, `T & NK`=10, Epi=5)
boundary_lines <- head(cumsum(GROUP_SIZES), -1) + 0.5
label_y        <- cumsum(GROUP_SIZES) - GROUP_SIZES / 2

present    <- SUBTYPE_ORDER[SUBTYPE_ORDER %in% unique(sc$subtype_final)]
missing    <- setdiff(unique(sc$subtype_final), SUBTYPE_ORDER)
full_order <- c(missing, present)
sc$subtype_final <- factor(sc$subtype_final, levels = full_order)
Idents(sc) <- "subtype_final"

cat("Building dot plot (X=ecotypes, Y=subtypes)...\n")
dp_sub <- DotPlot(sc, features = valid_se,
                  group.by = "subtype_final", dot.scale = 6) +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  labs(x = NULL, y = NULL,
       title = "Spatial ecotype scores × cell subtypes") +
  theme_classic() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y  = element_text(size = 6),
        plot.title   = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position = "right",
        plot.margin  = margin(5, 60, 5, 5))

n_extra     <- length(missing)
adj_lines   <- boundary_lines + n_extra
adj_label_y <- label_y + n_extra

group_labels_df <- data.frame(
  x     = length(valid_se) + 0.6,
  y     = adj_label_y,
  label = names(GROUP_SIZES),
  stringsAsFactors = FALSE
)

dp_sub <- dp_sub +
  geom_hline(yintercept = adj_lines,
             color = "grey50", linewidth = 0.4) +
  geom_text(data = group_labels_df,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE,
            hjust = 0, size = 2.5, color = "grey30", fontface = "bold") +
  coord_cartesian(clip = "off")

ggsave(file.path(out_sc, "dotplot_SE_x_subtypes.png"),
       dp_sub, width = 10, height = 16, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "dotplot_SE_x_subtypes.pdf"),
       dp_sub, width = 10, height = 16, bg = "white")
cat("Done:", file.path(out_sc, "dotplot_SE_x_subtypes.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_spatial_ecotypes_fix_subtype_dotplot.sessionInfo.txt"))
})
