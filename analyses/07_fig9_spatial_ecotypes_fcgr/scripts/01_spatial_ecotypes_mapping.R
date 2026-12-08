#!/usr/bin/env Rscript
# Map Spatial EcoTyper SE1-SE9 marker gene sets onto:
#   1. Single-cell (wang_subtypes_umap.rds) — UMAP feature plots + dot plots
#   2. Spatial (wang_spatial_tme_subtypes.rds) — per-sample spatial images
# Source: Zhang, Brown, Usmani et al. Nature 2026 (SE_consensus_markers.rds)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base  <- Sys.getenv("CRC_ROOT", ".")
raw_dir   <- file.path(crc_base, "papers", "raw")
rds_dir   <- file.path(crc_base, "data", "rds")
out_base  <- file.path(crc_base, "results", "figures", "spatial_ecotypes")
out_sc    <- file.path(out_base, "single_cell")
out_sp    <- file.path(out_base, "spatial")
for (d in c(out_sc, out_sp)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

SAMPLE_LEVELS <- c("C1","C2","C3","C4","L1","L2")
RDBU          <- rev(brewer.pal(11, "RdBu"))

# ── 1. Load SE marker gene sets ───────────────────────────────────────────────
cat("Loading SE marker gene sets...\n")
se_markers <- readRDS(file.path(raw_dir, "SE_consensus_markers.rds"))
se_names   <- names(se_markers)   # SE1..SE9
cat(sprintf("  %d ecotypes: %s\n", length(se_names),
    paste(se_names, collapse=", ")))
cat(sprintf("  Gene counts: %s\n",
    paste(sapply(se_markers, length), collapse=", ")))

# ── 2. Single-cell mapping ────────────────────────────────────────────────────
cat("\nLoading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))
Idents(sc) <- "subtype_final"
feats_sc   <- rownames(sc)

# Score SE modules
cat("Scoring SE modules on single-cell data...\n")
valid_se <- character(0)
for (se in se_names) {
  genes_in <- intersect(se_markers[[se]], feats_sc)
  pct      <- round(100 * length(genes_in) / length(se_markers[[se]]))
  cat(sprintf("  %s: %d/%d genes (%d%%)\n", se, length(genes_in),
      length(se_markers[[se]]), pct))
  if (length(genes_in) < 5) next
  pfx <- paste0("SE_", se, "_")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  sc[[se]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_se <- c(valid_se, se)
}
cat(sprintf("  %d SEs scored\n", length(valid_se)))

# ── 3. UMAP feature plots ─────────────────────────────────────────────────────
cat("\nGenerating UMAP feature plots...\n")
for (se in valid_se) {
  p <- FeaturePlot(sc, features = se, pt.size = 0.3, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(se) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "right")
  ggsave(file.path(out_sc, paste0("featureplot_", se, ".png")),
         p, width = 6, height = 5, dpi = 200, bg = "white")
}

# Combined panel
fp_list <- lapply(valid_se, function(se) {
  FeaturePlot(sc, features = se, pt.size = 0.1, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(se) +
    theme(plot.title   = element_text(hjust = 0.5, size = 8, face = "bold"),
          legend.position = "none",
          axis.title   = element_blank(),
          axis.text    = element_blank(),
          axis.ticks   = element_blank())
})
panel_fp <- wrap_plots(fp_list, ncol = 3) +
  plot_annotation(title = "Spatial EcoTyper SE1-SE9 scores — single-cell UMAP",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13)))
ggsave(file.path(out_sc, "featureplot_panel_SE1_SE9.png"),
       panel_fp, width = 18, height = length(valid_se) / 3 * 5.5, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "featureplot_panel_SE1_SE9.pdf"),
       panel_fp, width = 18, height = length(valid_se) / 3 * 5.5, bg = "white")
cat("  UMAP panels saved.\n")

# ── 4. Dot plot — SE × subtypes (grouped by cell type) ───────────────────────
cat("\nGenerating subtype dot plot...\n")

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

GROUP_SIZES <- c(Fibroblasts=14,Endothelial=6,Myeloid=12,
                 Mast=2,B=5,`T & NK`=10,Epi=5)
boundary_lines <- head(cumsum(GROUP_SIZES), -1) + 0.5
label_y        <- cumsum(GROUP_SIZES) - GROUP_SIZES / 2

present    <- SUBTYPE_ORDER[SUBTYPE_ORDER %in% unique(sc$subtype_final)]
missing    <- setdiff(unique(sc$subtype_final), SUBTYPE_ORDER)
full_order <- c(missing, present)
sc$subtype_final <- factor(sc$subtype_final, levels = full_order)
Idents(sc) <- "subtype_final"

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

# Group separator lines on Y axis + right-side labels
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
cat("  Subtype dot plot saved.\n")

# ── 5. Dot plot — SE × 7 major cell types ────────────────────────────────────
cat("\nGenerating cell type dot plot...\n")

CT_ORDER <- c("Epi","T & NK","B cells","Mast","Myeloid","Endothelial","Fibroblasts")
map_ct <- function(s) {
  dplyr::case_when(
    grepl("^Epi",                         s) ~ "Epi",
    grepl("^(NK|T |Tex|Tfh|Treg|T_NK)",  s) ~ "T & NK",
    grepl("^B |^Plasma|^B_Prol",          s) ~ "B cells",
    grepl("^Mast",                         s) ~ "Mast",
    grepl("^(DC|Mac|Mono|Osteo|Myeloid)", s) ~ "Myeloid",
    grepl("(CAF|Pericyte|SMC|Fibro)",     s) ~ "Fibroblasts",
    grepl("(Artery|Capillary|Lymphatic|Tip|Vein|Endothel)", s) ~ "Endothelial",
    TRUE ~ NA_character_)
}

sc$major_ct <- map_ct(sc$subtype_final)
sc_ct <- subset(sc, cells = colnames(sc)[!is.na(sc$major_ct)])
sc_ct$major_ct <- factor(sc_ct$major_ct, levels = CT_ORDER)
Idents(sc_ct) <- "major_ct"

dp_ct <- DotPlot(sc_ct, features = rev(valid_se),
                 group.by = "major_ct", dot.scale = 6) +
  coord_flip() +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  labs(x = NULL, y = NULL,
       title = "Spatial ecotype scores × major cell type") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
        axis.text.y = element_text(size = 9),
        plot.title  = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position = "right")

ggsave(file.path(out_sc, "dotplot_SE_x_celltypes.png"),
       dp_ct, width = 7, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_sc, "dotplot_SE_x_celltypes.pdf"),
       dp_ct, width = 7, height = 5, bg = "white")
cat("  Cell type dot plot saved.\n")

# ── 6. Spatial mapping ────────────────────────────────────────────────────────
cat("\nLoading spatial data...\n")
sp_list <- readRDS(file.path(rds_dir, "wang_spatial_tme_subtypes.rds"))
cat(sprintf("  Samples: %s\n", paste(names(sp_list), collapse=", ")))

# Score on each spatial sample
cat("Scoring SEs on spatial data...\n")
for (sname in SAMPLE_LEVELS) {
  sp      <- sp_list[[sname]]
  sp_feat <- rownames(sp)
  for (se in valid_se) {
    genes_in <- intersect(se_markers[[se]], sp_feat)
    if (length(genes_in) < 5) next
    pfx <- paste0("SE_", se, "_")
    sp  <- AddModuleScore(sp, features = list(genes_in), name = pfx)
    sp[[se]] <- sp@meta.data[[paste0(pfx, "1")]]
    sp@meta.data[[paste0(pfx, "1")]] <- NULL
  }
  sp_list[[sname]] <- sp
}
cat("  Spatial scoring done.\n")

# ── 7. Spatial images per SE ──────────────────────────────────────────────────
cat("Generating spatial images...\n")

# Global colour limits per SE (1st–99th percentile across all samples)
sp_ranges <- lapply(valid_se, function(se) {
  vals <- unlist(lapply(sp_list, function(sp) {
    if (se %in% colnames(sp@meta.data)) sp@meta.data[[se]] else NULL
  }))
  quantile(vals, c(0.01, 0.99), na.rm = TRUE)
})
names(sp_ranges) <- valid_se

for (se in valid_se) {
  lims    <- sp_ranges[[se]]
  se_dir  <- file.path(out_sp, se)
  dir.create(se_dir, showWarnings = FALSE)

  sample_plots <- lapply(SAMPLE_LEVELS, function(sname) {
    sp  <- sp_list[[sname]]
    if (!se %in% colnames(sp@meta.data)) return(NULL)
    img <- Images(sp)
    if (!length(img)) return(NULL)
    SpatialFeaturePlot(sp, features = se, images = img[1],
                       pt.size.factor = 300, image.alpha = 0.5) +
      scale_fill_gradientn(colors = RDBU, limits = lims,
                           oob = scales::squish, name = "Score") +
      ggtitle(sname) +
      theme(plot.title       = element_text(hjust = 0.5, face = "bold", size = 9),
            legend.position  = "right",
            legend.key.height = unit(0.6, "cm"),
            legend.text      = element_text(size = 6))
  })
  names(sample_plots) <- SAMPLE_LEVELS

  # Per-sample PNG
  for (sname in SAMPLE_LEVELS) {
    p <- sample_plots[[sname]]
    if (is.null(p)) next
    ggsave(file.path(se_dir, paste0(se, "_spatial_", sname, ".png")),
           p, width = 5, height = 5, dpi = 180, bg = "white")
  }

  # 6-sample panel
  valid_plots <- Filter(Negate(is.null), sample_plots)
  if (length(valid_plots) >= 1) {
    panel_sp <- lapply(valid_plots, function(p)
      p + theme(legend.position = "none",
                plot.title = element_text(hjust = 0.5, size = 8, face = "bold")))
    sp_panel <- wrap_plots(panel_sp, ncol = 3) +
      plot_annotation(
        title = paste0(se, " — spatial score"),
        theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)))
    ggsave(file.path(se_dir, paste0(se, "_spatial_panel.png")),
           sp_panel, width = 15, height = 10, dpi = 180, bg = "white")
    ggsave(file.path(se_dir, paste0(se, "_spatial_panel.pdf")),
           sp_panel, width = 15, height = 10, bg = "white")
  }
  cat(sprintf("  %s spatial done.\n", se))
}

cat("\nAll done.\n")
cat("  Single-cell:", out_sc, "\n")
cat("  Spatial:    ", out_sp, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_spatial_ecotypes_mapping.sessionInfo.txt"))
})
