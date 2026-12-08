#!/usr/bin/env Rscript
# Single-cell mapping of on-vs-pre DEG groups (Table_S3) onto wang_subtypes_umap.rds.
# Outputs: feature plots (UMAP) + dot plot (modules x subtypes).
# Gene groups: UP/DN x ranks 1-20, 21-50, 51-100, sorted by p-value.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S3_DEG_on_vs_pre.xlsx")
out_dir  <- file.path(crc_base, "results", "figures",
                       "deg_on_vs_pre", "single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

RDBU <- rev(brewer.pal(11, "RdBu"))

GROUP_LABELS <- c(
  UP_1to20   = "Top upregulated no. 1–20",
  UP_21to50  = "Top upregulated no. 21–50",
  UP_51to100 = "Top upregulated no. 51–100",
  DN_1to20   = "Top downregulated no. 1–20",
  DN_21to50  = "Top downregulated no. 21–50",
  DN_51to100 = "Top downregulated no. 51–100"
)

# ── 1. Load and sort DEGs by p-value ─────────────────────────────────────────
cat("Loading DEG tables ...\n")
up_df <- as.data.frame(read_excel(excel_in, sheet = "upregulated"), stringsAsFactors = FALSE)
dn_df <- as.data.frame(read_excel(excel_in, sheet = "downregulated"), stringsAsFactors = FALSE)
up_df <- up_df[order(up_df$pvalue), ]
dn_df <- dn_df[order(dn_df$pvalue), ]
up_df <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]

GROUPS <- list(
  UP_1to20   = up_df$symbol[1:20],
  UP_21to50  = up_df$symbol[21:50],
  UP_51to100 = up_df$symbol[51:100],
  DN_1to20   = dn_df$symbol[1:20],
  DN_21to50  = dn_df$symbol[21:50],
  DN_51to100 = dn_df$symbol[51:100]
)
cat("  Top 5 UP:", paste(head(up_df$symbol, 5), collapse=", "), "\n")
cat("  Top 5 DN:", paste(head(dn_df$symbol, 5), collapse=", "), "\n")

# ── 2. Load single-cell object ────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))
Idents(sc) <- "subtype_final"

# Clean display names for X-axis labels (used as column names in metadata)
CLEAN_NAMES <- c(
  UP_1to20   = "UP 1-20",
  UP_21to50  = "UP 21-50",
  UP_51to100 = "UP 51-100",
  DN_1to20   = "DN 1-20",
  DN_21to50  = "DN 21-50",
  DN_51to100 = "DN 51-100"
)

# ── 3. Score groups ───────────────────────────────────────────────────────────
cat("Scoring gene groups ...\n")
features_all <- rownames(sc)
score_cols <- character(length(GROUPS))
names(score_cols) <- names(GROUPS)

for (gname in names(GROUPS)) {
  genes_in <- intersect(GROUPS[[gname]], features_all)
  cat(sprintf("  %s: %d/%d genes found\n", gname, length(genes_in), length(GROUPS[[gname]])))
  tmp <- paste0("DEG_", gname, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = tmp)
  col <- paste0(tmp, "1")
  # Store under clean display name so DotPlot axis labels need no relabeling
  clean <- CLEAN_NAMES[gname]
  sc[[clean]] <- sc@meta.data[[col]]
  sc@meta.data[[col]] <- NULL
  score_cols[gname] <- clean
}

# ── 4. Feature plots — 2×3 panel (UP red, DN blue) ───────────────────────────
cat("Generating feature plots ...\n")

make_fp <- function(gname, small = FALSE) {
  col   <- score_cols[gname]
  label <- GROUP_LABELS[gname]
  sz    <- if (small) 0.1 else 0.3

  FeaturePlot(sc, features = col, pt.size = sz, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(label) +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold",
                                     size  = if (small) 7 else 10),
      legend.position = if (small) "none" else "right",
      axis.title      = if (small) element_blank() else element_text(),
      axis.text       = if (small) element_blank() else element_text(),
      axis.ticks      = if (small) element_blank() else element_line()
    )
}

# Individual feature plots
for (gname in names(GROUPS)) {
  p <- make_fp(gname)
  ggsave(file.path(out_dir, paste0("featureplot_", gname, ".png")),
         p, width = 6, height = 5, dpi = 200, bg = "white")
}
cat("  Individual feature plots saved.\n")

# Combined 2×3 panel
panel_fp <- wrap_plots(lapply(names(GROUPS), make_fp, small = TRUE), ncol = 3) +
  plot_annotation(
    title    = "On-vs-pre DEG module scores — single-cell UMAP",
    subtitle = "Rows 1–2: upregulated · Rows 3–4: downregulated | ranked by p-value",
    theme    = theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")
    )
  )
ggsave(file.path(out_dir, "featureplot_panel_2x3.png"),
       panel_fp, width = 15, height = 10, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "featureplot_panel_2x3.pdf"),
       panel_fp, width = 15, height = 10, bg = "white")
cat("  Feature panel saved.\n")

# ── 5. Subtype order — same grouping as D modules plot ───────────────────────
SUBTYPE_ORDER <- c(
  # Fibroblasts (bottom)
  "apCAF CD74+", "iCAF CXCL8+", "iCAF ISG15+",
  "mCAF COL4A1+", "mCAF LRRC15+", "ssCAF CXCL14+", "ssCAF PI16+",
  "Pericyte CCL2+", "Pericyte CD248+", "Pericyte ISG15+",
  "SMC vascular RERGL+", "SMC vascular WFDC1+", "SMC visceral DES+",
  "Fibroblasts_Proliferating",
  # Endothelial
  "Artery GJA5+", "Capillary CA4+", "Tip ESM1+",
  "Vein ACKR1+", "Lymphatic PROX1+", "Endothelial_Proliferating",
  # Myeloid
  "Mono CD14+", "Mono CD16+",
  "DC cDC1 CLEC9A+", "DC cDC2 CD1C+", "DC mregDC LAMP3+", "DC pDC TCF4+",
  "Mac C1QC+", "Mac ISG15+", "Mac MARCO+", "Mac SPP1+",
  "Osteoclast CTSK+", "Myeloid_Proliferating",
  # Mast
  "Mast CPA3+", "Mast_Proliferating",
  # B cells
  "B naive AFF3+", "B mem BANK1+", "B germinal RGS13+",
  "Plasma JCHAIN+", "B_Proliferating",
  # T & NK
  "NK CD16+", "NK CD56+",
  "T CD4+/CD40LG+", "Tfh NR3C1+", "Treg FOXP3+",
  "T CD8+/GZMK+", "T CD8+/ISG15+", "T CD8+/MT+",
  "Tex CD8+/PDCD1+", "T_NK_Proliferating",
  # Epithelial (top)
  "Epi Stem-like KRT4+", "Epi Progenitor NETO2+",
  "Epi Metabolic IFI44L+", "Epi Invasive IGF2+",
  "Epi Hepatocyte-like ALB+"
)

GROUP_SIZES_SUB <- c(Fibroblasts = 14, Endothelial = 6, Myeloid = 12,
                     Mast = 2, B = 5, `T & NK` = 10, Epi = 5)
boundary_after  <- cumsum(GROUP_SIZES_SUB)
boundary_lines  <- head(boundary_after, -1) + 0.5
label_y         <- boundary_after - GROUP_SIZES_SUB / 2

present   <- SUBTYPE_ORDER[SUBTYPE_ORDER %in% unique(sc$subtype_final)]
missing   <- setdiff(unique(sc$subtype_final), SUBTYPE_ORDER)
full_order <- c(missing, present)

sc$subtype_final <- factor(sc$subtype_final, levels = full_order)
Idents(sc) <- "subtype_final"

# ── 6. Dot plot — 6 DEG groups × subtypes (grouped) ──────────────────────────
cat("Generating subtype dot plot ...\n")

clean_feats <- unname(score_cols)   # already clean display names

dp_sub <- DotPlot(sc, features = clean_feats,
                  group.by = "subtype_final", dot.scale = 6) +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  labs(x = NULL, y = NULL, title = "On-vs-pre DEG groups × cell subtypes") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 7),
    plot.title  = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "right",
    plot.margin = margin(5, 60, 5, 5)
  )

# Group separator lines + labels
n_extra <- length(missing)
adj_lines   <- boundary_lines + n_extra
adj_label_y <- label_y + n_extra

group_labels_df <- data.frame(
  x     = length(clean_feats) + 0.6,
  y     = adj_label_y,
  label = names(GROUP_SIZES_SUB),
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

ggsave(file.path(out_dir, "dotplot_deg_groups_x_subtypes.png"),
       dp_sub, width = 10, height = 16, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "dotplot_deg_groups_x_subtypes.pdf"),
       dp_sub, width = 10, height = 16, bg = "white")
cat("  Subtype dot plot saved.\n")

# ── 7. Cell type dot plot — 7 major types × 6 DEG groups ─────────────────────
cat("Generating cell type dot plot ...\n")

CT_ORDER <- c("Epi", "T & NK", "B cells", "Mast", "Myeloid", "Endothelial", "Fibroblasts")

map_celltype <- function(subtype) {
  s <- as.character(subtype)
  dplyr::case_when(
    grepl("^Epi",                         s) ~ "Epi",
    grepl("^(NK|T |Tex|Tfh|Treg|T_NK)",  s) ~ "T & NK",
    grepl("^B |^Plasma|^B_Prol",          s) ~ "B cells",
    grepl("^Mast",                         s) ~ "Mast",
    grepl("^(DC|Mac|Mono|Osteo|Myeloid)", s) ~ "Myeloid",
    grepl("(CAF|Pericyte|SMC|Fibro)",     s) ~ "Fibroblasts",
    grepl("(Artery|Capillary|Lymphatic|Tip|Vein|Endothel)", s) ~ "Endothelial",
    TRUE ~ NA_character_
  )
}

suppressPackageStartupMessages(library(dplyr))

sc$major_celltype <- map_celltype(sc$subtype_final)
sc_ct <- subset(sc, cells = colnames(sc)[!is.na(sc$major_celltype)])
sc_ct$major_celltype <- factor(sc_ct$major_celltype, levels = CT_ORDER)
Idents(sc_ct) <- "major_celltype"

# Reverse features so first DEG group appears at top after coord_flip
dp_ct <- DotPlot(sc_ct, features = rev(clean_feats),
                 group.by = "major_celltype", dot.scale = 6) +
  coord_flip() +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  labs(x = NULL, y = NULL, title = "On-vs-pre DEG groups × major cell type") +
  theme_classic() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    axis.text.y     = element_text(size = 9),
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "dotplot_deg_groups_x_celltypes.png"),
       dp_ct, width = 7, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "dotplot_deg_groups_x_celltypes.pdf"),
       dp_ct, width = 7, height = 5, bg = "white")
cat("  Cell type dot plot saved.\n")

cat("\nAll done. Outputs in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_deg_on_vs_pre_sc.sessionInfo.txt"))
})
