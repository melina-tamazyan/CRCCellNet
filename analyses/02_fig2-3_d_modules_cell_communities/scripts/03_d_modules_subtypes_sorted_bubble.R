#!/usr/bin/env Rscript
# D modules × subtypes dot plot — subtypes re-ordered by major cell type group.
# Preserves the original DotPlot design; adds group separators.
# Group order (top → bottom): Epi → T&NK → B → Mast → Myeloid → Endo → Fibros

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(readxl)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S2_D_modules.xlsx")
out_dir  <- file.path(crc_base, "results", "figures", "d_modules", "single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Subtype order — bottom to top (factor level 1 = bottom of Y axis) ──────
# Groups displayed top → bottom, so list them bottom → top here.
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

# Group boundary Y positions (after how many rows from bottom does each group end)
GROUP_SIZES <- c(Fibroblasts = 14, Endothelial = 6, Myeloid = 12,
                 Mast = 2, B = 5, `T & NK` = 10, Epi = 5)
GROUP_LABELS <- names(GROUP_SIZES)
boundary_after <- cumsum(GROUP_SIZES)           # positions where separators go
boundary_lines <- head(boundary_after, -1) + 0.5  # between groups

# Label Y positions (middle of each group)
label_y <- boundary_after - GROUP_SIZES / 2

# ── 2. Load D module gene lists ────────────────────────────────────────────────
cat("Reading D modules from Excel...\n")
raw <- as.data.frame(read_excel(excel_in, sheet = "Genes"), stringsAsFactors = FALSE)
module_labels <- colnames(raw)
module_ids    <- sub(" .*", "", module_labels)

gene_sets <- lapply(seq_along(module_labels), function(i) {
  g <- trimws(as.character(raw[[i]]))
  unique(g[!is.na(g) & g != "NA" & nzchar(g)])
})
names(gene_sets) <- module_ids
cat(sprintf("  %d modules\n", length(gene_sets)))

# ── 3. Load single-cell object ─────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(crc_base, "data", "rds", "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

# Keep only subtypes in our ordered list (drops any not present)
present <- SUBTYPE_ORDER[SUBTYPE_ORDER %in% unique(sc$subtype_final)]
missing <- setdiff(unique(sc$subtype_final), SUBTYPE_ORDER)
if (length(missing)) cat("  Subtypes not in order vector (will be appended):", paste(missing, collapse = ", "), "\n")

# Append any extras at the very bottom (below Fibroblasts)
full_order <- c(missing, present)

sc$subtype_final <- factor(sc$subtype_final, levels = full_order)
Idents(sc) <- "subtype_final"

# ── 4. Score D modules ─────────────────────────────────────────────────────────
cat("Scoring D modules...\n")
feats      <- rownames(sc)
valid_mods <- character(0)
score_cols <- setNames(character(length(gene_sets)), module_ids)

for (mid in module_ids) {
  genes_in <- intersect(gene_sets[[mid]], feats)
  if (length(genes_in) < 5) { score_cols[mid] <- NA; next }
  pfx <- paste0("Dmod_", mid, "_")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  # Rename directly to "D1", "D2", etc. so DotPlot axis labels need no relabeling
  sc[[mid]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  score_cols[mid] <- mid
  valid_mods <- c(valid_mods, mid)
}
score_cols <- score_cols[valid_mods]   # now "D1", "D2", ..., "D28"
cat(sprintf("  %d modules scored\n", length(valid_mods)))

# ── 5. Build DotPlot (original design) ────────────────────────────────────────
cat("Building dot plot...\n")
rdbu <- rev(brewer.pal(11, "RdBu"))

dp <- DotPlot(sc,
              features   = valid_mods,
              group.by   = "subtype_final",
              dot.scale  = 6) +
  scale_color_gradientn(colors = rdbu, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  labs(x = "D module", y = NULL,
       title = "D module scores × cell subtypes") +
  theme_classic() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y     = element_text(size = 7),
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "right"
  )

# ── 6. Add group separator lines ──────────────────────────────────────────────
# Adjust boundary positions for any extras prepended above Fibroblasts
n_extra <- length(missing)
adj_lines <- boundary_lines + n_extra
adj_label_y <- label_y + n_extra

group_labels_df <- data.frame(
  x     = length(valid_mods) + 0.6,
  y     = adj_label_y,
  label = GROUP_LABELS,
  stringsAsFactors = FALSE
)

dp <- dp +
  geom_hline(yintercept = adj_lines,
             color = "grey50", linewidth = 0.4, linetype = "solid") +
  geom_text(data = group_labels_df,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE,
            hjust = 0, size = 2.5, color = "grey30", fontface = "bold") +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(5, 60, 5, 5))

# ── 7. Save ───────────────────────────────────────────────────────────────────
w <- max(14, length(valid_mods) * 0.55)
h <- max(14, length(full_order) * 0.30 + 2)

ggsave(file.path(out_dir, "dotplot_d_modules_x_subtypes_sorted.png"),
       dp, width = w, height = h, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "dotplot_d_modules_x_subtypes_sorted.pdf"),
       dp, width = w, height = h, bg = "white")

cat("\nDone. Output:\n")
cat("  ", file.path(out_dir, "dotplot_d_modules_x_subtypes_sorted.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_d_modules_subtypes_sorted_bubble.sessionInfo.txt"))
})
