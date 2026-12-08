#!/usr/bin/env Rscript
# fig_s1_reformat_dotplots_41subtypes.R
#
# Same 4 reformatted dotplots as scr/fig_s1_reformat_dotplots.R, but
# restricted to the 41-subtype manuscript set (wang_subtypes_umap_filtered.rds
# subtypes only) instead of the full 54-subtype object. Drops:
#   fibroblast: apCAF, iCAF_2, Pericyte_2, Pericyte_3, SMC_visceral
#   myeloid:    cDC1, Osteoclast
#   B cells:    B_germinal
#
# Saved under NEW filenames (suffix "_41subtypes") — does not touch or
# overwrite the full-54-subtype versions from fig_s1_reformat_dotplots.R.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr", "manuscript_figure_utils.R"))
out_dir <- file.path(crc_base, "results", "figures", "subtype_function_dotplots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

score_set_small <- function(sc, genes, prefix, min_genes = 2) {
  g_in <- intersect(genes, rownames(sc))
  if (length(g_in) < min_genes) return(list(sc = sc, col = NA))
  sc <- AddModuleScore(sc, features = list(g_in), name = prefix)
  tmp <- paste0(prefix, "1")
  col <- paste0(prefix, "_score")
  sc[[col]] <- sc@meta.data[[tmp]]
  sc@meta.data[[tmp]] <- NULL
  list(sc = sc, col = col)
}

diag_order <- function(obj, features, group_col, col_order) {
  if (length(features) <= 1) return(features)
  dp <- DotPlot(obj, features = features, group.by = group_col)$data
  dp$id <- factor(as.character(dp$id), levels = col_order)
  agg <- dp %>%
    group_by(features.plot) %>%
    summarise(best_col = as.integer(id[which.max(avg.exp.scaled)]),
              best_val = max(avg.exp.scaled, na.rm = TRUE), .groups = "drop")
  agg <- agg[order(agg$best_col, -agg$best_val), ]
  as.character(agg$features.plot)
}

add_short_labels <- function(obj, order_vec) {
  orig <- as.character(obj$subtype_final)
  orig[orig == "Proliferating"] <- "Fibroblasts_Proliferating"
  obj$subtype_short <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
  lv <- intersect(order_vec, unique(obj$subtype_short))
  obj$subtype_short <- factor(obj$subtype_short, levels = lv)
  obj <- obj[, !is.na(obj$subtype_short)]
  obj
}

# 41-subtype manuscript order (rare/trimmed subtypes removed; ssCAF before mCAF
# as requested), matching wang_subtypes_umap_filtered.rds
MYE_ORDER_41 <- c("Mac_1","Mac_2","Mac_3","Mac_4","Mono_1","Mono_2",
                   "cDC2","pDC","mregDC","Mye_Prolif")
FIB_ORDER_41 <- c("ssCAF_1","ssCAF_2","mCAF_1","mCAF_2","iCAF_1",
                   "Fib_Prolif","Pericyte_1","SMC_vascular_1","SMC_vascular_2")
B_ORDER_41   <- c("B_naive","B_mem","B_Prolif","Plasma")

sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds"))
cat("Loaded wang_subtypes_umap_filtered.rds:", ncol(sc), "cells\n")

# ── A. Fibroblast Wang-2026 Fig 1E gene panel (41-subtype set) ─────────────
cat("\n--- A. Fibroblast Fig 1E gene panel (41 subtypes) ---\n")
fib26 <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_tme_atlas_by_celltype",
                           "Fibroblasts_wang2026.rds"))
fib26 <- add_short_labels(fib26, FIB_ORDER_41)

gene_groups <- list(
  "myCAF1"        = c("SFRP2", "LUM", "COL1A2", "RPL41", "COL1A1"),
  "myCAF2"        = c("PRDX6", "EFEMP1", "UXT", "GPI"),
  "iCAF1"         = c("DYNLL1", "CXCL14", "TMEM176B", "PDGFRA", "PLAT", "TMEM176A"),
  "iCAF2"         = c("COL12A1", "SPHK1", "TNNC1", "RAB31", "TNFAIP6"),
  "iCAF3"         = c("ADAMDEC1", "CFD", "MRPS12", "TCF21", "ZFP36L2"),
  "apCAF"         = c("CRYAB", "CLU", "GPM6B", "CD9", "S100A10"),
  "Pericyte-like" = c("RGS5", "COXFA4L2", "NOTCH3", "MCAM", "COL4A1"),
  "PI16+ CAF"     = c("CCDC80", "MGP", "IGF1", "FBLN1", "C3")
)
group_cols <- c(
  "myCAF1"        = "#B03A2E", "myCAF2"        = "#E74C3C",
  "iCAF1"         = "#1A5276", "iCAF2"         = "#2980B9", "iCAF3" = "#7FB3D3",
  "apCAF"         = "#6C3483", "Pericyte-like" = "#1E8449", "PI16+ CAF" = "#D68910"
)
all_genes <- unlist(gene_groups, use.names = FALSE)
gene_grp_id <- rep(names(gene_groups), lengths(gene_groups))
present   <- intersect(all_genes, rownames(fib26))
missing   <- setdiff(all_genes, rownames(fib26))
if (length(missing)) cat("  Missing genes:", paste(missing, collapse = ", "), "\n")
keep        <- all_genes %in% present
all_genes   <- all_genes[keep]
gene_grp_id <- gene_grp_id[keep]

col_order_fib <- levels(fib26$subtype_short)
ordered_by_grp <- lapply(names(gene_groups), function(gr) {
  genes_in_grp <- all_genes[gene_grp_id == gr]
  diag_order(fib26, genes_in_grp, "subtype_short", col_order_fib)
})
all_genes   <- unlist(ordered_by_grp, use.names = FALSE)
gene_grp_id <- rep(names(gene_groups), sapply(ordered_by_grp, length))

dp_data <- DotPlot(fib26, features = all_genes, group.by = "subtype_short", scale = TRUE)$data
dp_data$gene_group <- factor(gene_grp_id[match(as.character(dp_data$features.plot), all_genes)],
                              levels = names(gene_groups))
dp_data$features.plot <- factor(dp_data$features.plot, levels = rev(all_genes))
dp_data$id <- factor(dp_data$id, levels = levels(fib26$subtype_short))

p <- ggplot(dp_data, aes(x = id, y = features.plot, size = pct.exp, colour = avg.exp.scaled)) +
  geom_point() +
  scale_colour_distiller(palette = "RdBu", direction = -1, name = "Avg expr\n(scaled)") +
  scale_size_continuous(range = c(0.2, 6), name = "% expr", breaks = c(0, 25, 50, 75, 100)) +
  scale_x_discrete(position = "top") +
  scale_y_discrete(position = "right") +
  facet_grid(gene_group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "Fibroblast Wang-2026 Fig 1E gene panel (41-subtype set)", x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title        = element_text(face = "bold", hjust = 0.5, size = 13),
    axis.text.x       = element_text(angle = 45, hjust = 0, vjust = 0, size = 10),
    axis.text.y       = element_text(size = 9),
    panel.grid.major  = element_line(colour = "grey92", linewidth = 0.3),
    panel.border      = element_rect(colour = "grey80", fill = NA, linewidth = 0.4),
    panel.spacing.y   = unit(2, "pt"),
    strip.placement   = "outside",
    strip.text.y.left = element_text(size = 9, face = "bold", colour = "white", angle = 0),
    strip.background  = element_rect(fill = "grey40", colour = NA),
    legend.title      = element_text(size = 9),
    legend.text       = element_text(size = 8),
    legend.position   = "bottom",
    plot.margin       = margin(6, 10, 6, 10)
  )

g <- ggplot_gtable(ggplot_build(p))
strip_i <- grep("strip-l", g$layout$name)
grp_levels <- names(gene_groups)
for (k in seq_along(strip_i)) {
  g$grobs[[strip_i[k]]]$grobs[[1]]$children[[1]]$gp$fill <- group_cols[grp_levels[k]]
}

out_path <- file.path(out_dir, "A_fibroblast_fig1e_dotplot_41subtypes.png")
png(out_path, width = 1500, height = 4400, res = 220)
grid::grid.draw(g)
dev.off()
cat("  Saved:", basename(out_path), "\n")

# ── B. B cell marker gene panel (41-subtype set) ────────────────────────────
cat("\n--- B. B cell marker gene panel (41 subtypes) ---\n")
b <- subset(sc, celltype == "B cells")
b <- add_short_labels(b, B_ORDER_41)
b_genes <- c("IGHD","TCL1A","BCL6","RGS13","CD27","JCHAIN","MZB1","XBP1",
             "IL10","TGFB1","HLA-DRA","CD74","MKI67")
b_genes <- intersect(b_genes, rownames(b))
b_genes <- diag_order(b, b_genes, "subtype_short", levels(b$subtype_short))

make_dotplot(b, b_genes, b_genes,
             "B cell marker gene expression (41-subtype set)",
             file.path(out_dir, "B_bcell_markers_dotplot_41subtypes.png"),
             group_col  = "subtype_short",
             width      = 6, height = 5, label_size = 11)

# ── C. Fibroblast functional gene-set scores (41-subtype set) ───────────────
cat("\n--- C. Fibroblast functional gene-set scores (41 subtypes) ---\n")
fib <- subset(sc, celltype == "Fibroblasts")
fib <- add_short_labels(fib, FIB_ORDER_41)

fib_sets <- list(
  ECM = c("COL1A1","COL1A2","COL3A1","COL5A1","COL5A2","COL6A1","COL6A2","COL6A3",
          "COL7A1","COL10A1","COL11A1","COL12A1","FN1","SPARC","POSTN",
          "MMP2","MMP3","MMP7","MMP9","MMP11","MMP14","CTSB","CTSK","PLAU"),
  Myofibroblast = c("ACTA2","TAGLN","MYH11","CNN1","PLN","ROCK1","PDGFA"),
  Growth        = c("IGF1","IGF2","IGFBP4","IGFBP5","IGFBP7","HGF","VEGFB","PDGFD"),
  Signaling     = c("BMP4","TGFB1","WNT2B","WNT5A","HIF1A"),
  Complement    = c("C2","C7"),
  Chemokines    = c("CCL2","CCL11","CXCL3","CXCL5","CXCL6","CXCL8","CXCL9","CXCL12","CXCL13","CXCL14"),
  Perivascular  = c("CSPG4","RGS5")
)

score_cols <- character(0); score_labels <- character(0)
for (nm in names(fib_sets)) {
  r <- score_set_small(fib, fib_sets[[nm]], paste0("FIBSET_", nm))
  if (is.na(r$col)) { cat("  !! Skipped", nm, "(too few genes present)\n"); next }
  fib <- r$sc
  score_cols   <- c(score_cols, r$col)
  score_labels <- c(score_labels, nm)
}
ord <- diag_order(fib, score_cols, "subtype_short", levels(fib$subtype_short))
idx <- match(ord, score_cols); score_cols <- score_cols[idx]; score_labels <- score_labels[idx]

make_dotplot(fib, score_cols, score_labels,
             "Fibroblast functional gene-set scores (41-subtype set)",
             file.path(out_dir, "C_fibroblast_geneset_dotplot_41subtypes.png"),
             group_col  = "subtype_short",
             width      = 7, height = 4.5, label_size = 13)

# ── D. Myeloid functional gene-set scores (41-subtype set) ──────────────────
cat("\n--- D. Myeloid functional gene-set scores (41 subtypes) ---\n")
mye <- subset(sc, celltype == "Myeloid cells")
mye <- add_short_labels(mye, MYE_ORDER_41)

mye_sets <- list(
  APC                = c("HLA-A","HLA-C","HLA-DRA","HLA-DRB1","HLA-DRB5",
                          "HLA-DQA1","HLA-DQB1","HLA-DPA1","CD80","CD86"),
  Inflammatory        = c("S100A8","S100A9","IL1B","IL6","CXCL1","CXCL3","CXCL8","CCL3","CCL7"),
  Complement          = c("C1QA","C1QB","C1QC","C2"),
  Lipid               = c("APOC1","APOE","LPL"),
  Remodeling          = c("MMP7","MMP9","CTSB","CTSD","CTSS","SPARC"),
  Immunosuppressive   = c("CD163","VSIG4","MARCO","IL10","CD274","TGFB2","CCL2"),
  Angiogenic          = c("VEGFA","AREG","EREG")
)

score_cols <- character(0); score_labels <- character(0)
for (nm in names(mye_sets)) {
  r <- score_set_small(mye, mye_sets[[nm]], paste0("MYESET_", nm))
  if (is.na(r$col)) { cat("  !! Skipped", nm, "(too few genes present)\n"); next }
  mye <- r$sc
  score_cols   <- c(score_cols, r$col)
  score_labels <- c(score_labels, nm)
}
ord <- diag_order(mye, score_cols, "subtype_short", levels(mye$subtype_short))
idx <- match(ord, score_cols); score_cols <- score_cols[idx]; score_labels <- score_labels[idx]

make_dotplot(mye, score_cols, score_labels,
             "Myeloid functional gene-set scores (41-subtype set)",
             file.path(out_dir, "D_myeloid_geneset_dotplot_41subtypes.png"),
             group_col  = "subtype_short",
             width      = 8, height = 4.5, label_size = 13)

cat("\nAll done. Outputs in:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_fig_s1_reformat_dotplots_41subtypes.sessionInfo.txt"))
})
