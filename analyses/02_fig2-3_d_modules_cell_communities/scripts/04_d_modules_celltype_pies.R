#!/usr/bin/env Rscript
# D modules x cell types and subtypes: dominant-module pie charts (the version used in the manuscript)
#
# Each cell is assigned to the D-module with its highest AddModuleScore; each slice is the fraction of
# a module's assigned cells that belongs to a cell type (or subtype).
# The cell counts and proportions behind the pies are written as tables.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(readxl)
  library(dplyr)
  library(patchwork)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S2_D_modules.xlsx")
fig_dir  <- file.path(crc_base, "results", "figures", "d_modules", "single_cell")
tab_dir  <- file.path(crc_base, "results", "tables", "d_modules")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Cell type palette ───────────────────────────────────────────────────────
CT_ORDER <- c("Epi", "T & NK", "B cells", "Mast", "Myeloid", "Endothelial", "Fibroblasts")
PIE_COLS <- c(
  "Epi"         = "#FF94A1",
  "T & NK"      = "#FFE099",
  "B cells"     = "#2D9696",
  "Mast"        = "#BA65D6",
  "Myeloid"     = "#F58231",
  "Endothelial" = "#0082C8",
  "Fibroblasts" = "#3CB44B"
)

map_celltype <- function(subtype) {
  s <- as.character(subtype)
  dplyr::case_when(
    grepl("^Epi",                                              s) ~ "Epi",
    grepl("^(NK|T |Tex|Tfh|Treg|T_NK)",                       s) ~ "T & NK",
    grepl("^B |^Plasma|^B_Prol",                               s) ~ "B cells",
    grepl("^Mast",                                             s) ~ "Mast",
    grepl("^(DC|Mac|Mono|Osteo|Myeloid)",                      s) ~ "Myeloid",
    grepl("(CAF|Pericyte|SMC|Fibro)",                          s) ~ "Fibroblasts",
    grepl("(Artery|Capillary|Lymphatic|Tip|Vein|Endothel)",    s) ~ "Endothelial",
    TRUE ~ NA_character_
  )
}

# ── 2. Load D module gene lists ────────────────────────────────────────────────
cat("Reading D modules from Excel...\n")
raw           <- as.data.frame(read_excel(excel_in, sheet = "Genes"), stringsAsFactors = FALSE)
module_labels <- colnames(raw)
module_ids    <- sub(" .*", "", module_labels)

gene_sets <- lapply(seq_along(module_labels), function(i) {
  g <- trimws(as.character(raw[[i]]))
  unique(g[!is.na(g) & g != "NA" & nzchar(g)])
})
names(gene_sets) <- module_ids
cat(sprintf("  %d modules loaded\n", length(gene_sets)))

# ── 3. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(crc_base, "data", "rds", "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

sc$major_celltype <- map_celltype(sc$subtype_final)
n_unmapped <- sum(is.na(sc$major_celltype))
if (n_unmapped > 0) {
  cat(sprintf("  Warning: %d cells unmapped — excluded\n", n_unmapped))
  sc <- subset(sc, cells = colnames(sc)[!is.na(sc$major_celltype)])
}
sc$major_celltype <- factor(sc$major_celltype, levels = CT_ORDER)
cat("  Cell type counts:\n"); print(table(sc$major_celltype))

# ── 4. Score D modules ────────────────────────────────────────────────────────
cat("Scoring D modules...\n")
feats      <- rownames(sc)
valid_mods <- character(0)

for (mid in module_ids) {
  genes_in <- intersect(gene_sets[[mid]], feats)
  if (length(genes_in) < 5) {
    cat(sprintf("  Skipped %-4s (%d genes overlap)\n", mid, length(genes_in)))
    next
  }
  pfx <- paste0("Dmod_", mid, "_")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  sc[[mid]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  valid_mods <- c(valid_mods, mid)
}
cat(sprintf("  %d/%d modules scored\n", length(valid_mods), length(gene_sets)))

# ── 5. Dominant-module assignment ─────────────────────────────────────────────
score_mat <- as.matrix(sc@meta.data[, valid_mods, drop = FALSE])
ct_vec    <- as.character(sc$major_celltype)

# each cell is assigned to the module with its highest score
dominant_mod <- apply(score_mat, 1, function(x) {
  if (all(is.na(x))) return(NA_character_)
  valid_mods[which.max(x)]
})
cat(sprintf("  %d cells assigned; %d NA
", sum(!is.na(dominant_mod)), sum(is.na(dominant_mod))))
print(sort(table(dominant_mod), decreasing = TRUE))

# modules x groups: number of assigned cells, and the same as row proportions
dom_counts <- function(groups, levs) {
  m <- unclass(table(factor(dominant_mod, levels = valid_mods), factor(groups, levels = levs)))
  names(dimnames(m)) <- NULL
  m
}
dom_props <- function(m) round(m / pmax(rowSums(m), 1), 6)

# ── 6. Save cell-type tables ──────────────────────────────────────────────────
count_ct    <- dom_counts(ct_vec, CT_ORDER)
prop_ct_dom <- dom_props(count_ct)
write.csv(count_ct,    file.path(tab_dir, "d_module_celltype_counts.csv"))
write.csv(prop_ct_dom, file.path(tab_dir, "d_module_celltype_props_dominant.csv"))

# ── 7. Build pie charts ───────────────────────────────────────────────────────
cat("Building cell-type pie charts...\n")

# Shared legend
leg_df   <- data.frame(ct = factor(CT_ORDER, levels = rev(CT_ORDER)))
leg_plot <- ggplot(leg_df, aes(x = 1, y = ct, fill = ct)) +
  geom_point(shape = 21, size = 5, colour = "white", stroke = 0.3) +
  scale_fill_manual(values = PIE_COLS, guide = "none") +
  scale_y_discrete(position = "right") +
  labs(x = NULL, y = NULL, title = "Cell type") +
  theme_void(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 11, hjust = 0, margin = margin(l = 4)),
    plot.title  = element_text(size = 11, face = "bold", hjust = 0.5,
                               margin = margin(b = 8))
  )

# v0 panel (dominant module — original method)
make_pie_dom <- function(mod) {
  df <- data.frame(ct = factor(CT_ORDER, levels = CT_ORDER),
                   prop = as.numeric(prop_ct_dom[mod, CT_ORDER]))
  df <- df[df$prop > 0, ]
  n_assigned <- sum(!is.na(dominant_mod) & dominant_mod == mod)
  if (nrow(df) == 0 || n_assigned == 0)
    return(ggplot() + labs(title = sprintf("%s\n(0 cells)", mod)) +
             theme_void(base_size = 8) +
             theme(plot.title = element_text(hjust = 0.5, size = 8.5, face = "bold")))
  df$label <- ifelse(df$prop >= 0.05,
                     paste0(as.character(df$ct), "\n", sprintf("%.1f%%", df$prop * 100)), "")
  ggplot(df, aes(x = 1, y = prop, fill = ct)) +
    geom_col(width = 2, colour = "white", linewidth = 0.3) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5),
              size = 2.1, colour = "white", fontface = "bold", lineheight = 0.9) +
    coord_polar("y", start = 0) + xlim(c(0, 2)) +
    scale_fill_manual(values = PIE_COLS, name = "Cell type", limits = CT_ORDER, drop = FALSE) +
    labs(title = sprintf("%s\n(n=%d)", mod, n_assigned)) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, size = 7.5, face = "bold", margin = margin(b = 2)),
          legend.position = "none", plot.margin = margin(4, 4, 4, 4))
}
pies_dom  <- lapply(valid_mods, make_pie_dom)
panel_dom <- (wrap_plots(pies_dom, ncol = 7) | leg_plot) +
  plot_layout(widths = c(14, 1.5)) +
  plot_annotation(
    caption = "Each cell assigned to its dominant module (highest AddModuleScore). Slice = fraction of assigned cells per cell type.",
    theme = theme(plot.caption = element_text(size = 8, colour = "grey40", hjust = 0,
                                              margin = margin(t = 6)))
  )
ggsave(file.path(fig_dir, "d_module_celltype_pies_dominant.png"), panel_dom,
       width = 22, height = 14, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "d_module_celltype_pies_dominant.pdf"), panel_dom,
       width = 22, height = 14, bg = "white")
cat("  Saved: d_module_celltype_pies_dominant.png\n")

# ── 8. Subtype-level pie charts ───────────────────────────────────────────────
cat("Building subtype pie charts...\n")

sc$subtype_display <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
sub_levels <- ORDERED_DISPLAY[ORDERED_DISPLAY %in% unique(sc$subtype_display)]
sub_palette <- setNames(MANUSCRIPT_PALETTE[names(SUBTYPE_RENAME)], unname(SUBTYPE_RENAME))
sub_palette <- sub_palette[sub_levels]

st_vec <- as.character(sc$subtype_display)

count_sub    <- dom_counts(st_vec, sub_levels)
prop_sub_dom <- dom_props(count_sub)
write.csv(count_sub,    file.path(tab_dir, "d_module_subtype_counts.csv"))
write.csv(prop_sub_dom, file.path(tab_dir, "d_module_subtype_props_dominant.csv"))

n_sub        <- length(sub_levels)
n_cols_leg   <- 4
rows_per_col <- ceiling(n_sub / n_cols_leg)
leg_sub_df <- data.frame(
  st  = factor(sub_levels, levels = sub_levels),
  col = ceiling(seq_len(n_sub) / rows_per_col),
  row = ((seq_len(n_sub) - 1) %% rows_per_col) + 1
)
leg_sub <- ggplot(leg_sub_df, aes(x = col, y = -row)) +
  geom_point(aes(fill = st), shape = 21, size = 3.5,
             colour = "white", stroke = 0.3) +
  geom_text(aes(label = st, x = col + 0.22), hjust = 0, size = 2.7, colour = "grey15") +
  scale_fill_manual(values = sub_palette, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.9))) +
  labs(title = "Subtype") +
  theme_void() +
  theme(
    plot.title  = element_text(size = 10, face = "bold", hjust = 0.5,
                               margin = margin(b = 6)),
    plot.margin = margin(5, 5, 5, 5)
  )

# v0 subtype panel (dominant module — original method)
make_sub_pie_dom <- function(mod) {
  df <- data.frame(st = factor(sub_levels, levels = sub_levels),
                   prop = as.numeric(prop_sub_dom[mod, sub_levels]))
  df <- df[df$prop > 0, ]
  n_assigned <- sum(!is.na(dominant_mod) & dominant_mod == mod)
  if (nrow(df) == 0 || n_assigned == 0)
    return(ggplot() + labs(title = sprintf("%s\n(0 cells)", mod)) +
             theme_void(base_size = 8) +
             theme(plot.title = element_text(hjust = 0.5, size = 7.5, face = "bold")))
  df$label <- ifelse(df$prop >= 0.08,
                     paste0(as.character(df$st), "\n", sprintf("%.1f%%", df$prop * 100)), "")
  ggplot(df, aes(x = 1, y = prop, fill = st)) +
    geom_col(width = 2, colour = "white", linewidth = 0.2) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5),
              size = 1.8, colour = "white", fontface = "bold", lineheight = 0.9) +
    coord_polar("y", start = 0) + xlim(c(0, 2)) +
    scale_fill_manual(values = sub_palette, limits = sub_levels, drop = FALSE) +
    labs(title = sprintf("%s\n(n=%d)", mod, n_assigned)) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, size = 7.5, face = "bold", margin = margin(b = 2)),
          legend.position = "none", plot.margin = margin(4, 4, 4, 4))
}
sub_pies_dom  <- lapply(valid_mods, make_sub_pie_dom)
sub_panel_dom <- (wrap_plots(sub_pies_dom, ncol = 7) | leg_sub) +
  plot_layout(widths = c(14, 4)) +
  plot_annotation(
    caption = "Each cell assigned to its dominant module (highest AddModuleScore). Slice = fraction of assigned cells per subtype.",
    theme = theme(plot.caption = element_text(size = 8, colour = "grey40", hjust = 0,
                                              margin = margin(t = 6)))
  )
ggsave(file.path(fig_dir, "d_module_subtype_pies_dominant.png"), sub_panel_dom,
       width = 28, height = 14, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "d_module_subtype_pies_dominant.pdf"), sub_panel_dom,
       width = 28, height = 14, bg = "white")
cat("  Saved: d_module_subtype_pies_dominant.png\n")

cat("\nDone.\n")
cat("  Figures:", fig_dir, "\n")
cat("  Tables:", tab_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_d_modules_celltype_pies.sessionInfo.txt"))
})
