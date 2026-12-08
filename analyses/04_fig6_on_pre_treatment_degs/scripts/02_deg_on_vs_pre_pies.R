#!/usr/bin/env Rscript
# Dominant-group pie charts for the on-vs-pre DEG score analysis.
# Each cell is assigned to the DEG group with the highest AddModuleScore
# (UP_1to20 / UP_21to50 / UP_51to100 / DN_1to20 / DN_21to50 / DN_51to100).
# For each group: pie shows fraction of assigned cells per cell type / subtype.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(readxl)
  library(patchwork)
  library(dplyr)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S3_DEG_on_vs_pre.xlsx")
fig_dir  <- file.path(crc_base, "results", "figures", "deg_on_vs_pre", "single_cell")
tab_dir  <- file.path(crc_base, "results", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Group definitions ───────────────────────────────────────────────────────
GROUP_IDS <- c("UP_1to20", "UP_21to50", "UP_51to100",
               "DN_1to20", "DN_21to50", "DN_51to100")

GROUP_LABELS <- c(
  UP_1to20   = "UP 1–20",
  UP_21to50  = "UP 21–50",
  UP_51to100 = "UP 51–100",
  DN_1to20   = "DN 1–20",
  DN_21to50  = "DN 21–50",
  DN_51to100 = "DN 51–100"
)

# Color palette: UP = reds, DN = blues
GROUP_COLS <- c(
  UP_1to20   = "#CB181D",
  UP_21to50  = "#FB6A4A",
  UP_51to100 = "#FCBBA1",
  DN_1to20   = "#2171B5",
  DN_21to50  = "#6BAED6",
  DN_51to100 = "#C6DBEF"
)

# Cell-type palette and order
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
    grepl("^Epi",                                           s) ~ "Epi",
    grepl("^(NK|T |Tex|Tfh|Treg|T_NK)",                    s) ~ "T & NK",
    grepl("^B |^Plasma|^B_Prol",                            s) ~ "B cells",
    grepl("^Mast",                                          s) ~ "Mast",
    grepl("^(DC|Mac|Mono|Osteo|Myeloid)",                   s) ~ "Myeloid",
    grepl("(CAF|Pericyte|SMC|Fibro)",                       s) ~ "Fibroblasts",
    grepl("(Artery|Capillary|Lymphatic|Tip|Vein|Endothel)", s) ~ "Endothelial",
    TRUE ~ NA_character_
  )
}

# ── 2. Load DEG gene lists ─────────────────────────────────────────────────────
cat("Loading DEG tables...\n")
up_df <- as.data.frame(read_excel(excel_in, sheet = "upregulated"),  stringsAsFactors = FALSE)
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

# ── 3. Load sc object and score groups ────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

sc$major_celltype <- map_celltype(sc$subtype_final)
sc <- subset(sc, cells = colnames(sc)[!is.na(sc$major_celltype)])
sc$major_celltype <- factor(sc$major_celltype, levels = CT_ORDER)

cat("Scoring DEG groups...\n")
feats <- rownames(sc)
score_mat <- matrix(NA_real_, nrow = ncol(sc), ncol = length(GROUP_IDS),
                    dimnames = list(colnames(sc), GROUP_IDS))

for (gid in GROUP_IDS) {
  genes_in <- intersect(GROUPS[[gid]], feats)
  cat(sprintf("  %s: %d genes\n", gid, length(genes_in)))
  pfx <- paste0("DEGpie_", gid, "_")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  col <- paste0(pfx, "1")
  score_mat[, gid] <- sc@meta.data[[col]]
  sc@meta.data[[col]] <- NULL
}

# ── 4. Assign dominant group ──────────────────────────────────────────────────
cat("Assigning dominant group per cell...\n")
dominant_grp <- apply(score_mat, 1, function(x) {
  if (all(is.na(x))) return(NA_character_)
  GROUP_IDS[which.max(x)]
})
cat("  Assignment counts:\n")
print(sort(table(dominant_grp), decreasing = TRUE))

ct_vec <- as.character(sc$major_celltype)

# ── 5. Cell-type proportions per group ────────────────────────────────────────
prop_ct <- do.call(rbind, lapply(GROUP_IDS, function(gid) {
  cells_in <- ct_vec[!is.na(dominant_grp) & dominant_grp == gid]
  if (length(cells_in) == 0) return(setNames(rep(0, length(CT_ORDER)), CT_ORDER))
  tab <- table(factor(cells_in, levels = CT_ORDER))
  round(as.numeric(tab) / sum(tab), 6)
}))
rownames(prop_ct) <- GROUP_IDS
colnames(prop_ct) <- CT_ORDER

write.csv(as.data.frame(prop_ct),
          file.path(tab_dir, "deg_on_vs_pre_dominant_celltype_props.csv"))

# ── 6. Subtype proportions per group ──────────────────────────────────────────
sc$subtype_display <- unname(SUBTYPE_RENAME[as.character(sc$subtype_final)])
sub_levels <- ORDERED_DISPLAY[ORDERED_DISPLAY %in% unique(sc$subtype_display)]
sub_palette <- setNames(MANUSCRIPT_PALETTE[names(SUBTYPE_RENAME)], unname(SUBTYPE_RENAME))
sub_palette <- sub_palette[sub_levels]
st_vec <- as.character(sc$subtype_display)

prop_sub <- do.call(rbind, lapply(GROUP_IDS, function(gid) {
  cells_in <- st_vec[!is.na(dominant_grp) & dominant_grp == gid]
  if (length(cells_in) == 0) return(setNames(rep(0, length(sub_levels)), sub_levels))
  tab <- table(factor(cells_in, levels = sub_levels))
  setNames(round(as.numeric(tab) / sum(tab), 6), sub_levels)
}))
rownames(prop_sub) <- GROUP_IDS

write.csv(as.data.frame(prop_sub),
          file.path(tab_dir, "deg_on_vs_pre_dominant_subtype_props.csv"))

# ── 7. Cell-type pie charts ───────────────────────────────────────────────────
cat("Building cell-type pie charts...\n")

make_ct_pie <- function(gid) {
  n_assigned <- sum(!is.na(dominant_grp) & dominant_grp == gid)
  df <- data.frame(ct   = factor(CT_ORDER, levels = CT_ORDER),
                   prop = as.numeric(prop_ct[gid, CT_ORDER]))
  df <- df[df$prop > 0, ]
  if (nrow(df) == 0 || n_assigned == 0)
    return(ggplot() +
             labs(title = sprintf("%s\n(0 cells)", GROUP_LABELS[gid])) +
             theme_void(base_size = 8) +
             theme(plot.title = element_text(hjust = 0.5, size = 9, face = "bold",
                                             colour = GROUP_COLS[gid])))
  ggplot(df, aes(x = 1, y = prop, fill = ct)) +
    geom_col(width = 2, colour = "white", linewidth = 0.3) +
    coord_polar("y", start = 0) + xlim(c(0, 2)) +
    scale_fill_manual(values = PIE_COLS, limits = CT_ORDER, drop = FALSE) +
    labs(title = sprintf("%s\n(n=%s)", GROUP_LABELS[gid],
                         formatC(n_assigned, format = "d", big.mark = ","))) +
    theme_void(base_size = 8) +
    theme(
      plot.title      = element_text(hjust = 0.5, size = 9, face = "bold",
                                     colour = GROUP_COLS[gid], margin = margin(b = 2)),
      legend.position = "none",
      plot.margin     = margin(4, 4, 4, 4)
    )
}

ct_pies <- lapply(GROUP_IDS, make_ct_pie)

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

ct_panel <- (wrap_plots(ct_pies, ncol = 6) | leg_plot) +
  plot_layout(widths = c(12, 1.5)) +
  plot_annotation(
    title   = "On-vs-pre DEG groups — dominant group assignment per cell (cell types)",
    caption = "Each cell assigned to the DEG group with highest AddModuleScore. Slice = fraction of assigned cells per cell type.",
    theme   = theme(
      plot.title   = element_text(face = "bold", size = 11, hjust = 0.5),
      plot.caption = element_text(size = 8, colour = "grey40", hjust = 0, margin = margin(t = 6))
    )
  )

ggsave(file.path(fig_dir, "pies_dominant_deg_groups_x_celltypes.png"),
       ct_panel, width = 18, height = 7, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "pies_dominant_deg_groups_x_celltypes.pdf"),
       ct_panel, width = 18, height = 7, bg = "white")
cat("  Saved: pies_dominant_deg_groups_x_celltypes.png\n")

# ── 8. Subtype pie charts ─────────────────────────────────────────────────────
cat("Building subtype pie charts...\n")

make_sub_pie <- function(gid) {
  n_assigned <- sum(!is.na(dominant_grp) & dominant_grp == gid)
  df <- data.frame(st   = factor(sub_levels, levels = sub_levels),
                   prop = as.numeric(prop_sub[gid, sub_levels]))
  df <- df[df$prop > 0, ]
  if (nrow(df) == 0 || n_assigned == 0)
    return(ggplot() +
             labs(title = sprintf("%s\n(0 cells)", GROUP_LABELS[gid])) +
             theme_void(base_size = 8) +
             theme(plot.title = element_text(hjust = 0.5, size = 9, face = "bold",
                                             colour = GROUP_COLS[gid])))
  ggplot(df, aes(x = 1, y = prop, fill = st)) +
    geom_col(width = 2, colour = "white", linewidth = 0.2) +
    coord_polar("y", start = 0) + xlim(c(0, 2)) +
    scale_fill_manual(values = sub_palette, limits = sub_levels, drop = FALSE) +
    labs(title = sprintf("%s\n(n=%s)", GROUP_LABELS[gid],
                         formatC(n_assigned, format = "d", big.mark = ","))) +
    theme_void(base_size = 8) +
    theme(
      plot.title      = element_text(hjust = 0.5, size = 9, face = "bold",
                                     colour = GROUP_COLS[gid], margin = margin(b = 2)),
      legend.position = "none",
      plot.margin     = margin(4, 4, 4, 4)
    )
}

sub_pies <- lapply(GROUP_IDS, make_sub_pie)

# Subtype legend
n_sub        <- length(sub_levels)
n_cols_leg   <- 4
rows_per_col <- ceiling(n_sub / n_cols_leg)
leg_sub_df <- data.frame(
  st  = factor(sub_levels, levels = sub_levels),
  col = ceiling(seq_len(n_sub) / rows_per_col),
  row = ((seq_len(n_sub) - 1) %% rows_per_col) + 1
)
leg_sub <- ggplot(leg_sub_df, aes(x = col, y = -row)) +
  geom_point(aes(fill = st), shape = 21, size = 3.5, colour = "white", stroke = 0.3) +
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

sub_panel <- (wrap_plots(sub_pies, ncol = 6) | leg_sub) +
  plot_layout(widths = c(12, 4)) +
  plot_annotation(
    title   = "On-vs-pre DEG groups — dominant group assignment per cell (subtypes)",
    caption = "Each cell assigned to the DEG group with highest AddModuleScore. Slice = fraction of assigned cells per subtype.",
    theme   = theme(
      plot.title   = element_text(face = "bold", size = 11, hjust = 0.5),
      plot.caption = element_text(size = 8, colour = "grey40", hjust = 0, margin = margin(t = 6))
    )
  )

ggsave(file.path(fig_dir, "pies_dominant_deg_groups_x_subtypes.png"),
       sub_panel, width = 26, height = 10, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "pies_dominant_deg_groups_x_subtypes.pdf"),
       sub_panel, width = 26, height = 10, bg = "white")
cat("  Saved: pies_dominant_deg_groups_x_subtypes.png\n")

# ══════════════════════════════════════════════════════════════════════════════
# ── 9. TWO-GROUP pies: UP top-100 vs DN top-100 (single composite per direction)
# ══════════════════════════════════════════════════════════════════════════════
cat("\nBuilding UP100 vs DN100 composite pies...\n")

TWO_IDS    <- c("UP_top100", "DN_top100")
TWO_LABELS <- c(UP_top100 = "UP top 100", DN_top100 = "DN top 100")
TWO_COLS   <- c(UP_top100 = "#CB181D", DN_top100 = "#2171B5")

# Score each direction as one composite
genes_up100 <- intersect(up_df$symbol[1:100], feats)
genes_dn100 <- intersect(dn_df$symbol[1:100], feats)
cat(sprintf("  UP top-100: %d genes found; DN top-100: %d genes found\n",
            length(genes_up100), length(genes_dn100)))

sc <- AddModuleScore(sc, features = list(genes_up100), name = "DEGpie_UP100_")
sc <- AddModuleScore(sc, features = list(genes_dn100), name = "DEGpie_DN100_")
sc$UP_top100 <- sc@meta.data[["DEGpie_UP100_1"]]; sc@meta.data[["DEGpie_UP100_1"]] <- NULL
sc$DN_top100 <- sc@meta.data[["DEGpie_DN100_1"]]; sc@meta.data[["DEGpie_DN100_1"]] <- NULL

score_mat2 <- as.matrix(sc@meta.data[, TWO_IDS, drop = FALSE])
dominant2  <- apply(score_mat2, 1, function(x) TWO_IDS[which.max(x)])
cat("  Assignment counts:\n"); print(table(dominant2))

# Cell-type proportions
prop_ct2 <- do.call(rbind, lapply(TWO_IDS, function(gid) {
  cells_in <- ct_vec[dominant2 == gid]
  tab <- table(factor(cells_in, levels = CT_ORDER))
  setNames(round(as.numeric(tab) / sum(tab), 6), CT_ORDER)
}))
rownames(prop_ct2) <- TWO_IDS

# Subtype proportions
prop_sub2 <- do.call(rbind, lapply(TWO_IDS, function(gid) {
  cells_in <- st_vec[dominant2 == gid]
  tab <- table(factor(cells_in, levels = sub_levels))
  setNames(round(as.numeric(tab) / sum(tab), 6), sub_levels)
}))
rownames(prop_sub2) <- TWO_IDS

write.csv(as.data.frame(prop_ct2),
          file.path(tab_dir, "deg_on_vs_pre_dominant_up100dn100_celltype_props.csv"))
write.csv(as.data.frame(prop_sub2),
          file.path(tab_dir, "deg_on_vs_pre_dominant_up100dn100_subtype_props.csv"))

# Cell-type pies
make_ct_pie2 <- function(gid) {
  n_assigned <- sum(dominant2 == gid)
  df <- data.frame(ct   = factor(CT_ORDER, levels = CT_ORDER),
                   prop = as.numeric(prop_ct2[gid, CT_ORDER]))
  df <- df[df$prop > 0, ]
  ggplot(df, aes(x = 1, y = prop, fill = ct)) +
    geom_col(width = 2, colour = "white", linewidth = 0.3) +
    coord_polar("y", start = 0) + xlim(c(0, 2)) +
    scale_fill_manual(values = PIE_COLS, limits = CT_ORDER, drop = FALSE) +
    labs(title = sprintf("%s\n(n=%s)", TWO_LABELS[gid],
                         formatC(n_assigned, format = "d", big.mark = ","))) +
    theme_void(base_size = 8) +
    theme(plot.title      = element_text(hjust = 0.5, size = 11, face = "bold",
                                         colour = TWO_COLS[gid], margin = margin(b = 2)),
          legend.position = "none", plot.margin = margin(4, 4, 4, 4))
}
ct_pies2   <- lapply(TWO_IDS, make_ct_pie2)
ct_panel2  <- (wrap_plots(ct_pies2, ncol = 2) | leg_plot) +
  plot_layout(widths = c(4, 1.5)) +
  plot_annotation(
    title   = "On-vs-pre DEG — dominant direction per cell (UP top-100 vs DN top-100, cell types)",
    caption = "Each cell assigned to UP or DN based on highest composite AddModuleScore across top-100 genes.",
    theme   = theme(plot.title   = element_text(face = "bold", size = 11, hjust = 0.5),
                    plot.caption = element_text(size = 8, colour = "grey40", hjust = 0,
                                               margin = margin(t = 6)))
  )
ggsave(file.path(fig_dir, "pies_dominant_up100dn100_x_celltypes.png"),
       ct_panel2, width = 10, height = 6, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "pies_dominant_up100dn100_x_celltypes.pdf"),
       ct_panel2, width = 10, height = 6, bg = "white")
cat("  Saved: pies_dominant_up100dn100_x_celltypes.png\n")

# Subtype pies
make_sub_pie2 <- function(gid) {
  n_assigned <- sum(dominant2 == gid)
  df <- data.frame(st   = factor(sub_levels, levels = sub_levels),
                   prop = as.numeric(prop_sub2[gid, sub_levels]))
  df <- df[df$prop > 0, ]
  ggplot(df, aes(x = 1, y = prop, fill = st)) +
    geom_col(width = 2, colour = "white", linewidth = 0.2) +
    coord_polar("y", start = 0) + xlim(c(0, 2)) +
    scale_fill_manual(values = sub_palette, limits = sub_levels, drop = FALSE) +
    labs(title = sprintf("%s\n(n=%s)", TWO_LABELS[gid],
                         formatC(n_assigned, format = "d", big.mark = ","))) +
    theme_void(base_size = 8) +
    theme(plot.title      = element_text(hjust = 0.5, size = 11, face = "bold",
                                         colour = TWO_COLS[gid], margin = margin(b = 2)),
          legend.position = "none", plot.margin = margin(4, 4, 4, 4))
}
sub_pies2   <- lapply(TWO_IDS, make_sub_pie2)
sub_panel2  <- (wrap_plots(sub_pies2, ncol = 2) | leg_sub) +
  plot_layout(widths = c(4, 4)) +
  plot_annotation(
    title   = "On-vs-pre DEG — dominant direction per cell (UP top-100 vs DN top-100, subtypes)",
    caption = "Each cell assigned to UP or DN based on highest composite AddModuleScore across top-100 genes.",
    theme   = theme(plot.title   = element_text(face = "bold", size = 11, hjust = 0.5),
                    plot.caption = element_text(size = 8, colour = "grey40", hjust = 0,
                                               margin = margin(t = 6)))
  )
ggsave(file.path(fig_dir, "pies_dominant_up100dn100_x_subtypes.png"),
       sub_panel2, width = 18, height = 10, dpi = 200, bg = "white")
ggsave(file.path(fig_dir, "pies_dominant_up100dn100_x_subtypes.pdf"),
       sub_panel2, width = 18, height = 10, bg = "white")
cat("  Saved: pies_dominant_up100dn100_x_subtypes.png\n")

cat("\nDone.\n  Figures:", fig_dir, "\n  Tables:", tab_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_deg_on_vs_pre_pies.sessionInfo.txt"))
})
