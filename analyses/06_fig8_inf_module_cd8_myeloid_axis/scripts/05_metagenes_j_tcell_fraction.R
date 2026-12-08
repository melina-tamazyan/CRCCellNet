#!/usr/bin/env Rscript
# metagenes_j_tcell_fraction.R
#
# For each of the 6 Module J metagenes (M28x40–M33x40):
#   - Score cells with AddModuleScore
#   - For each subtype: pct_expressed = fraction of cells with score > 0
#   - Weight = pct_expressed * n_cells_in_subtype
#   - Group subtypes into broad cell-type blocks (CD8, Other T/NK, Mac, etc.)
#   - Plot stacked bar chart of composition; annotate T-cell fraction
#   - T fraction must increase M28→M33 (mac→T gradient); HR decreases = better OS

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
csv_in   <- file.path(crc_base, "data/csv/metaGenes_28x40_33x40.csv")
out_dir  <- file.path(crc_base, "results/figures/metagenes_j/single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MG_IDS <- paste0("M", 28:33, "x40")

# ── Cell-type groups (display / renamed labels) ───────────────────────────────
CT_GROUPS <- list(
  CD8_T       = c("T_CD8_1","T_CD8_2","T_CD8_3","T_CD8_4"),
  Other_T_NK  = c("T_CD4","Treg","Tfh","NK_1","NK_2","T_NK_Prolif"),
  Mac         = c("Mac_1","Mac_2","Mac_3","Mac_4"),
  Myeloid     = c("Mono_1","Mono_2","cDC1","cDC2","pDC","mregDC","Mye_Prolif","Osteoclast"),
  Fibroblast  = c("mCAF_1","mCAF_2","ssCAF_1","ssCAF_2","rCAF_1","rCAF_2","apCAF","Fib_Prolif"),
  Endothelial = c("Pericyte_1","Pericyte_2","Pericyte_3",
                  "SMC_vascular_1","SMC_vascular_2","SMC_visceral",
                  "Artery","Capillary","Vein","Tip","Lymphatic","Endo_Prolif"),
  B_Plasma    = c("B_mem","B_naive","B_germinal","B_Prolif","Plasma"),
  Mast        = c("Mast","Mast_Prolif"),
  Epithelial  = c("Epi_1","Epi_2","Epi_3","Epi_4","Epi_5")
)

GROUP_COLORS <- c(
  CD8_T       = "#C0392B",
  Other_T_NK  = "#E8A09A",
  Mac         = "#2471A3",
  Myeloid     = "#85C1E9",
  Fibroblast  = "#1E8449",
  Endothelial = "#82E0AA",
  B_Plasma    = "#D35400",
  Mast        = "#9B59B6",
  Epithelial  = "#F7DC6F",
  Other       = "#AAAAAA"
)

# ── 1. Load gene lists ────────────────────────────────────────────────────────
cat("Reading metagene gene lists...\n")
raw    <- read.csv(csv_in, stringsAsFactors = FALSE)
mg_raw <- sort(unique(raw$Metagene))   # "28 x 40", "29 x 40", ...
gene_sets <- setNames(lapply(mg_raw, function(mg) {
  unique(trimws(raw$Symbol[raw$Metagene == mg]))
}), MG_IDS)

# ── 2. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

# Apply SUBTYPE_RENAME for consistent display labels
orig     <- as.character(sc$subtype_final)
renamed  <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc$subtype_display <- renamed

# ── 3. Score all 6 metagenes ─────────────────────────────────────────────────
cat("Scoring metagenes...\n")
sc_feats <- rownames(sc)
for (mid in MG_IDS) {
  genes_in <- intersect(gene_sets[[mid]], sc_feats)
  cat(sprintf("  %s: %d/%d genes\n", mid, length(genes_in), length(gene_sets[[mid]])))
  pfx <- paste0("MG_", mid, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx, seed = 42)
  sc[[paste0("score_", mid)]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
}

# ── 4. For each metagene, take top-quartile cells and count cell types ────────
# Top 25% = genuinely high-scoring cells; avoids the pct>0 noise for non-expressers.
cat("Computing top-quartile cell-type fractions...\n")
meta <- sc@meta.data

sub_to_group <- unlist(lapply(names(CT_GROUPS), function(g) {
  setNames(rep(g, length(CT_GROUPS[[g]])), CT_GROUPS[[g]])
}))

count_df <- lapply(MG_IDS, function(mid) {
  score_col <- paste0("score_", mid)
  thresh    <- quantile(meta[[score_col]], 0.75, na.rm = TRUE)
  high_idx  <- which(meta[[score_col]] >= thresh)
  subs_high <- meta$subtype_display[high_idx]
  tab <- table(subs_high)
  data.frame(metagene = mid, subtype = names(tab),
             n_cells  = as.numeric(tab), stringsAsFactors = FALSE)
})
df <- do.call(rbind, count_df)

# ── 5. Compute fractions per metagene × subtype ───────────────────────────────
frac_df <- df %>%
  group_by(metagene) %>%
  mutate(fraction = n_cells / sum(n_cells)) %>%
  ungroup()

t_subs <- CT_GROUPS[["CD8_T"]]

# ── 6. Subtype ordering and palette ──────────────────────────────────────────
# Remap MANUSCRIPT_PALETTE keys from original subtype_final to display names
pal_display <- setNames(
  MANUSCRIPT_PALETTE,
  ifelse(names(MANUSCRIPT_PALETTE) %in% names(SUBTYPE_RENAME),
         SUBTYPE_RENAME[names(MANUSCRIPT_PALETTE)],
         names(MANUSCRIPT_PALETTE))
)
# Also remap ORDERED_DISPLAY to display names
ordered_display_renamed <- ifelse(
  ORDERED_DISPLAY %in% names(SUBTYPE_RENAME),
  SUBTYPE_RENAME[ORDERED_DISPLAY], ORDERED_DISPLAY
)

# Keep only CD8 T and Mac subtypes; lump everything else as "Other"
focus_subs <- c(CT_GROUPS[["CD8_T"]], CT_GROUPS[["Mac"]])
frac_df <- frac_df %>%
  mutate(subtype = ifelse(subtype %in% focus_subs, subtype, "Other")) %>%
  group_by(metagene, subtype) %>%
  summarise(fraction = sum(fraction), .groups = "drop")

focus_order <- c(CT_GROUPS[["CD8_T"]], CT_GROUPS[["Mac"]], "Other")
focus_order <- focus_order[focus_order %in% unique(frac_df$subtype)]

pal <- pal_display[focus_order]
pal[is.na(pal)] <- "#AAAAAA"
pal["Other"] <- "#CCCCCC"

frac_df <- frac_df %>%
  filter(subtype != "Other") %>%
  group_by(metagene) %>%
  mutate(fraction = fraction / sum(fraction)) %>%
  ungroup()

# T-fraction annotation from renormalised data
t_frac <- frac_df %>%
  filter(subtype %in% t_subs) %>%
  group_by(metagene) %>%
  summarise(T_fraction = sum(fraction), .groups = "drop") %>%
  mutate(metagene = factor(metagene, levels = MG_IDS))

cat("\nCD8 T fraction (within CD8+Mac) per metagene:\n")
print(as.data.frame(t_frac))

frac_df$metagene <- factor(frac_df$metagene, levels = MG_IDS)
frac_df$subtype  <- factor(frac_df$subtype,  levels = rev(focus_order[focus_order != "Other"]))

label_df <- t_frac

p <- ggplot(frac_df, aes(x = metagene, y = fraction, fill = subtype)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = pal, name = "Subtype", guide = guide_legend(ncol = 2)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand  = c(0, 0), limits = c(0, 1.10)) +
  labs(
    title    = "Subtype composition across Module J metagenes (M28x40 – M33x40)",
    subtitle = "Top-quartile cells per metagene  |  T-cell % annotated in red  |  HR down = better OS (M28->M33)",
    x = NULL, y = "Fraction of top-quartile cells"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right",
    legend.text     = element_text(size = 7),
    legend.key.size = unit(0.35, "cm")
  )

out_png <- file.path(out_dir, "metagene_tcell_fraction_bar_subtypes.png")
out_pdf <- file.path(out_dir, "metagene_tcell_fraction_bar_subtypes.pdf")
ggsave(out_png, p, width = 13, height = 6, dpi = 200, bg = "white")
ggsave(out_pdf, p, width = 13, height = 6, bg = "white")
cat(sprintf("Saved: %s\n", out_png))

# ── 7. Cell-type group version ────────────────────────────────────────────────
cat("Building cell-type group version...\n")

cd8_subs <- CT_GROUPS[["CD8_T"]]
mac_subs  <- CT_GROUPS[["Mac"]]

ct_count_df <- lapply(MG_IDS, function(mid) {
  score_col <- paste0("score_", mid)
  thresh    <- quantile(meta[[score_col]], 0.75, na.rm = TRUE)
  high_idx  <- which(meta[[score_col]] >= thresh)
  subs_high <- meta$subtype_display[high_idx]
  groups    <- ifelse(subs_high %in% cd8_subs, "CD8_T",
               ifelse(subs_high %in% mac_subs,  "Mac", "Other"))
  tab <- table(groups)
  data.frame(metagene = mid, group = names(tab),
             n_cells  = as.numeric(tab), stringsAsFactors = FALSE)
})
ct_df <- do.call(rbind, ct_count_df)

ct_frac_df <- ct_df %>%
  group_by(metagene) %>%
  mutate(fraction = n_cells / sum(n_cells)) %>%
  ungroup()

t_frac_ct <- ct_frac_df %>%
  filter(group == "CD8_T") %>%
  group_by(metagene) %>%
  summarise(T_fraction = sum(fraction), .groups = "drop") %>%
  mutate(metagene = factor(metagene, levels = MG_IDS))

grp_order <- c("CD8_T", "Mac", "Other")
ct_frac_df$metagene <- factor(ct_frac_df$metagene, levels = MG_IDS)
ct_frac_df$group    <- factor(ct_frac_df$group,    levels = rev(grp_order))

p_ct <- ggplot(ct_frac_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3", Other = "#CCCCCC"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand  = c(0, 0), limits = c(0, 1.10)) +
  labs(
    title    = "Cell-type composition across Module J metagenes (M28x40 – M33x40)",
    subtitle = "Top-quartile cells per metagene  |  T-cell % annotated in red  |  HR down = better OS (M28->M33)",
    x = NULL, y = "Fraction of top-quartile cells"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

out_ct_png <- file.path(out_dir, "metagene_tcell_fraction_bar.png")
out_ct_pdf <- file.path(out_dir, "metagene_tcell_fraction_bar.pdf")
ggsave(out_ct_png, p_ct, width = 10, height = 6, dpi = 200, bg = "white")
ggsave(out_ct_pdf, p_ct, width = 10, height = 6, bg = "white")
cat(sprintf("Saved: %s\n", out_ct_png))

# ── 8. Score-weighted fraction plot (all cells, not top-quartile) ─────────────
# For each metagene: sum the metagene score across all CD8 / Mac cells.
# CD8 fraction = sum_score_CD8 / (sum_score_CD8 + sum_score_Mac)
# This weights each cell by how strongly it expresses the metagene program.
cat("Building score-weighted fraction plot...\n")

cd8_idx <- which(meta$subtype_display %in% cd8_subs)
mac_idx  <- which(meta$subtype_display %in% mac_subs)

score_wt_df <- do.call(rbind, lapply(MG_IDS, function(mid) {
  sc_col   <- paste0("score_", mid)
  scores   <- meta[[sc_col]]
  # use only positive scores (cells actually expressing the program)
  cd8_score <- sum(pmax(scores[cd8_idx], 0))
  mac_score <- sum(pmax(scores[mac_idx], 0))
  total     <- cd8_score + mac_score
  data.frame(
    metagene     = mid,
    group        = c("CD8_T", "Mac"),
    score_sum    = c(cd8_score, mac_score),
    fraction     = c(cd8_score / total, mac_score / total)
  )
}))

score_wt_df$metagene <- factor(score_wt_df$metagene, levels = MG_IDS)
score_wt_df$group    <- factor(score_wt_df$group, levels = c("Mac", "CD8_T"))

cat("\nScore-weighted CD8 fraction (CD8 / (CD8+Mac)) per metagene:\n")
print(score_wt_df %>% filter(group == "CD8_T") %>% select(metagene, fraction))

p_wt <- ggplot(score_wt_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand  = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "Score-weighted CD8 vs Mac fraction across Module J metagenes",
    subtitle = "Sum of positive metagene scores per cell type  |  HR down = better OS (M28->M33)",
    x = NULL, y = "Score-weighted fraction"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

out_wt_png <- file.path(out_dir, "metagene_cd8_mac_score_weighted.png")
out_wt_pdf <- file.path(out_dir, "metagene_cd8_mac_score_weighted.pdf")
ggsave(out_wt_png, p_wt, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(out_wt_pdf, p_wt, width = 8, height = 5, bg = "white")
cat(sprintf("Saved: %s\n", out_wt_png))

# ── 9. Treg / Tpex / Tex fractions within all T cells ────────────────────────
# Tpex and Tex both live within T_CD8_2 (Tex CD8+/PDCD1+).
# Sub-classify T_CD8_2 cells by AddModuleScore:
#   Tpex: TCF7, GZMK, SELL  (progenitor-exhausted)
#   Tex:  TOX, HAVCR2, PDCD1, LAG3  (terminally exhausted)
# Then for each metagene top-quartile pool, compute fraction of
# Treg, Tpex, Tex within ALL T cells (CD8_T + Other_T_NK).
cat("Sub-classifying T_CD8_2 into Tpex / Tex...\n")

sc_feats2  <- rownames(sc)
tpex_genes <- intersect(c("TCF7", "GZMK", "SELL"), sc_feats2)
tex_genes  <- intersect(c("TOX", "HAVCR2", "PDCD1", "LAG3"), sc_feats2)
cat(sprintf("  Tpex markers: %s\n", paste(tpex_genes, collapse = ", ")))
cat(sprintf("  Tex  markers: %s\n", paste(tex_genes,  collapse = ", ")))

sc2 <- AddModuleScore(sc, features = list(tpex_genes), name = "Tpex_sc_tmp", seed = 42)
sc2 <- AddModuleScore(sc2, features = list(tex_genes),  name = "Tex_sc_tmp",  seed = 42)

meta2 <- sc2@meta.data
meta2$subtype_disp2 <- meta$subtype_display   # copy base labels

# Re-label T_CD8_2 cells as Tpex or Tex based on dominant score
t2_idx <- which(meta2$subtype_disp2 == "T_CD8_2")
cat(sprintf("  T_CD8_2 cells: %d\n", length(t2_idx)))
meta2$subtype_disp2[t2_idx] <- ifelse(
  meta2$Tpex_sc_tmp1[t2_idx] >= meta2$Tex_sc_tmp1[t2_idx], "Tpex", "Tex"
)

# All T subtypes (denominator)
all_t_subs <- unlist(CT_GROUPS[c("CD8_T", "Other_T_NK")])
# replace "T_CD8_2" with "Tpex"/"Tex" in the list for lookup
all_t_subs2 <- c(all_t_subs[all_t_subs != "T_CD8_2"], "Tpex", "Tex")

focus_t <- c("Treg", "Tpex", "Tex")

tex_frac_df <- do.call(rbind, lapply(MG_IDS, function(mid) {
  score_col <- paste0("score_", mid)
  thresh    <- quantile(meta[[score_col]], 0.75, na.rm = TRUE)
  high_idx  <- which(meta[[score_col]] >= thresh)
  subs_high <- meta2$subtype_disp2[high_idx]

  # denominator: all T cells in top-quartile pool
  all_t_count <- sum(subs_high %in% all_t_subs2)
  if (all_t_count == 0) return(NULL)

  do.call(rbind, lapply(focus_t, function(s) {
    data.frame(metagene  = mid,
               subtype   = s,
               fraction  = sum(subs_high == s) / all_t_count)
  }))
}))

tex_frac_df$metagene <- factor(tex_frac_df$metagene, levels = MG_IDS)
tex_frac_df$subtype  <- factor(tex_frac_df$subtype,  levels = rev(focus_t))

cat("\nTreg / Tpex / Tex fractions (within all T cells) per metagene:\n")
print(tidyr::pivot_wider(tex_frac_df, names_from = subtype, values_from = fraction))

tex_pal <- c(Treg = "#9B59B6", Tpex = "#E67E22", Tex = "#C0392B")

p_tex <- ggplot(tex_frac_df, aes(x = metagene, y = fraction, fill = subtype)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25, position = "stack") +
  scale_fill_manual(values = tex_pal, name = NULL,
                    guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = c(0, 0)) +
  labs(
    title    = "Treg / Tpex / Tex fraction within all T cells — Module J metagenes",
    subtitle = "Top-quartile cells per metagene  |  Tpex/Tex sub-classified within T_CD8_2 by TCF7/GZMK vs TOX/HAVCR2 scores  |  HR down = better OS (M28->M33)",
    x = NULL, y = "Fraction of T cells"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 7.5, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

out_tex_png <- file.path(out_dir, "metagene_treg_tpex_tex_fraction.png")
out_tex_pdf <- file.path(out_dir, "metagene_treg_tpex_tex_fraction.pdf")
ggsave(out_tex_png, p_tex, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(out_tex_pdf, p_tex, width = 8, height = 5, bg = "white")
cat(sprintf("Saved: %s\n", out_tex_png))

# ── 10. Score-weighted CD8 vs Mac fraction — restricted to INF-spot cells ─────
# Spot E (Inflammation/Angiogenesis) gene list → score all sc cells.
# Top-quartile INF cells = "INF spot" population.
# Within that subset: score-weighted CD8/(CD8+Mac) per metagene.
cat("Loading Spot E (INF) gene list...\n")
spot_e_file <- file.path(crc_base, "data/csv/Group Overexpression Spots E.csv")
first_line  <- readLines(spot_e_file, n = 1, warn = FALSE, encoding = "UTF-8")
sep_e       <- if (grepl(";", first_line)) ";" else ","
df_e        <- read.csv(spot_e_file, sep = sep_e, stringsAsFactors = FALSE,
                        fileEncoding = "UTF-8")
sym_col_e   <- grep("[Ss]ymbol", colnames(df_e), value = TRUE)[1]
spot_e_genes <- unique(trimws(df_e[[sym_col_e]]))
spot_e_genes <- spot_e_genes[!is.na(spot_e_genes) & nzchar(spot_e_genes)]
spot_e_in    <- intersect(spot_e_genes, sc_feats2)
cat(sprintf("  Spot E: %d/%d genes in sc object\n", length(spot_e_in), length(spot_e_genes)))

sc3 <- AddModuleScore(sc, features = list(spot_e_in), name = "SpotE_tmp", seed = 42)
meta3 <- sc3@meta.data
meta3$subtype_display <- meta$subtype_display

inf_idx <- which(meta3$SpotE_tmp1 > 0)
cat(sprintf("  INF cells (SpotE score > 0): %d\n", length(inf_idx)))

cd8_inf <- inf_idx[meta3$subtype_display[inf_idx] %in% cd8_subs]
mac_inf <- inf_idx[meta3$subtype_display[inf_idx] %in% mac_subs]
cat(sprintf("  CD8 cells in INF pool: %d  |  Mac cells: %d\n",
            length(cd8_inf), length(mac_inf)))

inf_wt_df <- do.call(rbind, lapply(MG_IDS, function(mid) {
  sc_col    <- paste0("score_", mid)
  scores    <- meta[[sc_col]]
  cd8_score <- sum(pmax(scores[cd8_inf], 0))
  mac_score <- sum(pmax(scores[mac_inf], 0))
  total     <- cd8_score + mac_score
  data.frame(
    metagene = mid,
    group    = c("CD8_T", "Mac"),
    fraction = if (total > 0) c(cd8_score / total, mac_score / total) else c(0.5, 0.5)
  )
}))

inf_wt_df$metagene <- factor(inf_wt_df$metagene, levels = MG_IDS)
inf_wt_df$group    <- factor(inf_wt_df$group, levels = c("Mac", "CD8_T"))

cat("\nScore-weighted CD8 fraction (INF spot cells) per metagene:\n")
print(inf_wt_df[inf_wt_df$group == "CD8_T", c("metagene","fraction")])

p_inf <- ggplot(inf_wt_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "Score-weighted CD8 vs Mac fraction — all INF-spot cells (Spot E score > 0)",
    subtitle = "Sum of positive metagene scores within all Spot E-expressing cells  |  HR down = better OS (M28->M33)",
    x = NULL, y = "Score-weighted fraction"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

out_inf_png <- file.path(out_dir, "metagene_cd8_mac_inf_spot.png")
out_inf_pdf <- file.path(out_dir, "metagene_cd8_mac_inf_spot.pdf")
ggsave(out_inf_png, p_inf, width = 8, height = 5, dpi = 200, bg = "white")
ggsave(out_inf_pdf, p_inf, width = 8, height = 5, bg = "white")
cat(sprintf("Saved: %s\n", out_inf_png))
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_metagenes_j_tcell_fraction.sessionInfo.txt"))
})
