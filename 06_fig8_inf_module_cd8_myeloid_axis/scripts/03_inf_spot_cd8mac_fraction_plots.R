#!/usr/bin/env Rscript
# inf_spot_cd8mac_fraction_plots.R
#
# Replicates metagenes_j_tcell_fraction.R methodology for the INF spot metagenes:
#   INF genes map to 8 metagenes across Module J (31x40, 32x40, 33x38, 33x40)
#   and Module L (38x40, 39x40, 40x38, 40x40).
#
# Outputs:
#   metagene_tcell_fraction_bar_subtypes.png  — stacked bar, CD8/Mac subtypes renorm
#   metagene_cd8_mac_score_weighted.png       — score-weighted CD8 vs Mac fraction

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
  library(scales)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results/figures/metagenes_j/single_cell/inf_spot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── All metagenes from Modules J and L ───────────────────────────────────────
gl_tmp <- read.csv(file.path(crc_base, "data/csv/Gene_localization.csv"),
                   stringsAsFactors = FALSE)

make_ids <- function(coords, module) {
  # parse "RR x CC" → "MRRxCC_X"; sort by row then col
  parts <- strsplit(trimws(coords), "\\s+x\\s+")
  rows  <- as.integer(sapply(parts, `[`, 1))
  cols  <- as.integer(sapply(parts, `[`, 2))
  ord   <- order(rows, cols)
  list(
    coords = coords[ord],
    ids    = paste0("M", rows[ord], "x", cols[ord], "_", module)
  )
}

j_res <- make_ids(sort(unique(gl_tmp$Metagene[gl_tmp$Module == "J"])), "J")
l_res <- make_ids(sort(unique(gl_tmp$Metagene[gl_tmp$Module == "L"])), "L")

INF_MG_COORDS <- c(j_res$coords, l_res$coords)  # 38 J + 23 L = 61 total
INF_MG_IDS    <- c(j_res$ids,    l_res$ids)

# ── Cell-type groups (same as metagenes_j_tcell_fraction.R) ──────────────────
CT_GROUPS <- list(
  CD8_T       = c("T_CD8_1","T_CD8_2","T_CD8_3","T_CD8_4"),
  Other_T_NK  = c("T_CD4","Treg","Tfh","NK_1","NK_2","T_NK_Prolif"),
  Mac         = c("Mac_1","Mac_2","Mac_3","Mac_4"),
  Myeloid     = c("Mono_1","Mono_2","cDC1","cDC2","pDC","mregDC","Mye_Prolif","Osteoclast"),
  Fibroblast  = c("mCAF_1","mCAF_2","ssCAF_1","ssCAF_2","apCAF","Fib_Prolif"),
  Endothelial = c("Pericyte_1","Pericyte_2","Pericyte_3",
                  "SMC_vascular_1","SMC_vascular_2","SMC_visceral",
                  "Artery","Capillary","Vein","Tip","Lymphatic","Endo_Prolif"),
  B_Plasma    = c("B_mem","B_naive","B_germinal","B_Prolif","Plasma"),
  Mast        = c("Mast","Mast_Prolif"),
  Epithelial  = c("Epi_1","Epi_2","Epi_3","Epi_4","Epi_5")
)

# ── 1. Load gene lists from Gene_localization.csv ─────────────────────────────
cat("Reading INF spot gene lists from Gene_localization.csv...\n")
gl <- read.csv(file.path(crc_base, "data/csv/Gene_localization.csv"),
               stringsAsFactors = FALSE)
gene_sets <- setNames(
  lapply(INF_MG_COORDS, function(mg) {
    unique(trimws(gl$Symbol[gl$Metagene == mg]))
  }),
  INF_MG_IDS
)
for (mid in INF_MG_IDS) {
  cat(sprintf("  %s: %d genes\n", mid, length(gene_sets[[mid]])))
}

# ── 2. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc$subtype_display <- renamed

# ── 3. Score all 8 metagenes ─────────────────────────────────────────────────
cat("Scoring INF metagenes...\n")
sc_feats <- rownames(sc)
for (mid in INF_MG_IDS) {
  genes_in <- intersect(gene_sets[[mid]], sc_feats)
  cat(sprintf("  %s: %d/%d genes in sc\n", mid, length(genes_in), length(gene_sets[[mid]])))
  pfx <- paste0("MG_", mid, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx, seed = 42)
  sc[[paste0("score_", mid)]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
}

meta <- sc@meta.data

# ── 4. Top-quartile cell-type counts per metagene ────────────────────────────
cat("Computing top-quartile cell-type fractions...\n")

count_df <- do.call(rbind, lapply(INF_MG_IDS, function(mid) {
  thresh   <- quantile(meta[[paste0("score_", mid)]], 0.75, na.rm = TRUE)
  high_idx <- which(meta[[paste0("score_", mid)]] >= thresh)
  tab      <- table(meta$subtype_display[high_idx])
  data.frame(metagene = mid, subtype = names(tab),
             n_cells  = as.numeric(tab), stringsAsFactors = FALSE)
}))

# Fraction per metagene
frac_df <- count_df %>%
  group_by(metagene) %>%
  mutate(fraction = n_cells / sum(n_cells)) %>%
  ungroup()

# ── 5. Palette from MANUSCRIPT_PALETTE_RENAMED ────────────────────────────────
pal_display <- setNames(
  MANUSCRIPT_PALETTE,
  ifelse(names(MANUSCRIPT_PALETTE) %in% names(SUBTYPE_RENAME),
         SUBTYPE_RENAME[names(MANUSCRIPT_PALETTE)],
         names(MANUSCRIPT_PALETTE))
)

# ── 6. Keep only CD8 and Mac; renormalise to CD8+Mac = 100% ──────────────────
cd8_subs <- CT_GROUPS[["CD8_T"]]
mac_subs  <- CT_GROUPS[["Mac"]]
focus_subs <- c(cd8_subs, mac_subs)

frac_renorm <- frac_df %>%
  filter(subtype %in% focus_subs) %>%
  group_by(metagene) %>%
  mutate(fraction = fraction / sum(fraction)) %>%
  ungroup()

# T-fraction annotation
t_frac <- frac_renorm %>%
  filter(subtype %in% cd8_subs) %>%
  group_by(metagene) %>%
  summarise(T_fraction = sum(fraction), .groups = "drop") %>%
  mutate(metagene = factor(metagene, levels = INF_MG_IDS))

cat("\nCD8 T fraction (within CD8+Mac) per INF metagene:\n")
print(as.data.frame(t_frac))

focus_order <- c(cd8_subs, mac_subs)
focus_order <- focus_order[focus_order %in% unique(frac_renorm$subtype)]

pal <- pal_display[focus_order]
pal[is.na(pal)] <- "#AAAAAA"

frac_renorm$metagene <- factor(frac_renorm$metagene, levels = INF_MG_IDS)
frac_renorm$subtype  <- factor(frac_renorm$subtype,  levels = rev(focus_order))

# ── 7. Plot A: subtype stacked bar ────────────────────────────────────────────
p_sub <- ggplot(frac_renorm, aes(x = metagene, y = fraction, fill = subtype)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = pal, name = "Subtype",
                    guide = guide_legend(ncol = 2)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "CD8 T vs Mac subtype composition — INF spot metagenes (Modules J & L)",
    subtitle = "Top-quartile cells per metagene  |  renormalised to CD8+Mac = 100%  |  Module J left, Module L right",
    x = NULL, y = "Fraction of top-quartile cells (CD8+Mac)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 11),
    plot.subtitle   = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                   margin = margin(b = 8)),
    axis.text.x     = element_text(size = 6.5, face = "bold", angle = 45,
                                   hjust = 1),
    legend.position = "right",
    legend.text     = element_text(size = 7),
    legend.key.size = unit(0.35, "cm")
  )

ggsave(file.path(out_dir, "metagene_tcell_fraction_bar_subtypes.png"),
       p_sub, width = 22, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "metagene_tcell_fraction_bar_subtypes.pdf"),
       p_sub, width = 22, height = 6, bg = "white")
cat("Saved: metagene_tcell_fraction_bar_subtypes.png\n")

# ── 8. Plot B: score-weighted CD8 vs Mac fraction ────────────────────────────
cd8_idx <- which(meta$subtype_display %in% cd8_subs)
mac_idx  <- which(meta$subtype_display %in% mac_subs)

score_wt_df <- do.call(rbind, lapply(INF_MG_IDS, function(mid) {
  scores    <- meta[[paste0("score_", mid)]]
  cd8_score <- sum(pmax(scores[cd8_idx], 0))
  mac_score <- sum(pmax(scores[mac_idx], 0))
  total     <- cd8_score + mac_score
  data.frame(
    metagene = mid,
    group    = c("CD8_T", "Mac"),
    fraction = c(cd8_score / total, mac_score / total)
  )
}))

score_wt_df$metagene <- factor(score_wt_df$metagene, levels = INF_MG_IDS)
score_wt_df$group    <- factor(score_wt_df$group, levels = c("Mac", "CD8_T"))

cat("\nScore-weighted CD8 fraction per INF metagene:\n")
print(score_wt_df[score_wt_df$group == "CD8_T", c("metagene","fraction")])

p_wt <- ggplot(score_wt_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "Score-weighted CD8 vs Mac fraction — INF spot metagenes (Modules J & L)",
    subtitle = "Sum of positive metagene scores per cell type  |  Module J left, Module L right",
    x = NULL, y = "Score-weighted fraction"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 11),
    plot.subtitle   = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                   margin = margin(b = 8)),
    axis.text.x     = element_text(size = 6.5, face = "bold", angle = 45,
                                   hjust = 1),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "metagene_cd8_mac_score_weighted.png"),
       p_wt, width = 22, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "metagene_cd8_mac_score_weighted.pdf"),
       p_wt, width = 22, height = 6, bg = "white")
cat("Saved: metagene_cd8_mac_score_weighted.png\n")
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_inf_spot_cd8mac_fraction_plots.sessionInfo.txt"))
})
