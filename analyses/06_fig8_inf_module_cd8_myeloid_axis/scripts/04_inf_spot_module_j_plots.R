#!/usr/bin/env Rscript
# inf_spot_module_j_plots.R
# Module J only (38 metagenes): stacked bar, score-weighted bar, fraction table.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(scales)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results/figures/metagenes_j/single_cell/inf_spot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Module J metagenes from Gene_localization.csv ─────────────────────────────
gl <- read.csv(file.path(crc_base, "data/csv/Gene_localization.csv"),
               stringsAsFactors = FALSE)

make_ids <- function(coords, module) {
  parts <- strsplit(trimws(coords), "\\s+x\\s+")
  rows  <- as.integer(sapply(parts, `[`, 1))
  cols  <- as.integer(sapply(parts, `[`, 2))
  ord   <- order(rows, cols)
  list(coords = coords[ord],
       ids    = paste0("M", rows[ord], "x", cols[ord], "_", module))
}

j_res      <- make_ids(sort(unique(gl$Metagene[gl$Module == "J"])), "J")
MG_COORDS  <- j_res$coords
MG_IDS     <- j_res$ids
cat(sprintf("Module J: %d metagenes\n", length(MG_IDS)))

# gene sets
gene_sets <- setNames(
  lapply(MG_COORDS, function(mg) unique(trimws(gl$Symbol[gl$Metagene == mg]))),
  MG_IDS
)

# ── Cell-type groups ──────────────────────────────────────────────────────────
CT_GROUPS <- list(
  CD8_T = c("T_CD8_1","T_CD8_2","T_CD8_3","T_CD8_4"),
  Mac   = c("Mac_1","Mac_2","Mac_3","Mac_4")
)

# ── Load sc object ────────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc$subtype_display <- renamed

# ── Score all Module J metagenes ──────────────────────────────────────────────
cat("Scoring Module J metagenes...\n")
sc_feats <- rownames(sc)
for (mid in MG_IDS) {
  genes_in <- intersect(gene_sets[[mid]], sc_feats)
  pfx <- paste0("MG_", mid, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx, seed = 42)
  sc[[paste0("score_", mid)]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
}

meta <- sc@meta.data

cd8_subs   <- CT_GROUPS[["CD8_T"]]
mac_subs   <- CT_GROUPS[["Mac"]]
focus_subs <- c(cd8_subs, mac_subs)

# ── Top-quartile fractions ────────────────────────────────────────────────────
cat("Computing top-quartile fractions...\n")

count_df <- do.call(rbind, lapply(MG_IDS, function(mid) {
  thresh   <- quantile(meta[[paste0("score_", mid)]], 0.75, na.rm = TRUE)
  high_idx <- which(meta[[paste0("score_", mid)]] >= thresh)
  tab      <- table(meta$subtype_display[high_idx])
  data.frame(metagene = mid, subtype = names(tab),
             n_cells  = as.numeric(tab), stringsAsFactors = FALSE)
}))

frac_df <- count_df %>%
  group_by(metagene) %>%
  mutate(fraction = n_cells / sum(n_cells)) %>%
  ungroup()

# ── Palette ───────────────────────────────────────────────────────────────────
pal_display <- setNames(
  MANUSCRIPT_PALETTE,
  ifelse(names(MANUSCRIPT_PALETTE) %in% names(SUBTYPE_RENAME),
         SUBTYPE_RENAME[names(MANUSCRIPT_PALETTE)],
         names(MANUSCRIPT_PALETTE))
)

# ── Renorm CD8+Mac to 100% ────────────────────────────────────────────────────
frac_renorm <- frac_df %>%
  filter(subtype %in% focus_subs) %>%
  group_by(metagene) %>%
  mutate(fraction = fraction / sum(fraction)) %>%
  ungroup()

t_frac <- frac_renorm %>%
  filter(subtype %in% cd8_subs) %>%
  group_by(metagene) %>%
  summarise(CD8_T_fraction = sum(fraction), .groups = "drop") %>%
  mutate(Mac_fraction = 1 - CD8_T_fraction,
         metagene     = factor(metagene, levels = MG_IDS))

# ── Score-weighted fractions ──────────────────────────────────────────────────
cd8_idx <- which(meta$subtype_display %in% cd8_subs)
mac_idx  <- which(meta$subtype_display %in% mac_subs)

score_wt_raw <- do.call(rbind, lapply(MG_IDS, function(mid) {
  scores    <- meta[[paste0("score_", mid)]]
  cd8_score <- sum(pmax(scores[cd8_idx], 0))
  mac_score <- sum(pmax(scores[mac_idx], 0))
  total     <- cd8_score + mac_score
  data.frame(metagene      = mid,
             CD8_T_score_wt = cd8_score / total,
             Mac_score_wt   = mac_score / total,
             stringsAsFactors = FALSE)
}))

# ── Table: combined fractions ─────────────────────────────────────────────────
table_out <- t_frac %>%
  left_join(score_wt_raw, by = "metagene") %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  select(metagene, CD8_T_fraction, Mac_fraction, CD8_T_score_wt, Mac_score_wt)

cat("\nFraction table (Module J):\n")
print(as.data.frame(table_out))

write.csv(table_out,
          file.path(out_dir, "module_j_cd8mac_fractions.csv"),
          row.names = FALSE)
cat("Saved: module_j_cd8mac_fractions.csv\n")

# ── Plot A: stacked bar (subtypes) ────────────────────────────────────────────
focus_order <- focus_subs[focus_subs %in% unique(frac_renorm$subtype)]
pal <- pal_display[focus_order]
pal[is.na(pal)] <- "#AAAAAA"

frac_renorm$metagene <- factor(frac_renorm$metagene, levels = MG_IDS)
frac_renorm$subtype  <- factor(frac_renorm$subtype,  levels = rev(focus_order))

p_sub <- ggplot(frac_renorm, aes(x = metagene, y = fraction, fill = subtype)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = pal, name = "Subtype",
                    guide = guide_legend(ncol = 2)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "CD8 T vs Mac subtype composition — Module J metagenes",
    subtitle = "Top-quartile cells per metagene  |  renormalised to CD8+Mac = 100%",
    x = NULL, y = "Fraction of top-quartile cells (CD8+Mac)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 11),
    plot.subtitle   = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                   margin = margin(b = 8)),
    axis.text.x     = element_text(size = 7, face = "bold", angle = 45,
                                   hjust = 1),
    legend.position = "right",
    legend.text     = element_text(size = 7),
    legend.key.size = unit(0.35, "cm")
  )

ggsave(file.path(out_dir, "module_j_tcell_fraction_bar_subtypes.png"),
       p_sub, width = 14, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "module_j_tcell_fraction_bar_subtypes.pdf"),
       p_sub, width = 14, height = 6, bg = "white")
cat("Saved: module_j_tcell_fraction_bar_subtypes.png\n")

# ── Plot B: score-weighted bar ────────────────────────────────────────────────
score_wt_df <- score_wt_raw %>%
  tidyr::pivot_longer(cols = c(CD8_T_score_wt, Mac_score_wt),
                      names_to = "group", values_to = "fraction") %>%
  mutate(group = ifelse(group == "CD8_T_score_wt", "CD8_T", "Mac"),
         metagene = factor(metagene, levels = MG_IDS),
         group    = factor(group, levels = c("Mac", "CD8_T")))

p_wt <- ggplot(score_wt_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "Score-weighted CD8 vs Mac fraction — Module J metagenes",
    subtitle = "Sum of positive metagene scores per cell type",
    x = NULL, y = "Score-weighted fraction"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 11),
    plot.subtitle   = element_text(hjust = 0.5, size = 8.5, color = "grey40",
                                   margin = margin(b = 8)),
    axis.text.x     = element_text(size = 7, face = "bold", angle = 45,
                                   hjust = 1),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "module_j_cd8_mac_score_weighted.png"),
       p_wt, width = 14, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "module_j_cd8_mac_score_weighted.pdf"),
       p_wt, width = 14, height = 6, bg = "white")
cat("Saved: module_j_cd8_mac_score_weighted.png\n")
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_inf_spot_module_j_plots.sessionInfo.txt"))
})
