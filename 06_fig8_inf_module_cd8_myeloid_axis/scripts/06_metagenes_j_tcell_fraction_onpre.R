#!/usr/bin/env Rscript
# metagenes_j_tcell_fraction_onpre.R
#
# Reproduces the two Module J fraction barplots with Pre vs On separation:
#   1. Score-weighted CD8 vs Mac fraction (metagene_cd8_mac_score_weighted)
#   2. Subtype composition — CD8_T subtypes vs Mac subtypes (metagene_tcell_fraction_bar_subtypes)
#
# On/Pre assignment per cell:
#   Score each cell with AddModuleScore(on_genes) and AddModuleScore(pre_genes)
#   from Table_S3_DEG_on_vs_pre.xlsx.
#   Cell label = whichever score is higher (on_score > pre_score → "On-treatment").
#
# Layout: grouped/dodged bars — Pre and On side by side for each metagene.
#
# Outputs: results/figures/metagenes_j/single_cell/onpre/
#   metagene_cd8_mac_score_weighted_onpre.{png,pdf}
#   metagene_tcell_fraction_bar_subtypes_onpre.{png,pdf}

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(patchwork)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
csv_in   <- file.path(crc_base, "data/csv/metaGenes_28x40_33x40.csv")
out_dir  <- file.path(crc_base, "results/figures/metagenes_j/single_cell/onpre")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MG_IDS <- paste0("M", 28:33, "x40")

CD8_SUBS <- c("T_CD8_1","T_CD8_2","T_CD8_3","T_CD8_4")
MAC_SUBS  <- c("Mac_1","Mac_2","Mac_3","Mac_4")

TREAT_COLORS <- c("Pre-treatment" = "#2166AC", "On-treatment" = "#B2182B")

# ── 1. Load on/pre DEGs ───────────────────────────────────────────────────────
cat("Loading Table_S3 DEGs...\n")
deg_file <- file.path(crc_base, "papers/raw/Table_S3_DEG_on_vs_pre.xlsx")
up_df    <- as.data.frame(read_excel(deg_file, sheet = "upregulated"))
dn_df    <- as.data.frame(read_excel(deg_file, sheet = "downregulated"))
up_df    <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df    <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]
on_genes  <- as.character(up_df$symbol)
pre_genes <- as.character(dn_df$symbol)
cat(sprintf("  on_genes: %d  |  pre_genes: %d\n", length(on_genes), length(pre_genes)))

# ── 2. Load metagene gene lists ───────────────────────────────────────────────
cat("Reading metagene gene lists...\n")
raw    <- read.csv(csv_in, stringsAsFactors = FALSE)
mg_raw <- sort(unique(raw$Metagene))
gene_sets <- setNames(lapply(mg_raw, function(mg) {
  unique(trimws(raw$Symbol[raw$Metagene == mg]))
}), MG_IDS)

# ── 3. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc$subtype_display <- renamed

sc_feats <- rownames(sc)

# ── 4. Assign on/pre label per cell via AddModuleScore ────────────────────────
cat("Scoring on_genes and pre_genes per cell...\n")
on_use  <- intersect(on_genes,  sc_feats)
pre_use <- intersect(pre_genes, sc_feats)
cat(sprintf("  on_genes in sc: %d  |  pre_genes in sc: %d\n",
            length(on_use), length(pre_use)))

sc <- AddModuleScore(sc, features = list(on_use),  name = "on_sig",  seed = 42)
sc <- AddModuleScore(sc, features = list(pre_use), name = "pre_sig", seed = 42)

sc$treatment <- ifelse(sc$on_sig1 >= sc$pre_sig1, "On-treatment", "Pre-treatment")
cat("Treatment assignment:\n")
print(table(sc$treatment))

# ── 5. Score all 6 metagenes ──────────────────────────────────────────────────
cat("Scoring Module J metagenes...\n")
for (mid in MG_IDS) {
  genes_in <- intersect(gene_sets[[mid]], sc_feats)
  cat(sprintf("  %s: %d/%d genes\n", mid, length(genes_in), length(gene_sets[[mid]])))
  pfx <- paste0("MG_", mid, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx, seed = 42)
  sc[[paste0("score_", mid)]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
}

meta <- sc@meta.data

# ── 6. Plot 1: Score-weighted CD8 vs Mac fraction — separated by treatment ────
cat("Building score-weighted fraction plot (on/pre)...\n")

cd8_idx <- which(meta$subtype_display %in% CD8_SUBS)
mac_idx  <- which(meta$subtype_display %in% MAC_SUBS)

score_wt_df <- do.call(rbind, lapply(c("Pre-treatment", "On-treatment"), function(trt) {
  trt_cells <- which(meta$treatment == trt)
  cd8_t <- intersect(cd8_idx, trt_cells)
  mac_t <- intersect(mac_idx, trt_cells)

  do.call(rbind, lapply(MG_IDS, function(mid) {
    scores    <- meta[[paste0("score_", mid)]]
    cd8_score <- sum(pmax(scores[cd8_t], 0))
    mac_score <- sum(pmax(scores[mac_t], 0))
    total     <- cd8_score + mac_score
    data.frame(
      metagene  = mid,
      treatment = trt,
      group     = c("CD8_T", "Mac"),
      fraction  = if (total > 0) c(cd8_score / total, mac_score / total)
                  else c(0.5, 0.5)
    )
  }))
}))

score_wt_df$metagene  <- factor(score_wt_df$metagene,  levels = MG_IDS)
score_wt_df$treatment <- factor(score_wt_df$treatment,
                                 levels = c("Pre-treatment", "On-treatment"))
score_wt_df$group     <- factor(score_wt_df$group, levels = c("Mac", "CD8_T"))

cat("\nScore-weighted CD8 fraction by metagene × treatment:\n")
print(score_wt_df %>%
  filter(group == "CD8_T") %>%
  pivot_wider(names_from = treatment, values_from = fraction,
              id_cols = metagene))

make_wt_panel <- function(df, trt_label, show_legend = TRUE) {
  d <- df[df$treatment == trt_label, ]
  d$metagene <- factor(d$metagene, levels = MG_IDS)
  d$group    <- factor(d$group, levels = c("Mac", "CD8_T"))
  ggplot(d, aes(x = metagene, y = fraction, fill = group)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.25) +
    scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                      name = "Cell type", guide = guide_legend(reverse = TRUE)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = c(0, 0), limits = c(0, 1.05)) +
    labs(title = trt_label, x = NULL, y = "Score-weighted fraction") +
    theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold", hjust = 0.5, size = 11,
                                     color = ifelse(trt_label == "Pre-treatment",
                                                    "#2166AC", "#B2182B")),
      axis.text.x     = element_text(size = 10, face = "bold"),
      legend.position = if (show_legend) "right" else "none"
    )
}

p_wt_pre <- make_wt_panel(score_wt_df, "Pre-treatment", show_legend = FALSE)
p_wt_on  <- make_wt_panel(score_wt_df, "On-treatment",  show_legend = TRUE)

p_wt <- p_wt_pre / p_wt_on +
  plot_annotation(
    title    = "Score-weighted CD8 vs Mac fraction — Module J metagenes",
    subtitle = "Sum of positive metagene scores per cell type  |  Cells assigned On/Pre by AddModuleScore(on_genes) vs AddModuleScore(pre_genes)",
    theme = theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40",
                                   margin = margin(b = 6))
    )
  )

ggsave(file.path(out_dir, "metagene_cd8_mac_score_weighted_onpre.png"),
       p_wt, width = 10, height = 8, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "metagene_cd8_mac_score_weighted_onpre.pdf"),
       p_wt, width = 10, height = 8, bg = "white")
cat("Saved: metagene_cd8_mac_score_weighted_onpre.png\n")

# ── 7. Plot 2: Subtype composition (CD8+Mac) — separated by treatment ─────────
cat("Building subtype composition plot (on/pre)...\n")

pal_display <- setNames(
  MANUSCRIPT_PALETTE,
  ifelse(names(MANUSCRIPT_PALETTE) %in% names(SUBTYPE_RENAME),
         SUBTYPE_RENAME[names(MANUSCRIPT_PALETTE)],
         names(MANUSCRIPT_PALETTE))
)

focus_subs  <- c(CD8_SUBS, MAC_SUBS)
focus_order <- c(CD8_SUBS, MAC_SUBS)

sub_df <- do.call(rbind, lapply(c("Pre-treatment", "On-treatment"), function(trt) {
  trt_cells <- rownames(meta)[meta$treatment == trt]

  do.call(rbind, lapply(MG_IDS, function(mid) {
    score_col <- paste0("score_", mid)
    thresh    <- quantile(meta[[score_col]], 0.75, na.rm = TRUE)
    high_rows <- rownames(meta)[meta[[score_col]] >= thresh]
    pool      <- intersect(high_rows, trt_cells)

    subs_high <- meta$subtype_display[rownames(meta) %in% pool]
    subs_high <- subs_high[subs_high %in% focus_subs]
    if (length(subs_high) == 0) return(NULL)

    tab <- table(factor(subs_high, levels = focus_subs))
    tot <- sum(tab)
    data.frame(
      metagene  = mid,
      treatment = trt,
      subtype   = names(tab),
      fraction  = as.numeric(tab) / tot,
      stringsAsFactors = FALSE
    )
  }))
}))

# Renormalise within each metagene × treatment (CD8+Mac only)
sub_df <- sub_df %>%
  group_by(metagene, treatment) %>%
  mutate(fraction = fraction / sum(fraction)) %>%
  ungroup()

sub_df$metagene  <- factor(sub_df$metagene,  levels = MG_IDS)
sub_df$treatment <- factor(sub_df$treatment,
                            levels = c("Pre-treatment", "On-treatment"))
sub_df$subtype   <- factor(sub_df$subtype, levels = rev(focus_order))

pal <- pal_display[focus_order]
pal[is.na(pal)] <- "#AAAAAA"

cat("\nCD8 fraction (within CD8+Mac) by metagene × treatment:\n")
print(sub_df %>%
  filter(subtype %in% CD8_SUBS) %>%
  group_by(metagene, treatment) %>%
  summarise(CD8_frac = sum(fraction), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = CD8_frac))

make_sub_panel <- function(df, trt_label, pal, focus_order, show_legend = TRUE) {
  d <- df[df$treatment == trt_label, ]
  d$metagene <- factor(d$metagene, levels = MG_IDS)
  d$subtype  <- factor(d$subtype,  levels = rev(focus_order))
  ggplot(d, aes(x = metagene, y = fraction, fill = subtype)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.15) +
    scale_fill_manual(values = pal, name = "Subtype",
                      guide = guide_legend(ncol = 2, reverse = FALSE)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = c(0, 0), limits = c(0, 1.05)) +
    labs(title = trt_label, x = NULL, y = "Fraction (CD8 + Mac)") +
    theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold", hjust = 0.5, size = 11,
                                     color = ifelse(trt_label == "Pre-treatment",
                                                    "#2166AC", "#B2182B")),
      axis.text.x     = element_text(size = 10, face = "bold"),
      legend.position = if (show_legend) "right" else "none",
      legend.text     = element_text(size = 7),
      legend.key.size = unit(0.35, "cm")
    )
}

p_sub_pre <- make_sub_panel(sub_df, "Pre-treatment", pal, focus_order, show_legend = FALSE)
p_sub_on  <- make_sub_panel(sub_df, "On-treatment",  pal, focus_order, show_legend = TRUE)

p_sub <- p_sub_pre / p_sub_on +
  plot_annotation(
    title    = "Subtype composition across Module J metagenes (Pre vs On)",
    subtitle = "Top-quartile cells per metagene × treatment  |  CD8_T and Mac subtypes only  |  Cells assigned On/Pre by DEG module scores",
    theme = theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40",
                                   margin = margin(b = 6))
    )
  )

ggsave(file.path(out_dir, "metagene_tcell_fraction_bar_subtypes_onpre.png"),
       p_sub, width = 12, height = 10, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "metagene_tcell_fraction_bar_subtypes_onpre.pdf"),
       p_sub, width = 12, height = 10, bg = "white")
cat("Saved: metagene_tcell_fraction_bar_subtypes_onpre.png\n")

cat("\nDone. Outputs in:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_metagenes_j_tcell_fraction_onpre.sessionInfo.txt"))
})
