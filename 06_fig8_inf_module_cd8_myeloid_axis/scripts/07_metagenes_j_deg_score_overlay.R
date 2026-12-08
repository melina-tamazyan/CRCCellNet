#!/usr/bin/env Rscript
# metagenes_j_deg_score_overlay.R
#
# For each Module J metagene (M28x40–M33x40), takes top-quartile cells and shows:
#   Panel A: Score-weighted CD8 vs Mac fraction (all cells, no on/pre split)
#   Panel B: Mean on/pre DEG treatment score (on_sig - pre_sig) for CD8_T and Mac
#            separately — positive = on-treatment-like, negative = pre-treatment-like
#
# On/pre score = AddModuleScore(on_genes) - AddModuleScore(pre_genes)
# from Table_S3_DEG_on_vs_pre.xlsx (all upregulated / downregulated genes).
#
# This asks: as the metagene gradient shifts from Mac (M28) to CD8 (M33),
# do the cells in each compartment become more on-treatment-like?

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
out_dir  <- file.path(crc_base, "results/figures/metagenes_j/single_cell/deg_score")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MG_IDS   <- paste0("M", 28:33, "x40")
CD8_SUBS <- c("T_CD8_1","T_CD8_2","T_CD8_3","T_CD8_4")
MAC_SUBS <- c("Mac_1","Mac_2","Mac_3","Mac_4")

# ── 1. DEGs ───────────────────────────────────────────────────────────────────
cat("Loading Table_S3 DEGs...\n")
deg_file <- file.path(crc_base, "papers/raw/Table_S3_DEG_on_vs_pre.xlsx")
up_df    <- as.data.frame(read_excel(deg_file, sheet = "upregulated"))
dn_df    <- as.data.frame(read_excel(deg_file, sheet = "downregulated"))
up_df    <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df    <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]
on_genes  <- as.character(up_df$symbol)
pre_genes <- as.character(dn_df$symbol)
cat(sprintf("  on_genes: %d  |  pre_genes: %d\n", length(on_genes), length(pre_genes)))

# ── 2. Metagene gene lists ────────────────────────────────────────────────────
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

# ── 4. Score on/pre DEG programs ─────────────────────────────────────────────
cat("Scoring on/pre DEG programs...\n")
on_use  <- intersect(on_genes,  sc_feats)
pre_use <- intersect(pre_genes, sc_feats)
cat(sprintf("  on_genes in sc: %d  |  pre_genes in sc: %d\n",
            length(on_use), length(pre_use)))

sc <- AddModuleScore(sc, features = list(on_use),  name = "on_sig",  seed = 42)
sc <- AddModuleScore(sc, features = list(pre_use), name = "pre_sig", seed = 42)

# Continuous treatment score: positive = on-treatment-like
sc$trt_score <- sc$on_sig1 - sc$pre_sig1

cat(sprintf("  trt_score range: %.3f to %.3f  |  mean: %.3f\n",
            min(sc$trt_score), max(sc$trt_score), mean(sc$trt_score)))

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

cd8_idx <- which(meta$subtype_display %in% CD8_SUBS)
mac_idx  <- which(meta$subtype_display %in% MAC_SUBS)

# ── 6. Per-metagene: score-weighted fraction + mean DEG score ─────────────────
cat("Computing per-metagene statistics...\n")

results <- do.call(rbind, lapply(MG_IDS, function(mid) {
  score_col <- paste0("score_", mid)
  thresh    <- quantile(meta[[score_col]], 0.75, na.rm = TRUE)
  high_idx  <- which(meta[[score_col]] >= thresh)

  # Score-weighted CD8 vs Mac fraction (all top-quartile cells)
  scores     <- meta[[score_col]]
  cd8_h      <- intersect(cd8_idx, high_idx)
  mac_h      <- intersect(mac_idx, high_idx)
  cd8_score  <- sum(pmax(scores[cd8_h], 0))
  mac_score  <- sum(pmax(scores[mac_h], 0))
  total      <- cd8_score + mac_score
  cd8_frac   <- if (total > 0) cd8_score / total else 0.5
  mac_frac   <- 1 - cd8_frac

  # Mean DEG treatment score per cell type in top-quartile pool
  trt <- meta$trt_score
  cd8_trt_mean <- if (length(cd8_h) > 0) mean(trt[cd8_h]) else NA_real_
  mac_trt_mean <- if (length(mac_h) > 0) mean(trt[mac_h]) else NA_real_

  cat(sprintf("  %s: CD8_frac=%.2f | CD8 trt=%.3f (n=%d) | Mac trt=%.3f (n=%d)\n",
              mid, cd8_frac,
              cd8_trt_mean, length(cd8_h),
              mac_trt_mean, length(mac_h)))

  data.frame(
    metagene     = mid,
    cd8_frac     = cd8_frac,
    mac_frac     = mac_frac,
    cd8_trt_mean = cd8_trt_mean,
    mac_trt_mean = mac_trt_mean,
    n_cd8        = length(cd8_h),
    n_mac        = length(mac_h)
  )
}))

results$metagene <- factor(results$metagene, levels = MG_IDS)

cat("\nSummary table:\n")
print(results[, c("metagene","cd8_frac","cd8_trt_mean","mac_trt_mean","n_cd8","n_mac")],
      row.names = FALSE)

# ── 7. Panel A: Score-weighted CD8 vs Mac fraction ───────────────────────────
frac_long <- results %>%
  select(metagene, cd8_frac, mac_frac) %>%
  pivot_longer(c(cd8_frac, mac_frac), names_to = "group", values_to = "fraction") %>%
  mutate(group = recode(group, cd8_frac = "CD8_T", mac_frac = "Mac"),
         group = factor(group, levels = c("Mac", "CD8_T")))

p_frac <- ggplot(frac_long, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.05)) +
  labs(title = "A. Score-weighted CD8 vs Mac fraction",
       x = NULL, y = "Score-weighted fraction") +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 11),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

# ── 8. Panel B: Mean DEG treatment score per cell type ───────────────────────
score_long <- results %>%
  select(metagene, cd8_trt_mean, mac_trt_mean) %>%
  pivot_longer(c(cd8_trt_mean, mac_trt_mean),
               names_to = "group", values_to = "trt_score") %>%
  mutate(group = recode(group, cd8_trt_mean = "CD8_T", mac_trt_mean = "Mac"),
         group = factor(group, levels = c("CD8_T", "Mac")))

p_score <- ggplot(score_long, aes(x = metagene, y = trt_score,
                                   color = group, group = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3.5, shape = 21, fill = "white", stroke = 1.5) +
  scale_color_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                     name = "Cell type") +
  scale_y_continuous(breaks = scales::pretty_breaks(5)) +
  labs(
    title = "B. Mean on/pre DEG treatment score (on_sig − pre_sig)",
    subtitle = "Positive = on-treatment-like  |  Top-quartile cells per metagene",
    x = "Metagene", y = "Mean treatment score"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8, color = "grey40", margin = margin(b = 4)),
    axis.text.x   = element_text(size = 11, face = "bold"),
    legend.position = "right"
  )

# ── 9. Combine panels ─────────────────────────────────────────────────────────
p_combined <- p_frac / p_score +
  plot_layout(heights = c(1.4, 1), guides = "collect") &
  theme(legend.position = "right")

p_combined <- p_combined +
  plot_annotation(
    title    = "Module J metagenes — CD8/Mac gradient × on/pre DEG treatment score",
    subtitle = paste0(
      "Top-quartile cells per metagene  |  ",
      "Treatment score = AddModuleScore(on_genes) − AddModuleScore(pre_genes)  |  ",
      "HR down = better OS (M28→M33)"
    ),
    theme = theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40",
                                   margin = margin(b = 6))
    )
  )

ggsave(file.path(out_dir, "metagene_j_cd8mac_deg_score.png"),
       p_combined, width = 10, height = 8, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "metagene_j_cd8mac_deg_score.pdf"),
       p_combined, width = 10, height = 8, bg = "white")
cat("\nSaved: metagene_j_cd8mac_deg_score.png\n")
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_metagenes_j_deg_score_overlay.sessionInfo.txt"))
})
