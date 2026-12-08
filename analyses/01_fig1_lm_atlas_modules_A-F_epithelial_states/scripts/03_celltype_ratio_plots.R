suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
})

ROOT   <- Sys.getenv("CRC_ROOT", ".")
source(file.path(ROOT, "scr/manuscript_figure_utils.R"))
outdir <- file.path(ROOT, "results/figures/celltype_ratios")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load and compute ──────────────────────────────────────────────────────
cat("Loading...\n")
sc     <- readRDS(file.path(ROOT, "data/rds/wang_subtypes_umap_filtered.rds"))
meta   <- sc@meta.data[, c("celltype", "subset")]
counts <- as.data.frame(table(subset = meta$subset, celltype = meta$celltype))
EPI_LABEL <- "Tumor / Epithelial"

ratios <- counts %>%
  group_by(subset) %>%
  mutate(epi_n = Freq[celltype == EPI_LABEL],
         ratio = Freq / epi_n) %>%
  filter(celltype != EPI_LABEL) %>%
  ungroup()

# Order by LM ratio descending
lm_order <- ratios %>%
  filter(subset == "Liver Metastases") %>%
  arrange(desc(ratio)) %>%
  pull(celltype) %>% as.character()

ratios$celltype <- factor(ratios$celltype, levels = lm_order)
ratios$subset   <- factor(ratios$subset,
                           levels = c("Liver Metastases", "Primary CRC"))

cat("\nRatio table:\n")
print(ratios %>% arrange(subset, desc(ratio)) %>%
      select(subset, celltype, n_celltype=Freq, n_epi=epi_n, ratio))

SITE_COLS <- c("Liver Metastases" = "#D95F02", "Primary CRC" = "#1B7DB8")
CT_COLS   <- CELLTYPE_PALETTE[as.character(levels(ratios$celltype))]

# ── 2. Plot 1: Lollipop faceted (two rows) ──────────────────────────────────
p1 <- ggplot(ratios, aes(x = celltype, y = ratio)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_segment(aes(xend = celltype, y = 0, yend = ratio, color = celltype),
               linewidth = 1.4, alpha = 0.6) +
  geom_point(aes(color = celltype), size = 5) +
  geom_text(aes(label = sprintf("%.2f", ratio)), vjust = -1, size = 3, color = "grey20") +
  facet_wrap(~subset, ncol = 1) +
  scale_color_manual(values = CT_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Cell type abundance per tumor cell",
       x = NULL, y = "Cells per Tumor/Epithelial cell") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text        = element_text(face = "bold", size = 12),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
        axis.text.x       = element_text(angle = 30, hjust = 1, size = 10))

ggsave(file.path(outdir, "ratio_lollipop_faceted.png"), p1,
       width = 8, height = 7, dpi = 200, bg = "white")
cat("Saved ratio_lollipop_faceted.png\n")

# ── 3. Plot 2: Grouped bar ───────────────────────────────────────────────────
p2 <- ggplot(ratios, aes(x = celltype, y = ratio, fill = subset)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  scale_fill_manual(values = SITE_COLS, name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Cell type abundance per tumor cell",
       x = NULL, y = "Cells per Tumor/Epithelial cell") +
  theme_classic(base_size = 12) +
  theme(legend.position  = "top",
        legend.text      = element_text(size = 17),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
        plot.title        = element_text(size = 20, face = "bold"),
        axis.title.y      = element_text(size = 26, face = "bold"),
        axis.text.x       = element_text(angle = 30, hjust = 1, size = 18),
        axis.text.y       = element_text(size = 17))

ggsave(file.path(outdir, "ratio_grouped_bar.png"), p2,
       width = 10, height = 6.5, dpi = 200, bg = "white")
cat("Saved ratio_grouped_bar.png\n")

# ── 4. Plot 3: Slope chart ───────────────────────────────────────────────────
slope_labs <- ratios %>%
  mutate(x_pos = as.numeric(subset),
         hjust_val = ifelse(subset == "Liver Metastases", 1.15, -0.15))

p3 <- ggplot(ratios, aes(x = subset, y = ratio,
                          group = celltype, color = celltype)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_line(linewidth = 1.4) +
  geom_point(size = 5) +
  geom_text_repel(data = filter(ratios, subset == "Liver Metastases"),
                  aes(label = celltype), hjust = 1, direction = "y",
                  nudge_x = -0.07, segment.size = 0.3, size = 3.2,
                  show.legend = FALSE) +
  scale_color_manual(values = CT_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Per-tumor-cell ratio: LM vs Primary CRC",
       x = NULL, y = "Cells per Tumor/Epithelial cell") +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
        axis.text.x        = element_text(size = 11, face = "bold"))

ggsave(file.path(outdir, "ratio_slope_chart.png"), p3,
       width = 7, height = 5, dpi = 200, bg = "white")
cat("Saved ratio_slope_chart.png\n")

# ── 5. Plot 4: Log2 fold difference diverging bar ───────────────────────────
lfc <- ratios %>%
  pivot_wider(id_cols = celltype, names_from = subset, values_from = ratio) %>%
  mutate(log2FC    = log2(`Liver Metastases` / `Primary CRC`),
         direction = ifelse(log2FC > 0, "LM enriched", "pCRC enriched")) %>%
  arrange(log2FC) %>%
  mutate(celltype = factor(celltype, levels = as.character(celltype)))

cat("\nLog2FC table:\n")
print(lfc %>% select(celltype, LM=`Liver Metastases`, pCRC=`Primary CRC`, log2FC))

p4 <- ggplot(lfc, aes(y = celltype, x = log2FC, fill = direction)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.7) +
  geom_text(aes(label  = sprintf("%+.2f", log2FC),
                hjust  = ifelse(log2FC >= 0, -0.15, 1.15)),
            size = 3.8, color = "grey15") +
  scale_fill_manual(values = c("LM enriched" = "#D95F02",
                                "pCRC enriched" = "#1B7DB8"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.25))) +
  labs(title = "Enrichment per tumor cell: LM vs Primary CRC",
       subtitle = "log₂(ratio_LM / ratio_pCRC)",
       y = NULL, x = "log₂ fold difference") +
  theme_classic(base_size = 12) +
  theme(legend.position  = "top",
        panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3))

ggsave(file.path(outdir, "ratio_log2FC_bar.png"), p4,
       width = 6, height = 5, dpi = 200, bg = "white")
cat("Saved ratio_log2FC_bar.png\n")

# ── 6. Combined panel ────────────────────────────────────────────────────────
panel <- (p1 | (p2 / p3 / p4)) +
  plot_layout(widths = c(1.1, 1)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(face = "bold", size = 14)))

ggsave(file.path(outdir, "ratio_panel_all.png"), panel,
       width = 18, height = 12, dpi = 200, bg = "white")
cat("Saved ratio_panel_all.png\n")

cat("\nDone. Outputs in:", outdir, "\n")

# ── 7. Poisson rate test (count-level, no pseudobulk) ────────────────────────
cat("\n\n── Section 7: Poisson rate comparison LM vs pCRC ──\n")

tables_dir <- file.path(ROOT, "results/tables/celltype_ratios")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

# Aggregate counts across ALL cells per group (no per-sample aggregation)
agg <- as.data.frame(table(subset = meta$subset, celltype = meta$celltype))
epi_totals <- agg %>%
  filter(celltype == EPI_LABEL) %>%
  select(subset, n_epi = Freq)

# For each cell type: rate = count / n_epi, 95% Poisson CI, Poisson rate test
ct_levels <- setdiff(unique(as.character(agg$celltype)), EPI_LABEL)

stats_ct <- lapply(ct_levels, function(ct) {
  lm_k  <- agg$Freq[agg$celltype == ct & agg$subset == "Liver Metastases"]
  pc_k  <- agg$Freq[agg$celltype == ct & agg$subset == "Primary CRC"]
  lm_m  <- epi_totals$n_epi[epi_totals$subset == "Liver Metastases"]
  pc_m  <- epi_totals$n_epi[epi_totals$subset == "Primary CRC"]

  # 95% Poisson exact CIs per group (ci = [lower, upper] for rate = k/m)
  ci_lm <- poisson.test(lm_k, lm_m)$conf.int
  ci_pc <- poisson.test(pc_k, pc_m)$conf.int

  # Two-sample Poisson rate ratio test
  pt  <- poisson.test(c(lm_k, pc_k), c(lm_m, pc_m))

  data.frame(
    celltype   = ct,
    rate_LM    = lm_k / lm_m,  ci_lo_LM  = ci_lm[1], ci_hi_LM  = ci_lm[2],
    rate_pCRC  = pc_k / pc_m,  ci_lo_pCRC= ci_pc[1], ci_hi_pCRC= ci_pc[2],
    n_LM = lm_k, m_LM = lm_m, n_pCRC = pc_k, m_pCRC = pc_m,
    rate_ratio = pt$estimate,
    p_val      = pt$p.value
  )
}) %>% bind_rows() %>%
  mutate(
    p_adj = p.adjust(p_val, method = "BH"),
    sig   = case_when(p_adj < 0.001 ~ "***",
                      p_adj < 0.01  ~ "**",
                      p_adj < 0.05  ~ "*",
                      TRUE          ~ "ns")
  )

cat("\n── Poisson rate test (BH-adjusted) ──\n")
print(stats_ct[, c("celltype", "rate_LM", "rate_pCRC",
                    "rate_ratio", "p_val", "p_adj", "sig")])

write.csv(stats_ct, file.path(tables_dir, "ratio_stats_poisson.csv"),
          row.names = FALSE)
cat("Saved", file.path(tables_dir, "ratio_stats_poisson.csv"), "\n")

# ── 8. Grouped bar with 95% Poisson CI and significance ──────────────────────

plot_ct <- bind_rows(
  stats_ct %>% transmute(celltype, subset = "Liver Metastases",
                          rate = rate_LM, ci_lo = ci_lo_LM, ci_hi = ci_hi_LM),
  stats_ct %>% transmute(celltype, subset = "Primary CRC",
                          rate = rate_pCRC, ci_lo = ci_lo_pCRC, ci_hi = ci_hi_pCRC)
) %>%
  mutate(subset   = factor(subset, levels = c("Liver Metastases", "Primary CRC")),
         celltype = factor(celltype, levels = lm_order))

sig_pos <- stats_ct %>%
  mutate(y_top    = pmax(ci_hi_LM, ci_hi_pCRC),
         celltype = factor(celltype, levels = lm_order)) %>%
  select(celltype, y_top, sig)

p5 <- ggplot(plot_ct, aes(x = celltype, y = rate, fill = subset)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                position = position_dodge(width = 0.72),
                width = 0.25, linewidth = 0.6, color = "grey30") +
  geom_hline(yintercept = 1, linetype = "dashed",
             color = "grey40", linewidth = 0.6) +
  geom_text(data = sig_pos,
            aes(x = celltype, y = y_top * 1.05, label = sig),
            inherit.aes = FALSE, size = 5.5, fontface = "bold", vjust = 0) +
  scale_fill_manual(values = SITE_COLS, name = NULL) +
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.2))) +
  labs(title = "Cell type abundance per tumor cell",
       subtitle = "95% Poisson CI; Poisson rate test, BH-adjusted (* p<0.05  ** p<0.01  *** p<0.001)",
       x = NULL, y = "Cells per Tumor/Epithelial cell") +
  theme_classic(base_size = 12) +
  theme(legend.position    = "top",
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
        axis.text.x        = element_text(angle = 30, hjust = 1, size = 10))

ggsave(file.path(outdir, "ratio_grouped_bar_stats.png"), p5,
       width = 8, height = 6, dpi = 200, bg = "white")
cat("Saved ratio_grouped_bar_stats.png\n")

cat("\nAll done. Outputs in:", outdir, "and", tables_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "03_celltype_ratio_plots.sessionInfo.txt"))
})
