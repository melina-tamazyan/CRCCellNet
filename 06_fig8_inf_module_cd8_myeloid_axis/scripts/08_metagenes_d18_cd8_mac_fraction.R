#!/usr/bin/env Rscript
# metagenes_d18_cd8_mac_fraction.R
#
# For each of the 28 D-modules from Konecny et al. 2026 (Tomas paper):
#   - Read gene list from Table_S2_D_modules.xlsx (Genes sheet)
#   - Score all sc cells with AddModuleScore
#   - Compute score-weighted CD8 / (CD8 + Mac) fraction
#   - Plot stacked bars ordered by D-module (D1–D28), D18 (INF-spot) highlighted

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(readxl)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results/figures/metagenes_d18/single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

xlsx_f <- file.path(crc_base, "papers/raw/Table_S2_D_modules.xlsx")

# ── 1. Read all D-module gene lists ──────────────────────────────────────────
cat("Reading D-module gene lists from Table_S2_D_modules.xlsx...\n")
g <- read_excel(xlsx_f, sheet = "Genes")

# Each column = one D-module; column name format: "D18 (INF-spot)" or "D1"
d_cols <- colnames(g)

gene_sets <- lapply(d_cols, function(col) {
  genes <- na.omit(trimws(g[[col]]))
  genes[nzchar(genes)]
})
names(gene_sets) <- d_cols

# Canonical short D-module IDs (D1..D28), preserving order
short_ids <- sub("\\s*\\(.*\\)$", "", d_cols)  # strip " (INF-spot)" etc.
names(gene_sets) <- short_ids

# Build display labels with named spots in parentheses
named_spots <- c(
  D1 = "D1\n(LIV)",
  D7 = "D7\n(PRO)",
  D18 = "D18\n(INF)",
  D19 = "D19\n(LUN)",
  D21 = "D21\n(MES)"
)
display_labels <- ifelse(short_ids %in% names(named_spots),
                         named_spots[short_ids], short_ids)
names(display_labels) <- short_ids

sizes <- sapply(gene_sets, length)
cat(sprintf("  D-module sizes: min=%d  max=%d\n", min(sizes), max(sizes)))
keep <- names(sizes)[sizes >= 3]
gene_sets <- gene_sets[keep]
cat(sprintf("  Retained %d D-modules (>=3 genes)\n", length(keep)))

# ── 2. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc   <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc$subtype_display <- renamed

CT_GROUPS <- list(
  CD8_T = c("T_CD8_1","T_CD8_2","T_CD8_3","T_CD8_4"),
  Mac   = c("Mac_1","Mac_2","Mac_3","Mac_4")
)
cd8_subs <- CT_GROUPS[["CD8_T"]]
mac_subs  <- CT_GROUPS[["Mac"]]
meta      <- sc@meta.data
sc_feats  <- rownames(sc)

cd8_idx <- which(meta$subtype_display %in% cd8_subs)
mac_idx  <- which(meta$subtype_display %in% mac_subs)
cat(sprintf("  CD8 cells: %d  |  Mac cells: %d\n",
            length(cd8_idx), length(mac_idx)))

# ── 3. Score each D-module and compute score-weighted fractions ───────────────
cat("Scoring D-modules...\n")
MG_IDS <- names(gene_sets)

score_wt_df <- do.call(rbind, lapply(MG_IDS, function(mid) {
  genes_in <- intersect(gene_sets[[mid]], sc_feats)
  if (length(genes_in) < 3) return(NULL)

  sc_tmp <- AddModuleScore(sc, features = list(genes_in),
                           name = "Dmod_tmp", seed = 42)
  scores <- sc_tmp@meta.data[["Dmod_tmp1"]]

  cd8_score <- sum(pmax(scores[cd8_idx], 0))
  mac_score <- sum(pmax(scores[mac_idx], 0))
  total     <- cd8_score + mac_score

  cat(sprintf("  %s: %d genes  CD8=%.1f  Mac=%.1f\n",
              mid, length(genes_in), cd8_score, mac_score))

  data.frame(
    metagene = mid,
    group    = c("CD8_T", "Mac"),
    fraction = if (total > 0) c(cd8_score / total, mac_score / total)
               else c(0.5, 0.5)
  )
}))

# ── 4. Order D1..D28 numerically ─────────────────────────────────────────────
mg_num   <- as.integer(sub("D", "", MG_IDS))
mg_order <- MG_IDS[order(mg_num)]

score_wt_df$metagene <- factor(score_wt_df$metagene, levels = mg_order)
score_wt_df$group    <- factor(score_wt_df$group, levels = c("Mac", "CD8_T"))

# x-axis labels — highlight named spots
x_labels <- display_labels[mg_order]

cat("\nScore-weighted CD8 fraction per D-module:\n")
cd8_rows <- score_wt_df[score_wt_df$group == "CD8_T", ]
cd8_rows <- cd8_rows[order(as.integer(sub("D","",as.character(cd8_rows$metagene)))), ]
print(cd8_rows[, c("metagene","fraction")], row.names = FALSE)

# ── 5. Highlight D18 ─────────────────────────────────────────────────────────
# Bold x-axis labels for named spots
is_named <- names(x_labels) %in% names(named_spots)
face_vec  <- ifelse(is_named, "bold", "plain")
color_vec <- ifelse(names(x_labels) == "D18", "#C0392B", "grey20")

# ── 6. Plot ───────────────────────────────────────────────────────────────────
p <- ggplot(score_wt_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  scale_fill_manual(
    values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
    name   = "Cell type",
    guide  = guide_legend(reverse = TRUE)
  ) +
  scale_x_discrete(labels = x_labels) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0), limits = c(0, 1.02)
  ) +
  labs(
    title    = "Score-weighted CD8 vs Mac fraction — D-modules (Konecny et al. 2026)",
    subtitle = paste0(
      "28 D-modules scored in Wang cohort scRNA  |  ",
      "D18 = INF-spot (highlighted)  |  ",
      "Score-weighted fraction of positive scores"
    ),
    x = "D-module", y = "Score-weighted fraction"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 8, angle = 0, hjust = 0.5),
    legend.position = "right"
  )

# Add a subtle box around D18 bar
d18_pos <- which(mg_order == "D18")
p <- p +
  annotate("rect",
           xmin = d18_pos - 0.45, xmax = d18_pos + 0.45,
           ymin = 0, ymax = 1.02,
           fill = NA, color = "#C0392B", linewidth = 0.8, linetype = "dashed")

out_png <- file.path(out_dir, "d18_dmodules_cd8_mac_score_weighted.png")
out_pdf <- file.path(out_dir, "d18_dmodules_cd8_mac_score_weighted.pdf")
ggsave(out_png, p, width = 12, height = 5, dpi = 200, bg = "white")
ggsave(out_pdf, p, width = 12, height = 5, bg = "white")
cat(sprintf("Saved: %s\n", out_png))

# ── 7. Also save D18-only summary ────────────────────────────────────────────
d18_frac <- score_wt_df[score_wt_df$metagene == "D18", ]
cat("\nD18 (INF-spot) score-weighted fractions:\n")
print(as.data.frame(d18_frac), row.names = FALSE)

cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "08_metagenes_d18_cd8_mac_fraction.sessionInfo.txt"))
})
