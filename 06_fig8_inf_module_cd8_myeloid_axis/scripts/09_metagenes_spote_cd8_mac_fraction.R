#!/usr/bin/env Rscript
# metagenes_spote_cd8_mac_fraction.R
#
# For each of the 40 metagenes in SOM Spot E (Inflammation/Angiogenesis):
#   - Fetch all genes from Gene localization CSV
#   - Score all sc cells with AddModuleScore
#   - Compute score-weighted CD8 / (CD8 + Mac) fraction
#   - Plot stacked bar chart ordered by SOM position (row, then col)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
# oposSOM inputs are kept in this analysis folder (../tables relative to this script)
script_f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
som_dir  <- file.path(dirname(script_f), "..", "tables")
out_dir  <- file.path(crc_base, "results/figures/metagenes_spote/single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Identify Spot E metagenes ─────────────────────────────────────────────
cat("Reading Spot E gene list...\n")
spote_f  <- file.path(som_dir, "Overexpression Spots E.csv")
spote_df <- read.csv(spote_f, stringsAsFactors = FALSE, check.names = FALSE)
mg_col   <- grep("[Mm]etagene", colnames(spote_df), value = TRUE)[1]
spote_metagenes <- sort(unique(trimws(spote_df[[mg_col]])))
cat(sprintf("  %d unique metagenes in Spot E\n", length(spote_metagenes)))

# ── 2. Get all genes per Spot E metagene from Gene localization CSV ──────────
cat("Reading Gene localization CSV...\n")
loc_f  <- file.path(som_dir, "Gene localization.csv")
loc_df <- read.csv(loc_f, stringsAsFactors = FALSE, check.names = FALSE)
loc_mg_col  <- grep("[Mm]etagene", colnames(loc_df), value = TRUE)[1]
loc_sym_col <- grep("[Ss]ymbol", colnames(loc_df), value = TRUE)[1]
loc_id_col  <- grep("^ID$|^id$", colnames(loc_df), value = TRUE)[1]
cat(sprintf("  Gene localization: %d genes\n", nrow(loc_df)))

# For each Spot E metagene, collect gene symbols
gene_sets <- lapply(spote_metagenes, function(mg) {
  rows <- loc_df[trimws(loc_df[[loc_mg_col]]) == mg, ]
  syms <- trimws(rows[[loc_sym_col]])
  # fall back to ID if symbol is missing
  ids  <- trimws(rows[[loc_id_col]])
  res  <- ifelse(!is.na(syms) & nzchar(syms) & syms != "", syms, ids)
  unique(res[!is.na(res) & nzchar(res)])
})
names(gene_sets) <- spote_metagenes

sizes <- sapply(gene_sets, length)
cat(sprintf("  Gene set sizes: min=%d  median=%d  max=%d\n",
            min(sizes), median(sizes), max(sizes)))

# Keep only metagenes with ≥3 genes
keep <- names(sizes)[sizes >= 3]
gene_sets <- gene_sets[keep]
cat(sprintf("  Retained %d metagenes (≥3 genes)\n", length(keep)))

# ── 3. Load sc object ─────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc   <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
orig    <- as.character(sc$subtype_final)
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
sc$subtype_display <- renamed

# ── 4. CT groups ─────────────────────────────────────────────────────────────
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

# ── 5. Score each metagene and compute score-weighted fractions ───────────────
cat("Scoring Spot E metagenes...\n")
MG_IDS <- names(gene_sets)

score_wt_df <- do.call(rbind, lapply(MG_IDS, function(mg) {
  genes_in <- intersect(gene_sets[[mg]], sc_feats)
  if (length(genes_in) < 3) return(NULL)

  pfx <- paste0("SpotE_mg_tmp")
  sc_tmp <- AddModuleScore(sc, features = list(genes_in),
                           name = pfx, seed = 42)
  scores <- sc_tmp@meta.data[[paste0(pfx, "1")]]

  cd8_score <- sum(pmax(scores[cd8_idx], 0))
  mac_score <- sum(pmax(scores[mac_idx], 0))
  total     <- cd8_score + mac_score

  cat(sprintf("  %s: %d genes  CD8=%.1f  Mac=%.1f\n",
              mg, length(genes_in), cd8_score, mac_score))

  data.frame(
    metagene = mg,
    group    = c("CD8_T", "Mac"),
    fraction = if (total > 0) c(cd8_score / total, mac_score / total)
               else            c(0.5, 0.5)
  )
}))

# ── 6. Order by SOM position (row asc, then col asc) ─────────────────────────
# Metagene label format: "53 x 50" → row=53, col=50
parse_pos <- function(mg) {
  parts <- strsplit(trimws(mg), "\\s*x\\s*")[[1]]
  c(as.integer(parts[1]), as.integer(parts[2]))
}
pos_mat    <- t(sapply(MG_IDS, parse_pos))
mg_order   <- MG_IDS[order(pos_mat[,1], pos_mat[,2])]

score_wt_df$metagene <- factor(score_wt_df$metagene, levels = mg_order)
score_wt_df$group    <- factor(score_wt_df$group, levels = c("Mac", "CD8_T"))

cat("\nScore-weighted CD8 fraction per Spot E metagene:\n")
cd8_rows <- score_wt_df[score_wt_df$group == "CD8_T", c("metagene","fraction")]
cd8_rows <- cd8_rows[order(cd8_rows$metagene), ]
print(cd8_rows, row.names = FALSE)

# ── 7. Plot ───────────────────────────────────────────────────────────────────
p <- ggplot(score_wt_df, aes(x = metagene, y = fraction, fill = group)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(CD8_T = "#C0392B", Mac = "#2471A3"),
                    name = "Cell type", guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = c(0, 0), limits = c(0, 1.02)) +
  labs(
    title    = "Score-weighted CD8 vs Mac fraction — Spot E (INF) metagenes",
    subtitle = paste0("Sum of positive metagene scores  |  ",
                      length(MG_IDS), " Spot E metagenes ordered by SOM position (row, col)"),
    x = "Spot E metagene (SOM position)", y = "Score-weighted fraction"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40",
                                 margin = margin(b = 8)),
    axis.text.x   = element_text(size = 7, angle = 45, hjust = 1),
    legend.position = "right"
  )

out_png <- file.path(out_dir, "spote_metagenes_cd8_mac_score_weighted.png")
out_pdf <- file.path(out_dir, "spote_metagenes_cd8_mac_score_weighted.pdf")
ggsave(out_png, p, width = 14, height = 5, dpi = 200, bg = "white")
ggsave(out_pdf, p, width = 14, height = 5, bg = "white")
cat(sprintf("Saved: %s\n", out_png))
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "09_metagenes_spote_cd8_mac_fraction.sessionInfo.txt"))
})
