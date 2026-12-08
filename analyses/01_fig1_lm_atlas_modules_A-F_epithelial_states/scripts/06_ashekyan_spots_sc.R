#!/usr/bin/env Rscript
# Map Ashekyan et al. 2023 spot modules (A–F) onto single-cell UMAP.
# Source: data/csv/Group Overexpression Spots <X>.csv
# Outputs: 6 individual feature plots, 2×3 panel, dot plot × subtypes
# → results/figures/ashekyan_spots/single_cell/

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base <- Sys.getenv("CRC_ROOT", ".")
csv_dir  <- file.path(crc_base, "data", "csv")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "ashekyan_spots", "single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SPOT_IDS <- c("A", "B", "C", "D", "E", "F")
SPOT_LABELS <- c(
  A = "Spot A (Epithelium)",
  B = "Spot B (PRC2 / Metabolism)",
  C = "Spot C (Proliferation / Upper Crypt)",
  D = "Spot D (CIN / Chromosomal Instability)",
  E = "Spot E (Inflammation / Angiogenesis)",
  F = "Spot F (Healthy Liver / ALB+)"
)

RDBU <- rev(brewer.pal(11, "RdBu"))

# ── 1. Load spot gene lists ────────────────────────────────────────────────────
read_spot_genes <- function(spot) {
  f <- file.path(csv_dir, paste0("Group Overexpression Spots ", spot, ".csv"))
  first_line <- readLines(f, n = 1, warn = FALSE, encoding = "UTF-8")
  sep <- if (grepl(";", first_line)) ";" else ","
  df  <- read.csv(f, sep = sep, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  # locate Symbol column (case-insensitive, exact match preferred)
  sym_col <- grep("^[Ss]ymbol$", colnames(df), value = TRUE)
  if (!length(sym_col)) sym_col <- grep("[Ss]ymbol", colnames(df), value = TRUE)[1]
  if (!length(sym_col) || is.na(sym_col)) stop("Symbol column not found in Spot ", spot)
  syms <- trimws(as.character(df[[sym_col]]))
  unique(syms[!is.na(syms) & nzchar(syms) & syms != "NA"])
}

cat("Loading spot gene lists ...\n")
gene_sets <- setNames(lapply(SPOT_IDS, read_spot_genes), SPOT_IDS)
for (sp in SPOT_IDS) cat(sprintf("  Spot %s: %d genes\n", sp, length(gene_sets[[sp]])))

# ── 2. Load canonical single-cell object ──────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))
if (!"subtype_final" %in% colnames(sc@meta.data))
  stop("Column 'subtype_final' not found.")
Idents(sc) <- "subtype_final"
sc_feats <- rownames(sc)

# ── 3. AddModuleScore ─────────────────────────────────────────────────────────
cat("Scoring spots on single-cell data ...\n")
score_cols <- character(length(SPOT_IDS))
names(score_cols) <- SPOT_IDS

for (sp in SPOT_IDS) {
  genes_in <- intersect(gene_sets[[sp]], sc_feats)
  pct      <- round(100 * length(genes_in) / max(length(gene_sets[[sp]]), 1))
  cat(sprintf("  Spot %s: %d/%d genes found (%d%%)\n",
      sp, length(genes_in), length(gene_sets[[sp]]), pct))
  if (length(genes_in) < 5) { warning("Skipping Spot ", sp, ": <5 genes"); score_cols[sp] <- NA; next }

  tmp <- paste0("Aspot_", sp, "_tmp")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = tmp)
  col <- paste0(tmp, "1")
  sc[[paste0("score_Spot", sp)]] <- sc@meta.data[[col]]
  sc@meta.data[[col]]             <- NULL
  score_cols[sp]                  <- paste0("score_Spot", sp)
}

valid_spots <- SPOT_IDS[!is.na(score_cols[SPOT_IDS])]
score_cols  <- score_cols[valid_spots]
cat(sprintf("  %d spots scored.\n", length(valid_spots)))

# ── 4. Individual feature plots ────────────────────────────────────────────────
cat("Generating individual feature plots ...\n")
for (sp in valid_spots) {
  p <- FeaturePlot(sc, features = score_cols[sp], pt.size = 0.3, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(SPOT_LABELS[sp]) +
    theme(plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "right")
  ggsave(file.path(out_dir, paste0("featureplot_Spot", sp, ".png")),
         p, width = 6, height = 5, dpi = 200, bg = "white")
}
cat("  Individual plots saved.\n")

# ── 5. 2×3 combined panel ─────────────────────────────────────────────────────
cat("Generating 2x3 panel ...\n")
fp_list <- lapply(valid_spots, function(sp) {
  FeaturePlot(sc, features = score_cols[sp], pt.size = 0.1, order = TRUE) +
    scale_color_gradientn(colors = RDBU, name = "Score") +
    ggtitle(SPOT_LABELS[sp]) +
    theme(plot.title      = element_text(hjust = 0.5, size = 8, face = "bold"),
          legend.position = "none",
          axis.title      = element_blank(),
          axis.text       = element_blank(),
          axis.ticks      = element_blank())
})

panel <- wrap_plots(fp_list, ncol = 3) +
  plot_annotation(
    title = "Ashekyan 2023 Spot modules — Single-cell UMAP",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
  )
ggsave(file.path(out_dir, "featureplot_panel_all.png"),
       panel, width = 14, height = 9, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "featureplot_panel_all.pdf"),
       panel, width = 14, height = 9, bg = "white")
cat("  Panel saved.\n")

# ── 6. Dot plot — spots × subtypes ────────────────────────────────────────────
cat("Generating dot plot ...\n")
all_subtypes <- levels(factor(sc$subtype_final))
palette_sub  <- MANUSCRIPT_PALETTE[intersect(names(MANUSCRIPT_PALETTE), all_subtypes)]
ordered_subs <- c(names(palette_sub), setdiff(all_subtypes, names(palette_sub)))
sc$subtype_final <- factor(sc$subtype_final, levels = ordered_subs)
Idents(sc) <- "subtype_final"

dp <- DotPlot(sc, features = score_cols[valid_spots],
              group.by = "subtype_final", dot.scale = 6) +
  scale_color_gradientn(colors = RDBU, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  scale_x_discrete(labels = setNames(
    paste0("Spot ", valid_spots),
    score_cols[valid_spots]
  )) +
  labs(x = "Spot module", y = NULL,
       title = "Ashekyan 2023 Spot scores × cell subtypes") +
  theme_classic() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y  = element_text(size = 7),
        plot.title   = element_text(hjust = 0.5, face = "bold", size = 11),
        legend.position = "right")

ggsave(file.path(out_dir, "dotplot_spots_x_subtypes.png"),
       dp, width = 10, height = 14, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "dotplot_spots_x_subtypes.pdf"),
       dp, width = 10, height = 14, bg = "white")
cat("  Dot plot saved.\n")

cat("\nDone. Outputs:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_ashekyan_spots_sc.sessionInfo.txt"))
})
