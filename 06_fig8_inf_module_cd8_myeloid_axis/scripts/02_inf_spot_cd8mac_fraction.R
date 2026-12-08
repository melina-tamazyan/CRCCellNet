#!/usr/bin/env Rscript
# inf_spot_cd8mac_fraction.R
#
# For each metagene containing INF spot genes, score all cells and compute
# the fraction of CD8 T cells and Macrophages among top-quartile cells.
# INF genes: IFNG, CXCL10, EOMES, BTN3A3, CD74, ARHGAP20, ABI3BP, RUNX1T1, CHRDL1, FBLN5
# These map to 8 metagenes across Modules J and L.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results/figures/metagenes_j/single_cell/inf_spot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── INF spot metagenes (from Gene_localization.csv cross-reference) ───────────
INF_METAGENES <- c("31 x 40", "32 x 40", "33 x 38", "33 x 40",  # Module J
                   "38 x 40", "39 x 40", "40 x 38", "40 x 40")  # Module L

gl <- read.csv(file.path(crc_base, "data/csv/Gene_localization.csv"),
               stringsAsFactors = FALSE)

# genes per metagene (full gene set, not just INF genes)
metagene_genes <- lapply(INF_METAGENES, function(mg) {
  genes <- gl$Symbol[gl$Metagene == mg]
  genes[nchar(genes) > 0]
})
names(metagene_genes) <- INF_METAGENES

# ── Load single-cell object ───────────────────────────────────────────────────
cat("Loading single-cell object...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))

# short subtype labels and broad cell type
cd8_subtypes <- grep("T.CD8|Tex.CD8", unique(sc$subtype_final), value = TRUE)
mac_subtypes  <- grep("^Mac ", unique(sc$subtype_final), value = TRUE)
cat("CD8 subtypes:", paste(cd8_subtypes, collapse=", "), "\n")
cat("Mac subtypes:",  paste(mac_subtypes,  collapse=", "), "\n")

# ── Score cells per metagene and compute CD8/Mac fraction ────────────────────
cat("Scoring metagenes...\n")

results <- do.call(rbind, lapply(INF_METAGENES, function(mg) {
  genes   <- metagene_genes[[mg]]
  present <- intersect(genes, rownames(sc))
  if (length(present) < 3) {
    cat(sprintf("  %s: only %d genes found, skipping\n", mg, length(present)))
    return(NULL)
  }

  # AddModuleScore
  sc_tmp <- AddModuleScore(sc, features = list(present),
                           name = "mg_score", nbin = 20)
  score_col <- "mg_score1"

  # top-quartile cells
  q75   <- quantile(sc_tmp@meta.data[[score_col]], 0.75)
  top_q <- sc_tmp@meta.data[sc_tmp@meta.data[[score_col]] > q75, ]

  n_total <- nrow(top_q)
  n_cd8   <- sum(top_q$subtype_final %in% cd8_subtypes)
  n_mac   <- sum(top_q$subtype_final %in% mac_subtypes)

  cat(sprintf("  %s: %d top-q cells, CD8=%d (%.1f%%), Mac=%d (%.1f%%)\n",
    mg, n_total, n_cd8, n_cd8/n_total*100, n_mac, n_mac/n_total*100))

  data.frame(
    metagene = mg,
    module   = gl$Module[gl$Metagene == mg][1],
    n_cells  = n_total,
    cd8_frac = n_cd8 / n_total * 100,
    mac_frac = n_mac / n_total * 100,
    stringsAsFactors = FALSE
  )
}))

# ── Save table ─────────────────────────────────────────────────────────────────
write.csv(results, file.path(out_dir, "inf_spot_cd8mac_fraction.csv"),
          row.names = FALSE)
cat("\nTable:\n"); print(results)

# ── Plot ───────────────────────────────────────────────────────────────────────
plot_df <- results %>%
  tidyr::pivot_longer(cols = c(cd8_frac, mac_frac),
                      names_to = "cell_type", values_to = "fraction") %>%
  mutate(
    cell_type = ifelse(cell_type == "cd8_frac", "T CD8+", "Macrophage"),
    metagene  = factor(metagene, levels = INF_METAGENES),
    module_label = paste0(metagene, "\n(", module, ")")
  )

# order metagenes by module label
plot_df$metagene_label <- factor(
  paste0(plot_df$metagene, "\n(", plot_df$module, ")"),
  levels = unique(paste0(results$metagene, "\n(", results$module, ")"))
)

COLORS <- c("T CD8+" = "#E63946", "Macrophage" = "#457B9D")

p <- ggplot(plot_df, aes(x = metagene_label, y = fraction, fill = cell_type)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  scale_fill_manual(values = COLORS, name = NULL) +
  scale_y_continuous(labels = function(x) paste0(round(x, 1), "%"), expand = c(0, 0)) +
  labs(
    x = "Metagene (Module)",
    y = "% of top-quartile cells",
    title = "INF spot — CD8 T cell vs Macrophage fraction\n(top-quartile cells per metagene)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x    = element_text(size = 9, lineheight = 0.85),
    legend.position = "top",
    plot.title     = element_text(hjust = 0.5, face = "bold", size = 11),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3)
  )

ggsave(file.path(out_dir, "inf_spot_cd8mac_fraction.png"),
       p, width = 9, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "inf_spot_cd8mac_fraction.pdf"),
       p, width = 9, height = 5, bg = "white")
cat("Saved: inf_spot_cd8mac_fraction.png\n")
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_inf_spot_cd8mac_fraction.sessionInfo.txt"))
})
