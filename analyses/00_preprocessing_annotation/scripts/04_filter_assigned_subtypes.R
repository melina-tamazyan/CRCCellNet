#!/usr/bin/env Rscript
# filter_assigned_subtypes.R
#
# Labels cells as Assigned / Unassigned by a minimum-cell-count threshold,
# saves a UMAP showing both populations, then saves a filtered Seurat object
# containing only Assigned cells.
#
# Threshold: MIN_CELLS = 50 (subtypes with < 50 cells → Unassigned)
# Output RDS: data/rds/wang_subtypes_umap_filtered.rds
# Output plot: results/figures/qc/umap_assigned_unassigned.{png,pdf}

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr/manuscript_figure_utils.R"))

MIN_CELLS <- 50

# ── 1. Load ──────────────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

# ── 2. Identify low-count subtypes ───────────────────────────────────────────
subtype_vec <- as.character(sc[["subtype_final"]][, 1])
subtype_counts <- table(subtype_vec)

low_count  <- names(subtype_counts)[subtype_counts < MIN_CELLS]
high_count <- names(subtype_counts)[subtype_counts >= MIN_CELLS]

cat(sprintf("\nThreshold: MIN_CELLS = %d\n", MIN_CELLS))
cat(sprintf("  Assigned subtypes:   %d  (%d cells)\n",
            length(high_count), sum(subtype_counts[high_count])))
cat(sprintf("  Unassigned subtypes: %d  (%d cells)\n",
            length(low_count),  sum(subtype_counts[low_count])))

cat("\nUnassigned (low-count) subtypes:\n")
for (s in sort(low_count)) {
  cat(sprintf("  %-35s  %d cells\n", s, subtype_counts[s]))
}

# ── 3. Add assignment column ──────────────────────────────────────────────────
sc$assignment <- ifelse(subtype_vec %in% high_count, "Assigned", "Unassigned")
cat(sprintf("\nAssignment summary:\n"))
print(table(sc$assignment))

# ── 4. UMAP: Assigned vs Unassigned ──────────────────────────────────────────
out_dir <- file.path(crc_base, "results/figures/qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Draw Unassigned on top (plot Assigned first, Unassigned last)
cell_order <- c(which(sc$assignment == "Assigned"), which(sc$assignment == "Unassigned"))

umap_df <- data.frame(
  UMAP_1     = Embeddings(sc, "umap")[, 1],
  UMAP_2     = Embeddings(sc, "umap")[, 2],
  assignment = sc$assignment,
  stringsAsFactors = FALSE
)
umap_df <- umap_df[cell_order, ]

assign_colors <- c("Assigned" = "#4472C4", "Unassigned" = "#E74C3C")

p <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = assignment)) +
  geom_point(size = 0.25, alpha = 0.6, stroke = 0) +
  scale_color_manual(values = assign_colors,
                     guide = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  labs(
    title   = sprintf("Assigned vs Unassigned cells (MIN_CELLS = %d)", MIN_CELLS),
    subtitle = sprintf(
      "Assigned: %d subtypes, %d cells  |  Unassigned: %d subtypes, %d cells",
      length(high_count), sum(subtype_counts[high_count]),
      length(low_count),  sum(subtype_counts[low_count])
    ),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position      = "right",
    plot.title           = element_text(face = "bold", size = 13),
    plot.subtitle        = element_text(size = 10, color = "grey40"),
    axis.title           = element_text(size = 11),
    legend.text          = element_text(size = 12)
  )

ggsave(file.path(out_dir, "umap_assigned_unassigned.png"),
       p, width = 8, height = 6, dpi = 180)
ggsave(file.path(out_dir, "umap_assigned_unassigned.pdf"),
       p, width = 8, height = 6)
cat("  Saved: umap_assigned_unassigned.png/.pdf\n")

# ── 5. Save filtered object ───────────────────────────────────────────────────
out_rds <- file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds")

# Backup if it already exists
if (file.exists(out_rds)) {
  file.copy(out_rds, paste0(out_rds, ".bak"), overwrite = TRUE)
  cat("  Backed up existing filtered RDS\n")
}

assigned_cells <- colnames(sc)[sc$assignment == "Assigned"]
sc_filtered    <- sc[, assigned_cells]
cat(sprintf("\nFiltered object: %d cells, %d subtypes\n",
            ncol(sc_filtered), length(unique(sc_filtered$subtype_final))))

saveRDS(sc_filtered, out_rds)
cat(sprintf("  Saved: %s\n", out_rds))

cat("\nDone.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "04_filter_assigned_subtypes.sessionInfo.txt"))
})
