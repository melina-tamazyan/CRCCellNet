suppressPackageStartupMessages({
  library(CellChat)
  library(ComplexHeatmap)
  library(circlize)
  library(dplyr)
  library(tidyr)
})

crc_base <- path.expand(Sys.getenv("CRC_ROOT", "."))
ckpt     <- file.path(crc_base, "data", "rds",
                      "cellchat_spatial_wang_subtype.RData")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading CellChat data ...\n")
cellchat.list <- readRDS(ckpt)
cat("Samples:", paste(names(cellchat.list), collapse = ", "), "\n")

# ── Score all L-R interactions across every sample ────────────────────────────
score_all <- lapply(names(cellchat.list), function(samp) {
  df <- tryCatch(
    subsetCommunication(cellchat.list[[samp]], slot.name = "net",
                        thresh = 0.05),   # keep only statistically significant interactions
    error = function(e) { message("Skipping ", samp, ": ", conditionMessage(e)); NULL }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  # Resolve column name before filtering (length must match after filter)
  iname_col <- if ("interaction_name_2" %in% colnames(df)) "interaction_name_2"
               else "interaction_name"

  df %>%
    filter(source != target) %>%
    filter(prob > 0.01) %>%             # remove weak background interactions
    mutate(
      score = prob,                     # thresh=0.05 already guarantees significance; rank by biological strength
      label = paste0(.data[[iname_col]], "  (", source, " → ", target, ")"),
      sample = samp
    ) %>%
    select(label, pathway_name, score, sample)
}) %>% bind_rows()

cat("Total scored interactions:", nrow(score_all), "\n")
cat("Unique labels:", dplyr::n_distinct(score_all$label), "\n")

# ── Select global top 100 by max score across any sample ─────────────────────
top100_labels <- score_all %>%
  group_by(label) %>%
  summarise(max_score = max(score), .groups = "drop") %>%
  slice_max(max_score, n = 100, with_ties = FALSE) %>%
  pull(label)

cat("Top 100 interactions selected\n")

# ── Build matrix: rows = interaction, columns = samples ───────────────────────
mat_wide <- score_all %>%
  filter(label %in% top100_labels) %>%
  pivot_wider(
    id_cols     = label,
    names_from  = sample,
    values_from = score,
    values_fn   = max,          # keep highest score if duplicated
    values_fill = 0
  )

col_order <- intersect(c("C1", "C2", "C3", "C4", "L1", "L2"), colnames(mat_wide))
mat <- as.matrix(mat_wide[, col_order, drop = FALSE])
rownames(mat) <- mat_wide$label

# Sort rows: highest max-score first
mat <- mat[order(apply(mat, 1, max), decreasing = TRUE), ]

# ── Pathway annotation (right side) ──────────────────────────────────────────
pathway_map <- score_all %>%
  filter(label %in% rownames(mat)) %>%
  select(label, pathway_name) %>%
  distinct() %>%
  group_by(label) %>%
  slice(1) %>%
  ungroup()

pathway_vec <- pathway_map$pathway_name[match(rownames(mat), pathway_map$label)]

# ── Color scale: cap at 95th pctile to avoid outlier domination ───────────────
pos_vals <- mat[mat > 0]
cap_val  <- if (length(pos_vals) > 0) quantile(pos_vals, 0.95) else 1
col_fun  <- colorRamp2(c(0, cap_val / 2, cap_val),
                       c("grey97", "#FC8D59", "#B2182B"))

# ── Column annotation: colon primary vs liver met ─────────────────────────────
site_labels <- ifelse(col_order %in% c("C1", "C2", "C3", "C4"),
                      "Colon", "Liver met")
ha_col <- HeatmapAnnotation(
  Site = site_labels,
  col  = list(Site = c("Colon" = "#4DAF4A", "Liver met" = "#E41A1C")),
  annotation_name_side = "left",
  annotation_name_gp   = gpar(fontsize = 9)
)

# ── Row annotation: signaling pathway ────────────────────────────────────────
ha_row <- rowAnnotation(
  Pathway = anno_text(pathway_vec,
                      gp = gpar(fontsize = 7)),
  width   = unit(2.5, "cm")
)

# ── Heatmap ──────────────────────────────────────────────────────────────────
ht <- Heatmap(
  mat,
  name             = "Interaction\nprob",
  col              = col_fun,
  top_annotation   = ha_col,
  right_annotation = ha_row,
  cluster_rows     = TRUE,
  cluster_columns  = FALSE,
  row_names_side   = "left",
  row_names_gp     = gpar(fontsize = 7),
  row_dend_side    = "right",
  column_names_gp  = gpar(fontsize = 12, fontface = "bold"),
  column_title     = "Top 100 CellChat interactions — spatial Wang cohort",
  column_title_gp  = gpar(fontsize = 12, fontface = "bold"),
  width            = unit(7, "cm"),
  row_names_max_width = unit(10, "cm"),
  heatmap_legend_param = list(
    title_gp    = gpar(fontsize = 9),
    labels_gp   = gpar(fontsize = 8),
    legend_height = unit(3, "cm")
  )
)

cat("Saving ...\n")
pdf(file.path(out_dir, "cellchat_top100_heatmap.pdf"),
    width = 17, height = 24, bg = "white")
draw(ht, padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()

png(file.path(out_dir, "cellchat_top100_heatmap.png"),
    width = 1800, height = 3200, res = 150, bg = "white")
draw(ht, padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()

cat("Done. Outputs in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "16_cellchat_top100_heatmap.sessionInfo.txt"))
})
