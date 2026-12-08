suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

ROOT <- Sys.getenv("CRC_ROOT", ".")
source(file.path(ROOT, "scr/manuscript_figure_utils.R"))

sc <- readRDS(file.path(ROOT, "data/rds/wang_subtypes_umap.rds"))

outdir <- file.path(ROOT, "results/figures/umap_by_celltype")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Build combo labels: "Short (Full name)", short-only for Prolif ─────────────
COMBO_LABELS <- paste0(SUBTYPE_RENAME, " (", names(SUBTYPE_RENAME), ")")
names(COMBO_LABELS) <- names(SUBTYPE_RENAME)
COMBO_LABELS[grepl("Proliferating", names(COMBO_LABELS))] <-
  SUBTYPE_RENAME[grepl("Proliferating", names(SUBTYPE_RENAME))]

RENAME_INV    <- setNames(names(SUBTYPE_RENAME), SUBTYPE_RENAME)
ORDERED_COMBO <- ifelse(
  grepl("Prolif", ORDERED_DISPLAY),
  ORDERED_DISPLAY,
  paste0(ORDERED_DISPLAY, " (", RENAME_INV[ORDERED_DISPLAY], ")")
)

combo_vals <- unname(COMBO_LABELS[as.character(sc$subtype_final)])
combo_vals[is.na(combo_vals)] <- as.character(sc$subtype_final)[is.na(combo_vals)]
sc$subtype_display <- combo_vals

DISPLAY_PALETTE <- setNames(MANUSCRIPT_PALETTE[names(SUBTYPE_RENAME)], COMBO_LABELS)

# ── Dominant celltype per subtype (to exclude cross-lineage cells) ─────────────
st_ct_tab <- table(sc$subtype_final, sc$celltype)
subtype_dominant_ct <- setNames(
  colnames(st_ct_tab)[apply(st_ct_tab, 1, which.max)],
  rownames(st_ct_tab)
)

# ── Extract full UMAP once ─────────────────────────────────────────────────────
emb <- as.data.frame(Embeddings(sc, "umap"))
colnames(emb) <- c("UMAP_1", "UMAP_2")
emb$celltype        <- sc$celltype
emb$subtype_final   <- as.character(sc$subtype_final)
emb$subtype_display <- sc$subtype_display

# ── Per-cell-type plots ────────────────────────────────────────────────────────
celltypes <- sort(unique(emb$celltype))

plots <- lapply(celltypes, function(ct) {
  is_ct      <- emb$celltype == ct
  st_dom     <- subtype_dominant_ct[emb$subtype_final]
  is_lineage <- !is.na(st_dom) & st_dom == ct
  is_target  <- is_ct & is_lineage

  if (sum(is_target) == 0) return(NULL)

  tgt_df <- emb[is_target, ]
  bg_df  <- emb[!is_target, ]

  # Factor levels in canonical order
  disp_lvls    <- unique(tgt_df$subtype_display)
  ordered_disp <- c(ORDERED_COMBO[ORDERED_COMBO %in% disp_lvls],
                    setdiff(disp_lvls, ORDERED_COMBO))
  tgt_df$subtype_display <- factor(tgt_df$subtype_display, levels = ordered_disp)

  cols <- DISPLAY_PALETTE[ordered_disp]
  cols[is.na(cols)] <- "#888888"
  names(cols) <- ordered_disp

  # Subtype centroids for repelled labels
  centroids <- do.call(rbind, lapply(
    split(tgt_df, tgt_df$subtype_display),
    function(d) data.frame(
      subtype_display = as.character(d$subtype_display[1]),
      x = median(d$UMAP_1), y = median(d$UMAP_2),
      stringsAsFactors = FALSE
    )
  ))

  slug <- gsub("[/ &]+", "_", ct)

  centroids$label_short <- sub(" \\(.*", "", centroids$subtype_display)

  p <- ggplot() +
    # target cells coloured by subtype
    geom_point(data = tgt_df, aes(x = UMAP_1, y = UMAP_2, color = subtype_display),
               size = 0.9) +
    scale_color_manual(values = cols, drop = FALSE) +
    # short name labels; legend keeps full combo format
    geom_text_repel(
      data          = centroids,
      aes(x = x, y = y, label = label_short, color = subtype_display),
      size          = 4.2,
      fontface      = "bold",
      force         = 6,
      force_pull    = 0.05,
      max.overlaps  = Inf,
      segment.color = "grey40",
      segment.size  = 0.35,
      segment.alpha = 0.8,
      box.padding   = unit(0.7, "lines"),
      point.padding = unit(0.4, "lines"),
      show.legend   = FALSE,
      seed          = 42
    ) +
    ggtitle(ct) +
    theme_void() +
    theme(
      plot.title      = element_text(size = 12, face = "bold", hjust = 0.5),
      legend.text     = element_text(size = 10.5),
      legend.key.size = unit(0.6, "cm"),
      plot.margin     = margin(12, 12, 12, 12)
    ) +
    guides(color = guide_legend(override.aes = list(size = 3), ncol = 1))

  ggsave(file.path(outdir, paste0("umap_subtypes_renamed_", slug, ".png")),
         p, width = 9, height = 7, dpi = 300, bg = "white")
  message("Saved: umap_subtypes_renamed_", slug, ".png")

  # No-label version: drop the geom_text_repel layer
  p_nl <- p
  p_nl$layers <- p_nl$layers[
    !sapply(p_nl$layers, function(l) inherits(l$geom, "GeomTextRepel"))
  ]
  ggsave(file.path(outdir, paste0("umap_subtypes_renamed_", slug, "_nolabels.png")),
         p_nl, width = 9, height = 7, dpi = 300, bg = "white")
  message("Saved: umap_subtypes_renamed_", slug, "_nolabels.png")
  p
})

# ── Combined panels ────────────────────────────────────────────────────────────
plots_clean <- Filter(Negate(is.null), plots)

panel <- wrap_plots(plots_clean, ncol = 3)
ggsave(file.path(outdir, "umap_subtypes_by_celltype_panel_renamed.png"),
       panel, width = 27, height = 20, dpi = 250, bg = "white")
message("Saved: umap_subtypes_by_celltype_panel_renamed.png")

# No-label panel
plots_nl <- lapply(plots_clean, function(p) {
  p$layers <- p$layers[
    !sapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"))
  ]
  p
})
panel_nl <- wrap_plots(plots_nl, ncol = 3)
ggsave(file.path(outdir, "umap_subtypes_by_celltype_panel_renamed_nolabels.png"),
       panel_nl, width = 27, height = 20, dpi = 250, bg = "white")
message("Saved: umap_subtypes_by_celltype_panel_renamed_nolabels.png")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_umap_celltype_panels_renamed.sessionInfo.txt"))
})
