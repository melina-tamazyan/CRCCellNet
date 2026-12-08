#!/usr/bin/env Rscript
# spatial_ashekyan_l1l2_panel.R
#
# Panel: L1 and L2 spatial spots colored by Ashekyan et al. A-F module scores.
# Layout: 2 rows (L1, L2) × 6 columns (Spots A-F).
# Scores computed fresh via AddModuleScore; not saved to RDS.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(RColorBrewer)
})

RDBU <- rev(brewer.pal(11, "RdBu"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
csv_dir  <- file.path(crc_base, "data", "csv")
out_dir  <- file.path(crc_base, "results", "figures", "ashekyan_spots", "spatial")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SPOT_IDS <- c("A", "B", "C", "D", "E", "F")
SPOT_META <- list(
  A = list(label = "Spot A\nEpithelium",            color = "#E07B30"),
  B = list(label = "Spot B\nPRC2 / Metabolism",     color = "#8B4FAB"),
  C = list(label = "Spot C\nProliferation",          color = "#2E9E57"),
  D = list(label = "Spot D\nCIN",                   color = "#CC3333"),
  E = list(label = "Spot E\nInflammation / Angio",  color = "#D44E9E"),
  F = list(label = "Spot F\nHealthy Liver / ALB+",  color = "#2B7AB5")
)

SAMPLES <- c("L1", "L2")
PT_SZ   <- 1.5

# ── 1. Load spot gene lists ────────────────────────────────────────────────────
read_spot_genes <- function(spot) {
  f <- file.path(csv_dir, paste0("Group Overexpression Spots ", spot, ".csv"))
  first_line <- readLines(f, n = 1, warn = FALSE, encoding = "UTF-8")
  sep <- if (grepl(";", first_line)) ";" else ","
  df  <- read.csv(f, sep = sep, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  sym_col <- grep("^[Ss]ymbol$", colnames(df), value = TRUE)
  if (!length(sym_col)) sym_col <- grep("[Ss]ymbol", colnames(df), value = TRUE)[1]
  if (!length(sym_col) || is.na(sym_col)) stop("Symbol column not found in Spot ", spot)
  syms <- trimws(as.character(df[[sym_col]]))
  unique(syms[!is.na(syms) & nzchar(syms) & syms != "NA"])
}

cat("Loading Ashekyan spot gene lists ...\n")
gene_sets <- setNames(lapply(SPOT_IDS, read_spot_genes), SPOT_IDS)
for (sp in SPOT_IDS)
  cat(sprintf("  Spot %s: %d genes\n", sp, length(gene_sets[[sp]])))

# ── 2. Load spatial objects for L1 and L2 only ────────────────────────────────
cat("Loading wang_spatial_tme_subtypes.rds ...\n")
sp_all <- readRDS(file.path(crc_base, "data/rds/wang_spatial_tme_subtypes.rds"))
sp_list <- sp_all[SAMPLES]
cat(sprintf("  Loaded: %s\n", paste(names(sp_list), collapse = ", ")))

# ── 3. Score each spot on L1 and L2 ───────────────────────────────────────────
cat("Scoring spot modules ...\n")
for (sname in SAMPLES) {
  sp <- sp_list[[sname]]
  if ("SCT" %in% Assays(sp)) DefaultAssay(sp) <- "SCT"
  sp_feats <- rownames(sp)
  cat(sprintf("  %s: %d spots | assay=%s\n", sname, ncol(sp), DefaultAssay(sp)))
  for (sid in SPOT_IDS) {
    genes_in <- intersect(gene_sets[[sid]], sp_feats)
    if (length(genes_in) < 5) {
      cat(sprintf("    Spot %s: only %d genes in object — skipping\n", sid, length(genes_in)))
      next
    }
    tmp <- paste0("Aspot_", sid, "_tmp")
    sp  <- AddModuleScore(sp, features = list(genes_in), name = tmp, seed = 42)
    col <- paste0(tmp, "1")
    sp[[paste0("score_Spot", sid)]] <- sp@meta.data[[col]]
    sp@meta.data[[col]] <- NULL
    cat(sprintf("    Spot %s: %d/%d genes scored\n", sid, length(genes_in), length(gene_sets[[sid]])))
  }
  sp_list[[sname]] <- sp
}
cat("  Scoring done.\n")

# ── 4. Compute per-spot global limits across L1+L2 ────────────────────────────
sp_lims <- setNames(lapply(SPOT_IDS, function(sid) {
  col  <- paste0("score_Spot", sid)
  vals <- unlist(lapply(sp_list, function(s) {
    if (col %in% colnames(s@meta.data)) s@meta.data[[col]] else NULL
  }))
  if (is.null(vals)) return(c(0, 1))
  quantile(vals, c(0.02, 0.98), na.rm = TRUE)
}), SPOT_IDS)

# ── 5. Build subplots ──────────────────────────────────────────────────────────
cat("Building subplots ...\n")

make_score_plot <- function(obj, score_col, spot_color, limits,
                            show_col_title = FALSE, col_title = "",
                            show_row_label = FALSE, row_label = "") {
  md <- obj@meta.data
  df <- data.frame(
    x     = md$imagecol,
    y     = -md$imagerow,
    score = md[[score_col]]
  )
  df$score_clamp <- pmax(pmin(df$score, limits[2]), limits[1])

  p <- ggplot(df, aes(x = x, y = y, color = score_clamp)) +
    geom_point(size = PT_SZ, stroke = 0, shape = 16, alpha = 1) +
    scale_color_gradientn(
      colors = RDBU,
      limits = limits,
      oob    = scales::squish,
      name   = "Score"
    ) +
    coord_fixed() +
    theme_void() +
    theme(
      plot.margin      = margin(2, 2, 2, 2),
      legend.position  = "none",
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  if (show_col_title)
    p <- p + labs(title = col_title) +
      theme(plot.title = element_text(hjust = 0.5, size = 7.5, face = "bold",
                                      color = "black", margin = margin(b = 2)))
  if (show_row_label)
    p <- p + labs(tag = row_label) +
      theme(plot.tag = element_text(size = 9, face = "bold", hjust = 1, color = "black"),
            plot.tag.position = c(0, 0.5))
  p
}

plots <- list()
for (ri in seq_along(SAMPLES)) {
  sname <- SAMPLES[ri]
  obj   <- sp_list[[sname]]
  for (ci in seq_along(SPOT_IDS)) {
    sid      <- SPOT_IDS[ci]
    score_col <- paste0("score_Spot", sid)
    if (!score_col %in% colnames(obj@meta.data)) {
      plots[[(ri - 1) * length(SPOT_IDS) + ci]] <- ggplot() + theme_void()
      next
    }
    meta_sp   <- SPOT_META[[sid]]
    p <- make_score_plot(
      obj,
      score_col     = score_col,
      spot_color    = meta_sp$color,
      limits        = sp_lims[[sid]],
      show_col_title = (ri == 1),
      col_title      = meta_sp$label,
      show_row_label = (ci == 1),
      row_label      = sname
    )
    plots[[(ri - 1) * length(SPOT_IDS) + ci]] <- p
  }
  cat(sprintf("  %s done\n", sname))
}

# ── 6. Assemble and save ───────────────────────────────────────────────────────
cat("Assembling panel ...\n")
panel <- wrap_plots(plots, nrow = length(SAMPLES), ncol = length(SPOT_IDS)) +
  plot_annotation(
    title    = "Ashekyan et al. oposSOM spot modules — L1 & L2 (liver mets)",
    subtitle = "A: Epithelium · B: PRC2/Metabolism · C: Proliferation · D: CIN · E: Inflammation/Angio · F: Healthy Liver",
    theme    = theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 12, color = "black", margin = margin(b = 3)),
      plot.subtitle = element_text(hjust = 0.5, size = 8, color = "grey40", margin = margin(b = 6))
    )
  )

w <- length(SPOT_IDS) * 3.0 + 0.5   # 18.5"
h <- length(SAMPLES)  * 3.5 + 1.0   # 8.0"

out_png <- file.path(out_dir, "l1l2_ashekyan_spots_panel.png")
out_pdf <- file.path(out_dir, "l1l2_ashekyan_spots_panel.pdf")

ggsave(out_png, panel, width = w, height = h, dpi = 180, bg = "white")
ggsave(out_pdf, panel, width = w, height = h, bg = "white")

cat(sprintf("Saved: %s\n", out_png))
cat(sprintf("       %s\n", out_pdf))
cat(sprintf("  Size: %.1f × %.1f inches\n", w, h))
cat("Done.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "07_spatial_ashekyan_l1l2_panel.sessionInfo.txt"))
})
