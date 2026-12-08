#!/usr/bin/env Rscript
# Spatial images for Ashekyan et al. 2023 spot modules (A–F).
# Pipeline-standard parameters:
#   pt.size.factor = 300, image.alpha = 0.5 (NO alpha arg)
#   per-sample: 5 x 5, dpi = 180
#   panel:      15 x 10, ncol = 3, dpi = 180
#   source RDS: wang_spatial_tme_subtypes.rds

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
crc_base <- Sys.getenv("CRC_ROOT", ".")
csv_dir  <- file.path(crc_base, "data", "csv")
rds_dir  <- file.path(crc_base, "data", "rds")
out_base <- file.path(crc_base, "results", "figures", "ashekyan_spots", "spatial")

SPOT_IDS <- c("A", "B", "C", "D", "E", "F")
SPOT_LABELS <- c(
  A = "Spot A (Epithelium)",
  B = "Spot B (PRC2 / Metabolism)",
  C = "Spot C (Proliferation / Upper Crypt)",
  D = "Spot D (CIN / Chromosomal Instability)",
  E = "Spot E (Inflammation / Angiogenesis)",
  F = "Spot F (Healthy Liver / ALB+)"
)

SAMPLE_LEVELS <- c("C1", "C2", "C3", "C4", "L1", "L2")
RDBU          <- rev(brewer.pal(11, "RdBu"))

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

cat("Loading spot gene lists ...\n")
gene_sets <- setNames(lapply(SPOT_IDS, read_spot_genes), SPOT_IDS)
for (sp in SPOT_IDS) cat(sprintf("  Spot %s: %d genes\n", sp, length(gene_sets[[sp]])))

# ── 2. Load spatial objects ────────────────────────────────────────────────────
cat("Loading wang_spatial_tme_subtypes.rds ...\n")
sp_list <- readRDS(file.path(rds_dir, "wang_spatial_tme_subtypes.rds"))
cat(sprintf("  Samples: %s\n", paste(names(sp_list), collapse = ", ")))

# ── 3. Score each spot on each sample ─────────────────────────────────────────
cat("Scoring spot modules on spatial data ...\n")
for (sname in SAMPLE_LEVELS) {
  sp       <- sp_list[[sname]]
  if ("SCT" %in% Assays(sp)) DefaultAssay(sp) <- "SCT"
  sp_feats <- rownames(sp)
  cat(sprintf("  %s: %d spots | assay=%s\n", sname, ncol(sp), DefaultAssay(sp)))

  for (sid in SPOT_IDS) {
    genes_in <- intersect(gene_sets[[sid]], sp_feats)
    if (length(genes_in) < 5) next
    tmp <- paste0("Aspot_", sid, "_tmp")
    sp  <- AddModuleScore(sp, features = list(genes_in), name = tmp)
    col <- paste0(tmp, "1")
    sp[[paste0("score_Spot", sid)]] <- sp@meta.data[[col]]
    sp@meta.data[[col]]              <- NULL
  }
  sp_list[[sname]] <- sp
}
cat("  Scoring done.\n")

# ── 4. Compute global 1–99th percentile limits per spot ───────────────────────
valid_spots <- SPOT_IDS[sapply(SPOT_IDS, function(sid) {
  col <- paste0("score_Spot", sid)
  any(sapply(sp_list, function(s) col %in% colnames(s@meta.data)))
})]

sp_lims <- setNames(lapply(valid_spots, function(sid) {
  col  <- paste0("score_Spot", sid)
  vals <- unlist(lapply(sp_list, function(s) {
    if (col %in% colnames(s@meta.data)) s@meta.data[[col]] else NULL
  }))
  quantile(vals, c(0.01, 0.99), na.rm = TRUE)
}), valid_spots)

# ── 5. Spatial images per spot ────────────────────────────────────────────────
cat("Generating spatial images ...\n")

for (sid in valid_spots) {
  col   <- paste0("score_Spot", sid)
  label <- SPOT_LABELS[sid]
  lims  <- sp_lims[[sid]]

  spot_dir <- file.path(out_base, paste0("Spot", sid))
  dir.create(spot_dir, recursive = TRUE, showWarnings = FALSE)

  sample_plots <- list()

  for (sname in SAMPLE_LEVELS) {
    s    <- sp_list[[sname]]
    if (!col %in% colnames(s@meta.data)) next
    imgs <- Images(s)
    if (!length(imgs)) next

    p <- SpatialFeaturePlot(
      s,
      features       = col,
      images         = imgs[1],
      pt.size.factor = 300,
      image.alpha    = 0.5
    ) +
      scale_fill_gradientn(
        colors = RDBU, limits = lims, oob = scales::squish, name = "Score"
      ) +
      ggtitle(sname) +
      theme(
        plot.title      = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.text     = element_text(size = 6),
        legend.key.size = unit(0.3, "cm")
      )

    ggsave(file.path(spot_dir, paste0("Spot", sid, "_spatial_", sname, ".png")),
           p, width = 5, height = 5, dpi = 180, bg = "white")

    sample_plots[[sname]] <- p +
      theme(legend.position = "none",
            plot.title      = element_text(size = 10))
  }

  if (length(sample_plots) >= 1) {
    sp_panel <- wrap_plots(sample_plots, ncol = 3) +
      plot_annotation(
        title    = paste0(label, " — spatial score"),
        subtitle = "C1–C4: colon primary · L1–L2: liver metastasis",
        theme    = theme(
          plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
          plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")
        )
      )
    ggsave(file.path(spot_dir, paste0("Spot", sid, "_spatial_panel.png")),
           sp_panel, width = 15, height = 10, dpi = 180, bg = "white")
    ggsave(file.path(spot_dir, paste0("Spot", sid, "_spatial_panel.pdf")),
           sp_panel, width = 15, height = 10, bg = "white")
  }
  cat(sprintf("  Spot %s done (%d samples)\n", sid, length(sample_plots)))
}

cat("\nAll done. Outputs in:\n ", out_base, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_ashekyan_spots_spatial.sessionInfo.txt"))
})
