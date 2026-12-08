#!/usr/bin/env Rscript
# oldham_conditions_wang_umap.R
#
# Maps the 4 Oldham treatment condition signatures onto the full Wang CRC UMAP.
# Each panel = composite score of the modules that condition upregulates.
#
#   ctrl    → Monocytes module
#   aFcRIIB → M2-like / Trm & Prolif module
#   ipi     → broad (average of all 6 modules)
#   combo   → mean(DC3 & MoDC, M1-like, ISG, MHCII)
#
# Output: results/figures/oldham_validation/wang_umap_conditions.png

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
})
RDBU <- rev(brewer.pal(11, "RdBu"))

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "oldham_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

OLDHAM_MODULES_HUMAN <- list(
  DC3_MoDC      = c("CCL22","MREG","CCR7","FSCN1","RELB","CD40","CCL5",
                    "CD274","IL7R","CD80","CD209"),
  Monocytes     = c("SELL","IFITM1","IFITM3","ACE","HP"),
  M1_like       = c("LY6E","ARG2","NOS2","MMP8","PTGS2","EGLN3","CLEC4E"),
  ISG           = c("IFIT1","IFIT2","ISG15","OAS3","RSAD2","CXCL10"),
  MHCII         = c("HLA-DRA","HLA-DQB1","HLA-DRB5","HLA-DMB","CD74","CIITA"),
  M2_Trm_Prolif = c("TREM2","MRC1","IL10RB","C1QA","C1QB","APOE","CSF1R",
                    "SIGLEC1","TGFBR1","TGFBR2","FOLR2","TIMP2","NRP1","GAS6",
                    "CBR1","CD163","LYVE1","TOP2A","MKI67","MCM6","CDC20")
)

COND_COLS <- c(ctrl="#888888", aFcRIIB="#2166AC", ipi="#E08214", combo="#B2182B")

# ── Load Wang object ──────────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))
DefaultAssay(sc) <- "RNA"

# ── Score all 6 modules ───────────────────────────────────────────────────────
cat("Scoring modules ...\n")
for (mod in names(OLDHAM_MODULES_HUMAN)) {
  res <- score_set(sc, OLDHAM_MODULES_HUMAN[[mod]], prefix = mod)
  if (!is.na(res$col)) sc <- res$sc
  cat(sprintf("  %s\n", mod))
}

# ── Build condition composite scores ─────────────────────────────────────────
md <- sc@meta.data

# ctrl    = Monocytes signature (high in untreated monocytes)
md$score_ctrl    <- md$Monocytes_score

# aFcRIIB = M2/Trm/Prolif signature (remodelled by FcgRIIB blockade)
md$score_aFcRIIB <- md$M2_Trm_Prolif_score

# combo   = mean of the 4 modules it upregulates
md$score_combo <- rowMeans(md[, c("DC3_MoDC_score","M1_like_score",
                                   "ISG_score","MHCII_score")], na.rm = TRUE)

# ipi     = broad — average of all 6 modules
md$score_ipi <- rowMeans(md[, c("DC3_MoDC_score","Monocytes_score","M1_like_score",
                                 "ISG_score","MHCII_score","M2_Trm_Prolif_score")],
                         na.rm = TRUE)

sc@meta.data <- md

# ── UMAP helper ───────────────────────────────────────────────────────────────
umap_df <- as.data.frame(Embeddings(sc, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")

make_umap <- function(score_col, title, hi_col) {
  df        <- umap_df
  df$score  <- sc@meta.data[[score_col]]
  df        <- df[order(df$score), ]          # low scores plotted first
  lim       <- quantile(abs(df$score), 0.99, na.rm = TRUE)

  ggplot(df, aes(UMAP_1, UMAP_2, color = score)) +
    geom_point(size = 1.5, stroke = 0, shape = 16) +
    scale_color_gradientn(
      colors   = RDBU,
      limits   = c(-lim, lim),
      oob      = scales::squish,
      name     = "Score"
    ) +
    labs(title = title) +
    theme_void(base_size = 11) +
    theme(
      plot.title        = element_text(face = "bold", hjust = 0.5, size = 13,
                                       color = hi_col),
      legend.position   = "right",
      legend.key.height = unit(0.5, "cm"),
      legend.text       = element_text(size = 8),
      plot.margin       = margin(6, 6, 6, 6)
    )
}

# ── Plot 4 condition panels ───────────────────────────────────────────────────
cat("Plotting ...\n")

p_ctrl    <- make_umap("score_ctrl",    "ctrl\n(Monocyte signature)",
                       COND_COLS["ctrl"])
p_aFcRIIB <- make_umap("score_aFcRIIB", "aFcRIIB\n(M2 / Trm signature)",
                        COND_COLS["aFcRIIB"])
p_ipi     <- make_umap("score_ipi",    "ipi\n(broad — all modules)",
                       COND_COLS["ipi"])
p_combo   <- make_umap("score_combo",  "combo\n(DC3, M1, ISG, MHCII)",
                       COND_COLS["combo"])

panel <- (p_ctrl | p_aFcRIIB | p_ipi | p_combo) +
  plot_annotation(
    title    = "Oldham et al. 2026 treatment condition signatures — Wang CRC UMAP",
    subtitle = "Each panel = composite score of modules upregulated by that condition",
    theme    = theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey45")
    )
  )

out_png <- file.path(out_dir, "wang_umap_conditions.png")
ggsave(out_png, panel, width = 22, height = 6, dpi = 200, bg = "white")
ggsave(sub("png","pdf", out_png), panel, width = 22, height = 6, bg = "white")
cat("  Saved: wang_umap_conditions.{png,pdf}\n")

cat("\nDone.\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "08_oldham_conditions_wang_umap.sessionInfo.txt"))
})
