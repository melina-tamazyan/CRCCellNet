#!/usr/bin/env Rscript
# Spatial scoring of on-vs-pre DEG groups (Table_S3) + 6-sample panels + megapanel.
# Follows d_modules_spatial.R conventions:
#   pt.size.factor=300, image.alpha=0.5, per-sample 5x5/dpi=180, panel 15x10/ncol=3

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(readxl)
  library(RColorBrewer)
  library(png)
  library(grid)
})

crc_base  <- Sys.getenv("CRC_ROOT", ".")
rds_dir   <- file.path(crc_base, "data", "rds")
excel_in  <- file.path(crc_base, "papers", "raw", "Table_S3_DEG_on_vs_pre.xlsx")
out_base  <- file.path(crc_base, "results", "figures", "deg_on_vs_pre", "spatial")
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

SAMPLE_LEVELS <- c("C1","C2","C3","C4","L1","L2")
RDBU          <- rev(brewer.pal(11, "RdBu"))

# 1. Load & sort DEGs by p-value
cat("Loading DEG tables...\n")
up_df <- as.data.frame(read_excel(excel_in, sheet = "upregulated"),   stringsAsFactors = FALSE)
dn_df <- as.data.frame(read_excel(excel_in, sheet = "downregulated"), stringsAsFactors = FALSE)
up_df <- up_df[order(up_df$pvalue), ]
dn_df <- dn_df[order(dn_df$pvalue), ]
up_df <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]

GROUPS <- list(
  "UP 1-20"   = up_df$symbol[1:20],
  "UP 21-50"  = up_df$symbol[21:50],
  "UP 51-100" = up_df$symbol[51:100],
  "DN 1-20"   = dn_df$symbol[1:20],
  "DN 21-50"  = dn_df$symbol[21:50],
  "DN 51-100" = dn_df$symbol[51:100]
)
group_ids <- names(GROUPS)
cat(sprintf("  %d groups defined\n", length(GROUPS)))

# 2. Load spatial objects
cat("Loading wang_spatial_tme_subtypes.rds...\n")
sp_list <- readRDS(file.path(rds_dir, "wang_spatial_tme_subtypes.rds"))
cat(sprintf("  Samples: %s\n", paste(names(sp_list), collapse = ", ")))

# 3. Score on each sample
cat("Scoring DEG groups on spatial data...\n")
for (sname in SAMPLE_LEVELS) {
  sp       <- sp_list[[sname]]
  sp_feats <- rownames(sp)
  if ("SCT" %in% Assays(sp)) DefaultAssay(sp) <- "SCT"
  cat(sprintf("  %s: %d spots\n", sname, ncol(sp)))
  for (gid in group_ids) {
    genes_in <- intersect(GROUPS[[gid]], sp_feats)
    if (length(genes_in) < 3) next
    safe_id <- gsub(" ", "_", gid)
    pfx <- paste0("DEG_", safe_id, "_")
    sp  <- AddModuleScore(sp, features = list(genes_in), name = pfx)
    col <- paste0(pfx, "1")
    sp[[gid]] <- sp@meta.data[[col]]
    sp@meta.data[[col]] <- NULL
  }
  sp_list[[sname]] <- sp
}
cat("  Scoring done.\n")

# 4. Global 1-99th percentile limits per group
sp_lims <- setNames(lapply(group_ids, function(gid) {
  vals <- unlist(lapply(sp_list, function(sp) {
    if (gid %in% colnames(sp@meta.data)) sp@meta.data[[gid]] else NULL
  }))
  quantile(vals, c(0.01, 0.99), na.rm = TRUE)
}), group_ids)

# 5. Per-group: individual samples + 6-sample panel
cat("Generating spatial images...\n")
panel_paths <- character(0)

for (gid in group_ids) {
  safe_id <- gsub(" ", "_", gid)
  lims    <- sp_lims[[gid]]
  grp_dir <- file.path(out_base, safe_id)
  dir.create(grp_dir, showWarnings = FALSE)
  sample_plots <- list()

  for (sname in SAMPLE_LEVELS) {
    sp <- sp_list[[sname]]
    if (!gid %in% colnames(sp@meta.data)) next
    imgs <- Images(sp)
    if (!length(imgs)) next

    p <- SpatialFeaturePlot(sp, features = gid, images = imgs[1],
                            pt.size.factor = 300, image.alpha = 0.5) +
      scale_fill_gradientn(colors = RDBU, limits = lims,
                           oob = scales::squish, name = "Score") +
      ggtitle(sname) +
      theme(plot.title      = element_text(hjust = 0.5, face = "bold", size = 12),
            legend.text     = element_text(size = 6),
            legend.key.size = unit(0.3, "cm"))

    ggsave(file.path(grp_dir, paste0(safe_id, "_spatial_", sname, ".png")),
           p, width = 5, height = 5, dpi = 180, bg = "white")

    sample_plots[[sname]] <- p + theme(legend.position = "none",
                                       plot.title = element_text(size = 10))
  }

  if (length(sample_plots) >= 1) {
    panel <- wrap_plots(sample_plots, ncol = 3) +
      plot_annotation(
        title    = paste0(gid, " -- spatial score"),
        subtitle = "C1-C4: colon primary - L1-L2: liver metastasis",
        theme    = theme(
          plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
          plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")))
    panel_path <- file.path(grp_dir, paste0(safe_id, "_spatial_panel.png"))
    ggsave(panel_path, panel, width = 15, height = 10, dpi = 180, bg = "white")
    ggsave(file.path(grp_dir, paste0(safe_id, "_spatial_panel.pdf")),
           panel, width = 15, height = 10, bg = "white")
    panel_paths[gid] <- panel_path
  }
  cat(sprintf("  %s done\n", gid))
}

# 6. Megapanel -- all 6 groups
cat("Assembling megapanel...\n")

png_to_gg <- function(path, title = NULL) {
  img <- png::readPNG(path)
  g <- ggplot() + theme_void() +
    annotation_custom(
      grid::rasterGrob(img, width = unit(1,"npc"), height = unit(1,"npc"),
                       interpolate = TRUE),
      xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf)
  if (!is.null(title))
    g <- g + ggtitle(title) +
      theme(plot.title = element_text(hjust=0.5, face="bold", size=9,
                                      margin=margin(b=2)))
  g
}

plots <- lapply(group_ids, function(gid) {
  p <- panel_paths[gid]
  if (is.na(p) || !file.exists(p)) return(NULL)
  png_to_gg(p, title = gid)
})
plots <- Filter(Negate(is.null), plots)

NCOLS <- 3
mega <- wrap_plots(plots, ncol = NCOLS) +
  plot_annotation(
    title    = "On-vs-pre DEG groups -- spatial scores (C1-C4 colon, L1-L2 liver met)",
    subtitle = "Ranked by p-value | RdBu score | pt.size.factor=300",
    theme    = theme(
      plot.title    = element_text(hjust=0.5, face="bold", size=14),
      plot.subtitle = element_text(hjust=0.5, size=9, color="grey40")))

W <- NCOLS * 5
H <- ceiling(length(plots) / NCOLS) * 3.5

ggsave(file.path(out_base, "all_deg_groups_spatial_panel.png"),
       mega, width=W, height=H, dpi=150, bg="white", limitsize=FALSE)
ggsave(file.path(out_base, "all_deg_groups_spatial_panel.pdf"),
       mega, width=W, height=H, bg="white", limitsize=FALSE)

cat("Done. Outputs in:\n ", out_base, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "08_deg_on_vs_pre_spatial.sessionInfo.txt"))
})
