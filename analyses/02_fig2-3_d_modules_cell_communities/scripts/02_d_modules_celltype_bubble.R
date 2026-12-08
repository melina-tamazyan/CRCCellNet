#!/usr/bin/env Rscript
# D modules × 7 major cell types — DotPlot style matching subtype plot.
# Axes: D modules on X, cell types on Y (Epi top → Fibros bottom).

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(readxl)
  library(dplyr)
  library(RColorBrewer)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S2_D_modules.xlsx")
out_dir  <- file.path(crc_base, "results", "figures", "d_modules", "single_cell")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Cell type order (top → bottom; reversed for factor levels) ──────────────
CT_ORDER <- c("Epi", "T & NK", "B cells", "Mast", "Myeloid", "Endothelial", "Fibroblasts")

map_celltype <- function(subtype) {
  s <- as.character(subtype)
  dplyr::case_when(
    grepl("^Epi",                        s) ~ "Epi",
    grepl("^(NK|T |Tex|Tfh|Treg|T_NK)", s) ~ "T & NK",
    grepl("^B |^Plasma|^B_Prol",         s) ~ "B cells",
    grepl("^Mast",                        s) ~ "Mast",
    grepl("^(DC|Mac|Mono|Osteo|Myeloid)", s) ~ "Myeloid",
    grepl("(CAF|Pericyte|SMC|Fibro)",     s) ~ "Fibroblasts",
    grepl("(Artery|Capillary|Lymphatic|Tip|Vein|Endothel)", s) ~ "Endothelial",
    TRUE ~ NA_character_
  )
}

# ── 2. Load D module gene lists ────────────────────────────────────────────────
cat("Reading D modules from Excel...\n")
raw <- as.data.frame(read_excel(excel_in, sheet = "Genes"), stringsAsFactors = FALSE)
module_labels <- colnames(raw)
module_ids    <- sub(" .*", "", module_labels)

gene_sets <- lapply(seq_along(module_labels), function(i) {
  g <- trimws(as.character(raw[[i]]))
  unique(g[!is.na(g) & g != "NA" & nzchar(g)])
})
names(gene_sets) <- module_ids
cat(sprintf("  %d modules\n", length(gene_sets)))

# ── 3. Load single-cell object ─────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(crc_base, "data", "rds", "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

sc$major_celltype <- map_celltype(sc$subtype_final)
n_unmapped <- sum(is.na(sc$major_celltype))
if (n_unmapped > 0) {
  cat(sprintf("  Warning: %d cells unmapped — excluded\n", n_unmapped))
  sc <- subset(sc, cells = colnames(sc)[!is.na(sc$major_celltype)])
}

# Factor: rev(CT_ORDER) so Epi is highest level → appears at top of Y axis
sc$major_celltype <- factor(sc$major_celltype, levels = CT_ORDER)
Idents(sc) <- "major_celltype"
cat("  Cell type counts:\n"); print(table(sc$major_celltype))

# ── 4. Score D modules ─────────────────────────────────────────────────────────
cat("Scoring D modules...\n")
feats      <- rownames(sc)
valid_mods <- character(0)
score_cols <- setNames(character(length(gene_sets)), module_ids)

for (mid in module_ids) {
  genes_in <- intersect(gene_sets[[mid]], feats)
  if (length(genes_in) < 5) { score_cols[mid] <- NA; next }
  pfx <- paste0("Dmod_", mid, "_")
  sc  <- AddModuleScore(sc, features = list(genes_in), name = pfx)
  sc[[mid]] <- sc@meta.data[[paste0(pfx, "1")]]
  sc@meta.data[[paste0(pfx, "1")]] <- NULL
  score_cols[mid] <- mid
  valid_mods <- c(valid_mods, mid)
}
score_cols <- score_cols[valid_mods]   # "D1", "D2", ..., "D28"
cat(sprintf("  %d modules scored\n", length(valid_mods)))

# ── 5. DotPlot with coord_flip: 7 cell-type columns, 28 module rows ───────────
cat("Building dot plot...\n")
rdbu <- rev(brewer.pal(11, "RdBu"))

dp <- DotPlot(sc,
              features  = rev(valid_mods),
              group.by  = "major_celltype",
              dot.scale = 6) +
  coord_flip() +
  scale_color_gradientn(colors = rdbu, name = "Avg score") +
  scale_size(range = c(0.5, 6), name = "% expressed") +
  labs(x = NULL, y = NULL,
       title = "D module scores × major cell type") +
  theme_classic() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    axis.text.y     = element_text(size = 9),
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "right"
  )

# ── 6. Save — 7 cols × 28 rows ────────────────────────────────────────────────
w <- 7      # 7 cell-type columns
h <- max(8, length(valid_mods) * 0.35 + 2)

ggsave(file.path(out_dir, "bubble_d_modules_x_celltypes.png"),
       dp, width = w, height = h, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "bubble_d_modules_x_celltypes.pdf"),
       dp, width = w, height = h, bg = "white")

cat("\nDone. Output:\n")
cat("  ", file.path(out_dir, "bubble_d_modules_x_celltypes.png"), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "02_d_modules_celltype_bubble.sessionInfo.txt"))
})
