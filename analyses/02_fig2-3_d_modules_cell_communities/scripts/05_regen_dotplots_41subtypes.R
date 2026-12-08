#!/usr/bin/env Rscript
# regen_dotplots_41subtypes.R
#
# Protocol-style dot plots using the 41-subtype filtered SC object
# (wang_subtypes_umap_filtered.rds, MIN_CELLS=50, 61,339 cells).
# Direct adaptation of regen_dotplots_renamed.R — same 5 analyses,
# same make_dotplot() / score_set() from manuscript_figure_utils.R,
# new output folder.
#
# Analyses:
#   1. D modules          — Table_S2_D_modules.xlsx
#   2. On-vs-pre DEG groups — Table_S3_DEG_on_vs_pre.xlsx
#   3. Spatial ecotypes   — SE_consensus_markers.rds
#   4. Ashekyan spots A-F — Group Overexpression Spots *.csv
#   5. Module J metagenes — metaGenes_28x40_33x40.csv
#
# Output: results/figures/dotplots_41subtypes/

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(readxl)
  library(RColorBrewer)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr/manuscript_figure_utils.R"))

rds_dir <- file.path(crc_base, "data", "rds")
raw_dir <- file.path(crc_base, "papers", "raw")
csv_dir <- file.path(crc_base, "data", "csv")
out_dir <- file.path(crc_base, "results", "figures", "dotplots_41subtypes")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SE_ICI_ORDER <- c("SE8", "SE7", "SE2", "SE1", "SE6", "SE3", "SE5", "SE9", "SE4")

# ── 1. Load filtered SC object ────────────────────────────────────────────────
cat("Loading wang_subtypes_umap_filtered.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap_filtered.rds"))
cat(sprintf("  %d cells\n", ncol(sc)))

orig    <- as.character(sc@meta.data[["subtype_final"]])
renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)

# Keep only ORDERED_DISPLAY levels present in this object (41 subtypes)
disp_levels <- c(
  ORDERED_DISPLAY[ORDERED_DISPLAY %in% unique(renamed)],
  setdiff(unique(renamed), ORDERED_DISPLAY)
)
sc$subtype_display <- factor(renamed, levels = disp_levels)
cat(sprintf("  %d subtypes in filtered object\n", length(disp_levels)))
cat("  Subtypes:", paste(disp_levels, collapse = ", "), "\n\n")

# ── Helper: safe score_set call ───────────────────────────────────────────────
try_score <- function(sc, genes, prefix) {
  r <- score_set(sc, genes, prefix)
  list(sc = r$sc, col = r$col)
}

# ── 2. D modules ──────────────────────────────────────────────────────────────
cat("--- D modules ---\n")
raw_d   <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S2_D_modules.xlsx"), sheet = "Genes"))
mod_ids <- sub(" .*", "", colnames(raw_d))
gene_sets_d <- setNames(lapply(seq_along(colnames(raw_d)), function(i) {
  g <- trimws(as.character(raw_d[[i]]))
  unique(g[!is.na(g) & nzchar(g) & g != "NA"])
}), mod_ids)

score_cols_d <- character(length(mod_ids)); names(score_cols_d) <- mod_ids
for (mid in mod_ids) {
  r <- try_score(sc, gene_sets_d[[mid]], paste0("D_", mid))
  sc <- r$sc; score_cols_d[mid] <- r$col
}
valid_d      <- mod_ids[!is.na(score_cols_d)]
score_cols_d <- score_cols_d[valid_d]
cat(sprintf("  %d modules scored\n", length(valid_d)))

make_dotplot(
  sc, score_cols_d, valid_d,
  "D module scores \u00d7 cell subtypes (41 subtypes)",
  file.path(out_dir, "dotplot_d_modules_x_subtypes.png"),
  width  = 18,
  height = max(6, length(valid_d) * 0.45)
)

# ── 3. On-vs-pre DEGs ─────────────────────────────────────────────────────────
cat("\n--- On-vs-pre DEGs ---\n")
up_df <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S3_DEG_on_vs_pre.xlsx"), sheet = "upregulated"))
dn_df <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S3_DEG_on_vs_pre.xlsx"), sheet = "downregulated"))
up_df <- up_df[order(up_df$pvalue), ]
dn_df <- dn_df[order(dn_df$pvalue), ]
up_df <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]

GROUPS_DEG <- list(
  UP_1to20   = up_df$symbol[1:20],
  UP_21to50  = up_df$symbol[21:50],
  UP_51to100 = up_df$symbol[51:100],
  DN_1to20   = dn_df$symbol[1:20],
  DN_21to50  = dn_df$symbol[21:50],
  DN_51to100 = dn_df$symbol[51:100]
)
DEG_YLABELS <- c(
  UP_1to20   = "UP 1-20",
  UP_21to50  = "UP 21-50",
  UP_51to100 = "UP 51-100",
  DN_1to20   = "DN 1-20",
  DN_21to50  = "DN 21-50",
  DN_51to100 = "DN 51-100"
)

score_cols_deg <- character(length(GROUPS_DEG)); names(score_cols_deg) <- names(GROUPS_DEG)
for (gn in names(GROUPS_DEG)) {
  r <- try_score(sc, GROUPS_DEG[[gn]], paste0("DEG_", gn))
  sc <- r$sc; score_cols_deg[gn] <- r$col
}
valid_deg      <- names(GROUPS_DEG)[!is.na(score_cols_deg)]
score_cols_deg <- score_cols_deg[valid_deg]

make_dotplot(
  sc, score_cols_deg, unname(DEG_YLABELS[valid_deg]),
  "On-vs-pre DEG scores \u00d7 cell subtypes (41 subtypes)",
  file.path(out_dir, "dotplot_deg_groups_x_subtypes.png"),
  width  = 18,
  height = 5
)

# ── 4. Spatial ecotypes ───────────────────────────────────────────────────────
cat("\n--- Spatial ecotypes ---\n")
se_markers <- readRDS(file.path(raw_dir, "SE_consensus_markers.rds"))
se_names   <- names(se_markers)

score_cols_se <- character(length(se_names)); names(score_cols_se) <- se_names
for (se in se_names) {
  r <- try_score(sc, se_markers[[se]], paste0("SE_", se))
  sc <- r$sc; score_cols_se[se] <- r$col
}
valid_se <- se_names[!is.na(score_cols_se)]

se_ordered      <- SE_ICI_ORDER[SE_ICI_ORDER %in% valid_se]
score_cols_se_o <- score_cols_se[se_ordered]

make_dotplot(
  sc, score_cols_se_o, se_ordered,
  "Spatial ecotype scores \u00d7 cell subtypes (41 subtypes)  [left=ICI response, right=resistance]",
  file.path(out_dir, "dotplot_SE_x_subtypes.png"),
  width  = 18,
  height = 5
)

# ── 5. Ashekyan spots A-F ─────────────────────────────────────────────────────
cat("\n--- Ashekyan spots ---\n")
SPOT_IDS    <- c("A", "B", "C", "D", "E", "F")
SPOT_LABELS <- c(A = "Spot A", B = "Spot B", C = "Spot C",
                 D = "Spot D", E = "Spot E", F = "Spot F")

read_spot_csv <- function(spot) {
  f     <- file.path(csv_dir, paste0("Group Overexpression Spots ", spot, ".csv"))
  first <- readLines(f, n = 1, warn = FALSE, encoding = "UTF-8")
  sep   <- if (grepl(";", first)) ";" else ","
  df    <- read.csv(f, sep = sep, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  sym_col <- grep("^[Ss]ymbol$", colnames(df), value = TRUE)
  if (!length(sym_col)) sym_col <- grep("[Ss]ymbol", colnames(df), value = TRUE)[1]
  g <- trimws(as.character(df[[sym_col]]))
  unique(g[!is.na(g) & nzchar(g) & g != "NA"])
}

gene_sets_sp  <- setNames(lapply(SPOT_IDS, read_spot_csv), SPOT_IDS)
score_cols_sp <- character(length(SPOT_IDS)); names(score_cols_sp) <- SPOT_IDS
for (sp_id in SPOT_IDS) {
  r <- try_score(sc, gene_sets_sp[[sp_id]], paste0("Aspot_", sp_id))
  sc <- r$sc; score_cols_sp[sp_id] <- r$col
}
valid_sp      <- SPOT_IDS[!is.na(score_cols_sp)]
score_cols_sp <- score_cols_sp[valid_sp]

make_dotplot(
  sc, score_cols_sp, unname(SPOT_LABELS[valid_sp]),
  "Ashekyan spot scores \u00d7 cell subtypes (41 subtypes)",
  file.path(out_dir, "dotplot_spots_x_subtypes.png"),
  width  = 18,
  height = 5
)

# ── 6. Module J metagenes ─────────────────────────────────────────────────────
cat("\n--- Module J metagenes ---\n")
mg_raw_df    <- read.csv(file.path(csv_dir, "metaGenes_28x40_33x40.csv"),
                         stringsAsFactors = FALSE)
mg_raw_names <- sort(unique(mg_raw_df$Metagene))
mg_ids       <- paste0("M", sub(" x 40", "", mg_raw_names), "x40")

gene_sets_mg <- setNames(
  lapply(mg_raw_names, function(mg) {
    g <- trimws(mg_raw_df$Symbol[mg_raw_df$Metagene == mg])
    unique(g[!is.na(g) & nzchar(g)])
  }),
  mg_ids
)
score_cols_mg <- character(length(mg_ids)); names(score_cols_mg) <- mg_ids
for (mid in mg_ids) {
  r <- try_score(sc, gene_sets_mg[[mid]], paste0("MG_", mid))
  sc <- r$sc; score_cols_mg[mid] <- r$col
}
valid_mg      <- mg_ids[!is.na(score_cols_mg)]
score_cols_mg <- score_cols_mg[valid_mg]

make_dotplot(
  sc, score_cols_mg, valid_mg,
  "Module J metagene scores \u00d7 cell subtypes (41 subtypes)",
  file.path(out_dir, "dotplot_metagenes_x_subtypes.png"),
  width  = 18,
  height = 5
)

cat("\nAll dot plots saved to:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_regen_dotplots_41subtypes.sessionInfo.txt"))
})
