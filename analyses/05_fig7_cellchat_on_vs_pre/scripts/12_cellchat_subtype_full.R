#!/usr/bin/env Rscript
# ============================================================
# cellchat_subtype_full.R
#
# CellChat at subtype level from wang_subtypes_umap.rds.
# No DEG filtering — full CellChatDB.human.
# Used as the correct source for D-module subtype comparisons
# (D18 vs D21) that are independent of treatment condition.
#
# Subsample: 25% of cells (consistent with DEG-filtered runs)
# Min cells per subtype: 10
#
# Output: data/rds/cellchat_subtype_full.rds
# ============================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data/rds")
out_rds  <- file.path(rds_dir, "cellchat_subtype_full.rds")

MIN_CELLS <- 10
SUBSAMPLE <- 0.25
SEED      <- 42

# ── 1. Load and subsample ─────────────────────────────────────────────────────
cat("Loading wang_subtypes_umap.rds...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
cat(sprintf("  Total cells: %d  |  Subtypes: %d\n",
            ncol(sc), length(unique(sc$subtype_final))))

set.seed(SEED)
keep <- sample(seq_len(ncol(sc)), size = round(ncol(sc) * SUBSAMPLE))
sc   <- sc[, keep]
cat(sprintf("  After %.0f%% subsample: %d cells\n", SUBSAMPLE * 100, ncol(sc)))

# Drop subtypes with fewer than MIN_CELLS cells
ct_n    <- table(sc$subtype_final)
keep_ct <- names(ct_n)[ct_n >= MIN_CELLS]
sc      <- sc[, sc$subtype_final %in% keep_ct]
cat(sprintf("  Subtypes with >= %d cells: %d  |  Cells retained: %d\n",
            MIN_CELLS, length(keep_ct), ncol(sc)))

# ── 2. Build CellChat object ──────────────────────────────────────────────────
cat("\nBuilding CellChat object...\n")
data_input <- GetAssayData(sc, assay = "RNA", layer = "data")
if (nrow(data_input) == 0)
  data_input <- GetAssayData(sc, assay = "RNA", slot = "data")

meta <- data.frame(labels = as.character(sc$subtype_final),
                   row.names = colnames(sc))

cc      <- createCellChat(object = data_input, meta = meta, group.by = "labels")
cc@DB   <- CellChatDB.human

# ── 3. Standard CellChat pipeline ─────────────────────────────────────────────
cat("subsetData...\n");              cc <- subsetData(cc)
cat("identifyOverExpressedGenes...\n"); cc <- identifyOverExpressedGenes(cc)
cat("identifyOverExpressedInteractions...\n"); cc <- identifyOverExpressedInteractions(cc)
cat("computeCommunProb...\n");       cc <- computeCommunProb(cc, type = "triMean")
cat("filterCommunication...\n");     cc <- filterCommunication(cc, min.cells = MIN_CELLS)
cat("computeCommunProbPathway...\n"); cc <- computeCommunProbPathway(cc)
cat("aggregateNet...\n");            cc <- aggregateNet(cc)

cat(sprintf("\n  Pathways: %d\n",        length(cc@netP$pathways)))
cat(sprintf("  Total interactions: %d\n", sum(cc@net$count > 0)))

# ── 4. Save ───────────────────────────────────────────────────────────────────
if (file.exists(out_rds))
  file.copy(out_rds, paste0(out_rds, ".bak"), overwrite = TRUE)
saveRDS(cc, out_rds)
cat("\nSaved:", out_rds, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "12_cellchat_subtype_full.sessionInfo.txt"))
})
