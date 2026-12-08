# Export the cell barcodes and final annotation of the canonical single-cell object
# data/rds/wang_subtypes_umap.rds (61,566 cells), which every manuscript figure uses,
# together with the matching barcode in the GEO GSE225857 files.
#
# GEO barcode rules (checked 2026-12-04, all 61,566 cells map 1:1, nCount/nFeature identical):
#   non-immune cells (GSM7058755): GEO barcode == object barcode
#   immune cells (GSM7058754):     GEO barcode == object barcode + "-<batch>" suffix (e.g. "-3_4")
#
# Input : data/rds/wang_subtypes_umap.rds; GEO metadata files in GEO_META_DIR
#         (GSM7058754_immune_meta.txt.gz, GSM7058755_non_immune_meta.txt.gz; default data/raw/)
# Output: results/tables/final_cell_barcodes.csv.gz
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
root    <- Sys.getenv("CRC_ROOT", ".")
geo_dir <- Sys.getenv("GEO_META_DIR", file.path(root, "data/raw"))

sc <- readRDS(file.path(root, "data/rds/wang_subtypes_umap.rds"))
md <- sc@meta.data
um <- Embeddings(sc, "umap")

im <- fread(file.path(geo_dir, "GSM7058754_immune_meta.txt.gz"), select = 1L, col.names = "geo_barcode")
ni <- fread(file.path(geo_dir, "GSM7058755_non_immune_meta.txt.gz"), select = 1L, col.names = "geo_barcode")
im[, barcode := sub("-[0-9]+_[0-9]+$", "", geo_barcode)][, geo_sample := "GSM7058754_immune"]
ni[, barcode := geo_barcode][, geo_sample := "GSM7058755_non_immune"]
geo <- rbind(im, ni)
stopifnot(!anyDuplicated(geo$barcode))

out <- data.table(
  barcode       = rownames(md),
  patient       = md$sample,
  library       = md$orig.ident,                 # <fraction>_<patient>
  sort_fraction = substr(md$orig.ident, 1, 3),   # CCL/LCL = CD45+, CCT/LCT = tumour-enriched (C = colon, L = liver)
  tissue        = md$subset,
  celltype      = md$celltype,                   # 7 compartments
  subtype_final = md$subtype_final,              # 54 cell types used in the figures
  nCount_RNA    = md$nCount_RNA,
  nFeature_RNA  = md$nFeature_RNA,
  percent_mt    = md$percent.mt,
  UMAP_1        = um[rownames(md), 1],
  UMAP_2        = um[rownames(md), 2])
out <- merge(out, geo, by = "barcode", all.x = TRUE, sort = FALSE)
stopifnot(!anyNA(out$geo_barcode), nrow(out) == ncol(sc))
setcolorder(out, c("barcode", "geo_barcode", "geo_sample"))

dir.create(file.path(root, "results/tables"), recursive = TRUE, showWarnings = FALSE)
fwrite(out, file.path(root, "results/tables/final_cell_barcodes.csv.gz"))
cat("written", nrow(out), "cells\n"); print(out[, .N, by = .(geo_sample, tissue)])

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "12_export_final_cell_barcodes.sessionInfo.txt"))
})
