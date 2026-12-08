# Rebuild the final single-cell object used for all manuscript figures directly from GEO GSE225857.
#
# It keeps only the 61,566 cells listed in final_cell_barcodes.csv.gz, adds their final annotation
# (celltype, subtype_final) and UMAP coordinates, and log-normalises the counts. The counts are the
# unmodified GEO counts (nCount_RNA / nFeature_RNA are checked against the table).
#
# Inputs (put in <CRC_ROOT>/data/raw/, from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225857):
#   GSM7058754_immune_counts.txt.gz       GSM7058755_non_immune_counts.txt.gz
#   final_cell_barcodes.csv.gz            (this repository: analyses/00_preprocessing_annotation/tables/)
# Output:
#   <CRC_ROOT>/data/rds/wang_subtypes_umap.rds   (the object every analysis script reads)
#
# Barcode / gene-name rules (GEO vs object):
#   immune cells:     GEO barcode = object barcode + "-<batch>" suffix   (column geo_barcode in the table)
#   non-immune cells: column names in the count file use "." instead of "-"
#   gene names:       "." in GEO gene names was replaced by "-" (e.g. ANKHD1.EIF4EBP3 -> ANKHD1-EIF4EBP3)
# Memory: about 8 GB RAM (the immune count file is a dense text matrix of 196,473 cells).
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
root    <- Sys.getenv("CRC_ROOT", ".")
raw_dir <- file.path(root, "data/raw")
tab_f   <- Sys.getenv("BARCODE_TABLE", file.path(raw_dir, "final_cell_barcodes.csv.gz"))
out_f   <- file.path(root, "data/rds/wang_subtypes_umap.rds")

cells <- fread(tab_f)
stopifnot(nrow(cells) == 61566, !anyDuplicated(cells$barcode))

read_geo_counts <- function(file, wanted, header_name) {
  hdr  <- names(fread(file, nrows = 0))               # first column = gene names
  idx  <- match(header_name, hdr)
  if (anyNA(idx)) stop(sum(is.na(idx)), " barcodes not found in ", basename(file))
  dt   <- fread(file, select = c(1L, idx), showProgress = FALSE)
  genes <- dt[[1]]; dt[, 1 := NULL]
  chunks <- split(seq_len(ncol(dt)), ceiling(seq_len(ncol(dt)) / 2000))
  m <- do.call(cbind, lapply(chunks, function(j)
    Matrix(as.matrix(dt[, j, with = FALSE]), sparse = TRUE)))
  rm(dt); invisible(gc())
  dimnames(m) <- list(gsub(".", "-", genes, fixed = TRUE), wanted)
  m
}

im <- cells[geo_sample == "GSM7058754_immune"]
ni <- cells[geo_sample == "GSM7058755_non_immune"]
cat("reading immune counts (", nrow(im), " cells) ...\n")
m_im <- read_geo_counts(file.path(raw_dir, "GSM7058754_immune_counts.txt.gz"), im$barcode, im$geo_barcode)
cat("reading non-immune counts (", nrow(ni), " cells) ...\n")
m_ni <- read_geo_counts(file.path(raw_dir, "GSM7058755_non_immune_counts.txt.gz"), ni$barcode,
                        gsub("-", ".", ni$geo_barcode, fixed = TRUE))

# The two GEO matrices have different gene sets; take the union and fill missing genes with 0.
genes <- sort(union(rownames(m_im), rownames(m_ni)))
pad <- function(m) {
  miss <- setdiff(genes, rownames(m))
  rbind(m, Matrix(0, length(miss), ncol(m), sparse = TRUE, dimnames = list(miss, colnames(m))))[genes, ]
}
counts <- cbind(pad(m_im), pad(m_ni))[, cells$barcode]
rm(m_im, m_ni); invisible(gc())
counts <- as(counts, "CsparseMatrix")

stopifnot(all(colSums(counts) == cells$nCount_RNA), all(colSums(counts > 0) == cells$nFeature_RNA))
cat("counts match the table:", nrow(counts), "genes x", ncol(counts), "cells\n")

meta <- data.frame(cells[, .(patient, library, sort_fraction, tissue, celltype, subtype_final, percent_mt)],
                   row.names = cells$barcode)
# column names used by the analysis scripts
meta$orig.ident <- meta$library; meta$sample <- meta$patient; meta$subset <- meta$tissue
meta$percent.mt <- meta$percent_mt

sc <- CreateSeuratObject(counts, meta.data = meta, project = "GSE225857")
sc <- NormalizeData(sc, verbose = FALSE)              # LogNormalize, scale factor 10,000
umap <- as.matrix(cells[, .(UMAP_1, UMAP_2)]); rownames(umap) <- cells$barcode; colnames(umap) <- c("umap_1", "umap_2")
sc[["umap"]] <- CreateDimReducObject(umap, key = "umap_", assay = "RNA")
Idents(sc) <- "subtype_final"

dir.create(dirname(out_f), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out_f)) file.copy(out_f, paste0(out_f, ".bak"), overwrite = TRUE)
saveRDS(sc, out_f)
cat("saved", out_f, "\n"); print(table(sc$tissue, sc$celltype))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "00_build_final_object_from_geo.sessionInfo.txt"))
})
