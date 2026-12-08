# SCT label transfer of the broad cell types to the six Visium sections.
# Builds data/rds/wang_spatial_tme_subtypes.rds from the GEO GSE225857 Visium files:
# six sections with low-resolution H&E images, SCTransform / PCA / UMAP / clustering per
# section, and SCT-based label transfer of the broad cell types from the single-cell atlas.
# The per-compartment scores (prediction.score.Fibroblasts etc.) are used by Fig. 10B-C.
#
# Input:  data/raw/GSE225857_RAW_un/        (GSM7058756-61 files from GSE225857_RAW.tar, any sub-folders)
#         data/rds/wang_lm_crc_origannot.rds (LM + primary CRC cells with the original annotation)
# Tumour/epithelial cells are one class (prediction.score.Tumor...Epithelial). Not yet run.
# Output: data/rds/wang_spatial_tme_subtypes.rds   (named list C1-C4, L1, L2)

suppressPackageStartupMessages({
  library(Seurat)
  library(png)
  library(jsonlite)
})
options(future.globals.maxSize = 8 * 1024^3)

crc_base <- Sys.getenv("CRC_ROOT", ".")
raw_dir  <- file.path(crc_base, "data/raw/GSE225857_RAW_un")
rds_dir  <- file.path(crc_base, "data/rds")
rds_out  <- file.path(rds_dir, "wang_spatial_tme_subtypes.rds")
SAMPLES  <- c(C1 = "GSM7058756", C2 = "GSM7058757", C3 = "GSM7058758",
              C4 = "GSM7058759", L1 = "GSM7058760", L2 = "GSM7058761")

all_files <- list.files(raw_dir, recursive = TRUE, full.names = TRUE)
find_file <- function(sample, suffix) {
  pattern <- sprintf("^%s_%s[._]%s(\\.gz)?$", SAMPLES[[sample]], sample, suffix)
  hit <- all_files[grepl(pattern, basename(all_files))]
  if (!length(hit)) stop("Missing file for ", sample, ": ", suffix, " under ", raw_dir)
  hit[1]
}

read_section <- function(s) {
  counts <- ReadMtx(mtx = find_file(s, "matrix\\.mtx"), cells = find_file(s, "barcodes\\.tsv"),
                    features = find_file(s, "features\\.tsv"))
  obj <- CreateSeuratObject(counts = counts, assay = "Spatial", project = s)

  positions <- read.csv(find_file(s, "tissue_positions_list\\.csv"), header = FALSE,
                        col.names = c("barcode", "in_tissue", "row", "col", "imagerow", "imagecol"))
  positions <- positions[match(colnames(obj), positions$barcode), ]
  rownames(positions) <- positions$barcode
  obj <- AddMetaData(obj, positions[, -1])

  scales   <- fromJSON(find_file(s, "scalefactors_json\\.json"))
  img_file <- find_file(s, "tissue_lowres_image\\.png")
  if (grepl("\\.gz$", img_file)) {
    img_file <- R.utils::gunzip(img_file, destname = tempfile(fileext = ".png"), remove = FALSE)
  }
  obj@images[["slice1"]] <- new(
    "VisiumV1",
    image         = readPNG(img_file),
    # spot and fiducial are placeholders: the figures set pt.size.factor explicitly
    scale.factors = scalefactors(spot = 1, fiducial = 1, hires = scales$tissue_hires_scalef,
                                 lowres = scales$tissue_lowres_scalef),
    coordinates   = positions,
    assay         = "Spatial",
    key           = "slice1_"
  )

  obj <- SCTransform(obj, assay = "Spatial", verbose = FALSE)
  obj <- RunPCA(obj, assay = "SCT", verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "pca", dims = 1:30, verbose = FALSE)
  FindClusters(obj, resolution = 0.3, verbose = FALSE)
}

cat("Reading and normalising the Visium sections ...\n")
sp_list <- lapply(setNames(names(SAMPLES), names(SAMPLES)), function(s) {
  cat("  ", s, "\n")
  read_section(s)
})

cat("Preparing the single-cell reference ...\n")
ref <- readRDS(file.path(rds_dir, "wang_lm_crc_origannot.rds"))   # LM + primary CRC, original annotation
DefaultAssay(ref) <- "RNA"
ref <- SCTransform(ref, verbose = FALSE)
ref <- RunPCA(ref, verbose = FALSE)

cat("Transferring broad cell types (SCT) ...\n")
for (s in names(sp_list)) {
  sp <- sp_list[[s]]
  anchors <- FindTransferAnchors(reference = ref, query = sp, normalization.method = "SCT",
                                 reference.assay = "SCT", query.assay = "SCT",
                                 features = intersect(rownames(ref), rownames(sp)),
                                 dims = 1:30, verbose = FALSE)
  pred <- TransferData(anchorset = anchors, refdata = ref$celltype, dims = 1:30, verbose = FALSE)
  sp_list[[s]] <- AddMetaData(sp, pred)
  cat("  ", s, "done\n")
}

if (file.exists(rds_out)) file.copy(rds_out, paste0(rds_out, ".bak"), overwrite = TRUE)
saveRDS(sp_list, rds_out)
cat("Saved", rds_out, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_label_transfer_spatial_broad_sct.sessionInfo.txt"))
})
