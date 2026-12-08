# Spatial CellChat on each of the six Visium sections, grouped by the broad cell type of each spot.
# Input:  data/rds/wang_spatial_tme_subtypes.rds        (01_label_transfer_spatial_broad_sct.R)
#         data/raw/GSE225857_RAW_un/                    (scalefactors_json of each section)
# Output: data/rds/cellchat_spatial_wang_subtype.RData  (named list C1-L2; read by scripts 15 and 16)

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(jsonlite)
})
set.seed(42)

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_out  <- file.path(crc_base, "data/rds/cellchat_spatial_wang_subtype.RData")
sp <- readRDS(file.path(crc_base, "data/rds/wang_spatial_tme_subtypes.rds"))
json_files <- list.files(file.path(crc_base, "data/raw/GSE225857_RAW_un"),
                         pattern = "scalefactors_json[.]json([.]gz)?$", recursive = TRUE, full.names = TRUE)

cellchat.list <- list()
for (samp in names(sp)) {
  message("Processing sample: ", samp)

  spatial.locs <- GetTissueCoordinates(sp[[samp]], scale = NULL, cols = c("imagerow", "imagecol"))

  json <- json_files[grepl(paste0("_", samp, "[._]"), basename(json_files))]
  if (!length(json)) stop("Missing scalefactor file for ", samp)
  scalefactors <- fromJSON(json[1])

  spot.size <- 65
  spatial.factors <- data.frame(ratio = spot.size / scalefactors$spot_diameter_fullres, tol = spot.size / 2)

  cellchat <- createCellChat(object = sp[[samp]], meta = sp[[samp]]@meta.data, group.by = "predicted.id",
                             datatype = "spatial", coordinates = spatial.locs,
                             spatial.factors = spatial.factors)
  cellchat@DB <- subsetDB(CellChatDB.human)
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat, variable.both = FALSE)
  cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1, distance.use = TRUE,
                                interaction.range = 250, scale.distance = 0.1,
                                contact.dependent = TRUE, contact.range = 100)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat.list[[samp]] <- aggregateNet(cellchat)
}

if (file.exists(rds_out)) file.copy(rds_out, paste0(rds_out, ".bak"), overwrite = TRUE)
saveRDS(cellchat.list, rds_out)

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "14_cellchat_wang_sp.sessionInfo.txt"))
})
