# REPRODUCIBILITY NOTE: the original run had no set.seed(); random step: sample(): 1/5 subsample of the Stanford reference per cell type before label transfer.
# The seed used is unknown, so re-running can give slightly different results than the published outputs.
#subtypes
#require(devtools)
#install_github('michaeljanuszyk/scTME')
library(Seurat)
library(SingleCellExperiment)
seurat <- readRDS(file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_lm_crc_origannot.rds"))
annot<- readRDS(file.path(Sys.getenv("CRC_ROOT", "."), "data/external/scTME_reference_dataset.rds"))

counts <- counts(annot)

ref <- CreateSeuratObject(counts = counts)
meta <- as.data.frame(colData(annot))
ref<- AddMetaData(ref, metadata = meta)

cell_types<-unique(ref$integrated.annotation)
all_random_cell_ids<-c()
for (i in cell_types){
  subset_type <- subset(ref, subset = integrated.annotation== i)
  num_cells <- length(colnames(subset_type))
  num_keep<- round(num_cells/5)
  random_cell_ids <- sample(colnames(subset_type), size = num_keep, replace = FALSE)
  all_random_cell_ids <- c(all_random_cell_ids, random_cell_ids)}

ref <- subset(ref, cells = all_random_cell_ids)

ref <- NormalizeData(ref)
ref <- FindVariableFeatures(ref)
ref <- ScaleData(ref)
ref <- RunPCA(ref)
ref <- FindNeighbors(ref, dims = 1:15)
ref <- FindClusters(ref)
saveRDS(ref, file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/reference_tme_atlas_stanford.rds"))

features <- SelectIntegrationFeatures(list(ref, seurat))
anchors <- FindTransferAnchors(
  reference = ref,
  query = seurat,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = ref$integrated.annotation, dims = 1:15)
seurat <- AddMetaData(seurat, metadata = predictions)

saveRDS(seurat, file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_atlas_annot.rds"))
seurat1<-seurat

#map each cell type separately
tp<-subset(seurat,celltype=="T & NK cells")
reft<-subset(ref,integrated.annotation.abbr=="Lym" )
features <- SelectIntegrationFeatures(list(reft, tp))
anchors <- FindTransferAnchors(
  reference = reft,
  query = tp,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = reft$integrated.annotation, dims = 1:15)
tp <- AddMetaData(tp, metadata = predictions)

stf<-subset(seurat,celltype=="Fibroblasts")

reff<-subset(ref,integrated.annotation.abbr=="Fib" | integrated.annotation.abbr=="Proliferating" |integrated.annotation.abbr=="Mur")
features <- SelectIntegrationFeatures(list(reff, stf))
anchors <- FindTransferAnchors(
  reference = reff,
  query = stf,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = reff$integrated.annotation, dims = 1:15)
stf <- AddMetaData(stf, metadata = predictions)
DimPlot(stf,group.by = "predicted.id",pt.size = 1.5)


end<-subset(seurat,celltype=="Endothelial")

refe<-subset(ref,integrated.annotation.abbr=="End" | integrated.annotation.abbr=="Proliferating" )
features <- SelectIntegrationFeatures(list(refe, end))
anchors <- FindTransferAnchors(
  reference = refe,
  query = end,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = refe$integrated.annotation, dims = 1:15)
end <- AddMetaData(end, metadata = predictions)
DimPlot(end,group.by = "predicted.id",pt.size = 1.5)


mp <-subset(seurat,celltype=="Myeloid cells" )

refm<-subset(ref,integrated.annotation.abbr=="Mye" | integrated.annotation.abbr=="Proliferating"     )
features <- SelectIntegrationFeatures(list(refm,mp))
anchors <- FindTransferAnchors(
  reference = refm,
  query =mp,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = refm$integrated.annotation, dims = 1:15)
mp <- AddMetaData(mp, metadata = predictions)
DimPlot(mp,group.by = "predicted.id",pt.size = 1.5)


b <-subset(seurat,celltype=="B cells" )

refb<-subset(ref, integrated.annotation.abbr=="Proliferating" |integrated.annotation.abbr== "Lym"     )
features <- SelectIntegrationFeatures(list(refb,b))
anchors <- FindTransferAnchors(
  reference = refb,
  query =b,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = refb$integrated.annotation, dims = 1:15)
b <- AddMetaData(b, metadata = predictions)
DimPlot(b,group.by = "predicted.id",pt.size = 1.5)


ma <-subset(seurat,celltype=="Mast cells" )

refma<-subset(ref, integrated.annotation.abbr=="Proliferating" |integrated.annotation== "Mye  Mast CPA3+"    )
features <- SelectIntegrationFeatures(list(refma,ma))
anchors <- FindTransferAnchors(
  reference = refma,
  query =ma,
  dims = 1:15,
  features = features
)
predictions <- TransferData(anchorset = anchors, refdata = refma$integrated.annotation, dims = 1:15)
ma <- AddMetaData(ma, metadata = predictions)
DimPlot(ma,group.by = "predicted.id",pt.size = 1.5)


#final annotation
seurat$subtype<-seurat$celltype
seurat$subtype[seurat$subtype=="T & NK cells"]<-tp$predicted.id
seurat$subtype[seurat$subtype=="Myeloid cells"]<-mp$predicted.id

seurat$subtype[seurat$subtype=="Fibroblasts"]<-stf$predicted.id
seurat$subtype[seurat$subtype=="B cells" ]<-b$predicted.id
seurat$subtype[seurat$subtype=="Mast cells" ]<-ma$predicted.id
seurat$subtype[seurat$subtype=="Endothelial" ]<-end$predicted.id
DimPlot(seurat, reduction = "umap", group.by = "subtype",pt.size = 1.5)
saveRDS(seurat, file.path(Sys.getenv("CRC_ROOT", "."), "data/rds/wang_subtypes_tme_atlas.rds"))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_wang_subtypes_tme_atlas.sessionInfo.txt"))
})
