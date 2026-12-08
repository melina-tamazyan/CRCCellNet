#!/usr/bin/env Rscript
# Doublet check for Mast_Proliferating (60 cells; plasma-marker co-expression flagged).
# DoubletFinder run per immune library (whole library, so doublet simulation is representative),
# then doublet calls / pANN compared for Mast_Proliferating vs Mast CPA3+ vs Plasma JCHAIN+.
suppressPackageStartupMessages({ library(Seurat); library(DoubletFinder); library(dplyr) })
set.seed(42)

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_tab  <- file.path(crc_base, "results", "tables", "doublet_mast_prolif")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

TARGET   <- "Mast_Proliferating"
PCS      <- 1:20
DBL_RATE <- 0.008   # ~0.8% per 1,000 cells loaded (10x)

sc  <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_filtered.rds"))
lib <- names(which(table(sc$orig.ident[sc$subtype_final == TARGET]) > 0))
cat("Libraries with", TARGET, ":", paste(lib, collapse = ", "), "\n")

res <- list()
for (l in lib) {
  cells <- colnames(sc)[sc$orig.ident == l]
  n     <- length(cells)
  cat(sprintf("\n== %s: %d cells ==\n", l, n))
  x <- CreateSeuratObject(counts = GetAssayData(sc, assay = "RNA", layer = "counts")[, cells])
  x$subtype_final <- sc$subtype_final[cells]
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, nfeatures = 2000, verbose = FALSE)
  x <- ScaleData(x, verbose = FALSE)
  x <- RunPCA(x, npcs = max(PCS), verbose = FALSE)
  x <- FindNeighbors(x, dims = PCS, verbose = FALSE)
  x <- FindClusters(x, resolution = 0.5, verbose = FALSE)

  sweep <- paramSweep(x, PCs = PCS, sct = FALSE)
  stats <- summarizeSweep(sweep, GT = FALSE)
  bcmvn <- find.pK(stats)
  pK    <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

  homotypic <- modelHomotypic(x$subtype_final)
  nExp      <- round(DBL_RATE * (n / 1000) * n)
  nExp_adj  <- round(nExp * (1 - homotypic))
  cat(sprintf("  pK=%.2f  nExp=%d  nExp_adj=%d\n", pK, nExp, nExp_adj))

  x <- doubletFinder(x, PCs = PCS, pN = 0.25, pK = pK, nExp = nExp_adj, sct = FALSE)
  pann <- grep("^pANN", colnames(x@meta.data), value = TRUE)
  cls  <- grep("^DF.classifications", colnames(x@meta.data), value = TRUE)
  res[[l]] <- data.frame(cell = colnames(x), library = l,
                         subtype = x$subtype_final,
                         pANN = x@meta.data[[pann]], call = x@meta.data[[cls]],
                         pK = pK, nExp_adj = nExp_adj, n_lib = n)
}
df <- bind_rows(res)
write.csv(df, file.path(out_tab, "doubletfinder_per_cell.csv"), row.names = FALSE)

# Plasma-marker co-expression (independent of DoubletFinder)
plasma <- c("JCHAIN", "IGHA1", "MZB1", "XBP1")
sub <- subset(sc, cells = df$cell)
sub <- AddModuleScore(sub, features = list(intersect(plasma, rownames(sub))), name = "plasma")
df$plasma_score <- sub$plasma1[df$cell]

summ <- df %>%
  filter(subtype %in% c(TARGET, "Mast CPA3+", "Plasma JCHAIN+")) %>%
  group_by(subtype) %>%
  summarise(n = n(), n_doublet = sum(call == "Doublet"),
            pct_doublet = round(100 * mean(call == "Doublet"), 1),
            median_pANN = round(median(pANN), 3),
            median_plasma_score = round(median(plasma_score), 3), .groups = "drop")
print(summ)
write.csv(summ, file.path(out_tab, "doubletfinder_summary.csv"), row.names = FALSE)

# Per-library breakdown for the target
print(df %>% filter(subtype == TARGET) %>% group_by(library) %>%
        summarise(n = n(), n_doublet = sum(call == "Doublet"), median_pANN = round(median(pANN), 3)))
cat("\nWilcoxon pANN, target vs Mast CPA3+:\n")
print(wilcox.test(pANN ~ subtype, data = filter(df, subtype %in% c(TARGET, "Mast CPA3+")))$p.value)
cat("Overall doublet % (all cells in these libraries):",
    round(100 * mean(df$call == "Doublet"), 1), "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "11_doublet_mast_prolif.sessionInfo.txt"))
})
