#!/usr/bin/env Rscript
# FindAllMarkers on subtype_final (54 subtypes, 61,566 cells)
# Output: results/tables/subtype_final_markers.csv

suppressPackageStartupMessages(library(Seurat))

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_path <- file.path(crc_base, "results", "tables", "subtype_final_markers.csv")

cat(format(Sys.time()), "Loading object...\n")
sc <- readRDS(file.path(crc_base, "data", "rds", "wang_subtypes_umap.rds"))
cat(sprintf("  %d cells, %d subtypes\n", ncol(sc),
            length(unique(sc$subtype_final))))

Idents(sc) <- "subtype_final"

cat(format(Sys.time()), "Running FindAllMarkers...\n")
markers <- FindAllMarkers(
  sc,
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.5,
  test.use        = "wilcox",
  verbose         = TRUE
)

cat(format(Sys.time()), sprintf("Done. %d marker rows\n", nrow(markers)))
write.csv(markers, out_path, row.names = FALSE)
cat("Saved:", out_path, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_find_subtype_markers.sessionInfo.txt"))
})
