#!/usr/bin/env Rscript
# d18_se7_correlation.R — r and p for D18 (INF module) vs SE7, same scoring as plot_se_d_spearman_heatmap.R
# Cell-level (n=61,566; inflated by pseudoreplication) + sample-level + subtype-level.
# Output: results/tables/d18_se7_correlation.csv
suppressPackageStartupMessages({ library(Seurat); library(readxl) })
ROOT <- Sys.getenv("CRC_ROOT", ".")
sc <- readRDS(file.path(ROOT, "data/rds/wang_subtypes_umap.rds")); DefaultAssay(sc) <- "RNA"
raw_d <- as.data.frame(read_excel(file.path(ROOT, "papers/raw/Table_S2_D_modules.xlsx"), sheet = "Genes"))
ids <- sub(" .*", "", colnames(raw_d)); g18 <- trimws(as.character(raw_d[[which(ids == "D18")]])); g18 <- unique(g18[!is.na(g18) & nzchar(g18) & g18 != "NA"])
se <- readRDS(file.path(ROOT, "papers/raw/SE_consensus_markers.rds"))
g18 <- intersect(g18, rownames(sc)); g7 <- intersect(se[["SE7"]], rownames(sc))
cat("D18 genes:", length(g18), " SE7 genes:", length(g7), "\n")
sc <- AddModuleScore(sc, list(g18), name = "D18tmp"); sc <- AddModuleScore(sc, list(g7), name = "SE7tmp")
md <- sc@meta.data; md$D18 <- md$D18tmp1; md$SE7 <- md$SE7tmp1
res <- function(x, y, level, n, m) data.frame(level = level, n = n, method = m,
  r = unname(cor.test(x, y, method = tolower(m), exact = FALSE)$estimate),
  p = cor.test(x, y, method = tolower(m), exact = FALSE)$p.value,
  logp = pnorm(-abs(atanh(cor(x, y, method = tolower(m))) * sqrt(length(x) - 3)), log.p = TRUE) / log(10))
out <- list()
for (m in c("Pearson", "Spearman")) out[[length(out) + 1]] <- res(md$D18, md$SE7, "cell", nrow(md), m)
for (lv in c("sample", "orig.ident", "subtype_final")) {
  a <- aggregate(cbind(D18, SE7) ~ md[[lv]], data = md, FUN = mean)
  for (m in c("Pearson", "Spearman")) out[[length(out) + 1]] <- res(a$D18, a$SE7, paste0("mean per ", lv), nrow(a), m)
}
R <- do.call(rbind, out); write.csv(R, file.path(ROOT, "results/tables/d18_se7_correlation.csv"), row.names = FALSE)
options(digits = 4, width = 200); print(R)

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_d18_se7_correlation.sessionInfo.txt"))
})
