#!/usr/bin/env Rscript
# spatial_bulk_mapping_scores.R
# Map bulk-derived programmes onto the six Visium sections and tabulate scores.
#   DEG groups (Table_S3 on-vs-pre; UP = On-enriched, DN = Pre-enriched; top 20 / 21-50 / 51-100 by p)
#   D1-D28 (Table_S2 D modules), SE1-SE9 (SE_consensus_markers.rds)
# Scoring: AddModuleScore on the SCT assay, same as deg_on_vs_pre_spatial.R / d_modules_spatial.R.
# Outputs (results/tables/):
#   spatial_bulk_mapping_sample_means.csv   mean score per section x programme
#   spatial_bulk_mapping_spot_cor.csv       spot-level Pearson/Spearman, D18 vs SE7 (per section + pooled)
#   spatial_bulk_mapping_gene_coverage.csv  genes in set / genes detected
suppressPackageStartupMessages({ library(Seurat); library(readxl); library(dplyr) })
ROOT <- Sys.getenv("CRC_ROOT", "."); setwd(ROOT)
SAMPLES <- c("C1", "C2", "C3", "C4", "L1", "L2")

up <- as.data.frame(read_excel("papers/raw/Table_S3_DEG_on_vs_pre.xlsx", sheet = "upregulated"))
dn <- as.data.frame(read_excel("papers/raw/Table_S3_DEG_on_vs_pre.xlsx", sheet = "downregulated"))
clean <- function(d) { d <- d[order(d$pvalue), ]; d$symbol[!is.na(d$symbol) & nzchar(d$symbol)] }
up <- clean(up); dn <- clean(dn)
sets <- list("On-up 1-20" = up[1:20], "On-up 21-50" = up[21:50], "On-up 51-100" = up[51:100],
             "Pre-up 1-20" = dn[1:20], "Pre-up 21-50" = dn[21:50], "Pre-up 51-100" = dn[51:100])
rd <- as.data.frame(read_excel("papers/raw/Table_S2_D_modules.xlsx", sheet = "Genes"))
for (i in seq_along(rd)) { g <- trimws(as.character(rd[[i]])); sets[[sub(" .*", "", colnames(rd)[i])]] <- unique(g[!is.na(g) & nzchar(g) & g != "NA"]) }
se <- readRDS("papers/raw/SE_consensus_markers.rds"); for (n in names(se)) sets[[n]] <- se[[n]]

sp <- readRDS("data/rds/wang_spatial_tme_subtypes.rds")
means <- list(); cov <- list(); spot <- list()
for (s in SAMPLES) {
  o <- sp[[s]]; if ("SCT" %in% Assays(o)) DefaultAssay(o) <- "SCT"; f <- rownames(o)
  for (nm in names(sets)) {
    gi <- intersect(sets[[nm]], f); cov[[paste(s, nm)]] <- data.frame(sample = s, program = nm, n_set = length(sets[[nm]]), n_detected = length(gi))
    if (length(gi) < 3) next
    o <- AddModuleScore(o, features = list(gi), name = "tmp", assay = DefaultAssay(o), search = FALSE)
    v <- o$tmp1; o$tmp1 <- NULL
    means[[paste(s, nm)]] <- data.frame(sample = s, program = nm, mean_score = mean(v), n_spots = length(v))
    if (nm %in% c("D18", "SE7")) spot[[paste(s, nm)]] <- data.frame(sample = s, program = nm, spot = colnames(o), score = v)
  }
  cat(s, "done\n")
}
M <- bind_rows(means); write.csv(M, "results/tables/spatial_bulk_mapping_sample_means.csv", row.names = FALSE)
write.csv(bind_rows(cov), "results/tables/spatial_bulk_mapping_gene_coverage.csv", row.names = FALSE)
sp2 <- bind_rows(spot) |> tidyr::pivot_wider(names_from = program, values_from = score)
cr <- function(d, lab) data.frame(sample = lab, n_spots = nrow(d),
  pearson = cor(d$D18, d$SE7), spearman = cor(d$D18, d$SE7, method = "spearman"))
C <- bind_rows(lapply(SAMPLES, function(s) cr(sp2[sp2$sample == s, ], s)), cr(sp2, "pooled"))
write.csv(C, "results/tables/spatial_bulk_mapping_spot_cor.csv", row.names = FALSE)
options(width = 200, digits = 3)
print(tidyr::pivot_wider(M[, 1:3], names_from = sample, values_from = mean_score), n = 60); print(C)

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "11_spatial_bulk_mapping_scores.sessionInfo.txt"))
})
