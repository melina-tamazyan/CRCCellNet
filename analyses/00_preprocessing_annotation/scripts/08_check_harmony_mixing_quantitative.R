#!/usr/bin/env Rscript
# Quantitative check (not just visual): for each cell, what fraction of its
# k nearest neighbors in PCA space (pre-Harmony) vs Harmony space share its
# patient label? Compared against the "expected if fully mixed" baseline
# (the patient's own share of cells in that compartment). Run overall and
# per major compartment, since the visual flag was specific to epithelial.

suppressPackageStartupMessages({ library(Seurat); library(RANN); library(dplyr) })
set.seed(42)

crc_base <- Sys.getenv("CRC_ROOT", ".")
sc <- readRDS(file.path(crc_base, "data/rds/wang_subtypes_umap_harmony_TEST.rds"))
cat("Loaded:", ncol(sc), "cells\n")

K <- 30
N_PCS <- 20

same_patient_frac <- function(emb, patient, k = K) {
  nn <- RANN::nn2(emb, k = k + 1)$nn.idx[, -1, drop = FALSE]  # drop self
  patient_mat <- matrix(patient[nn], nrow = nrow(nn))
  rowMeans(patient_mat == patient)
}

pca_emb     <- Embeddings(sc, "pca")[, 1:N_PCS]
harmony_emb <- Embeddings(sc, "harmony")[, 1:N_PCS]
patient     <- as.character(sc$sample)
celltype    <- as.character(sc$celltype)

cat("Computing same-patient neighbor fraction (k=", K, ", PCA space, pre-Harmony)...\n")
frac_pca     <- same_patient_frac(pca_emb, patient)
cat("Computing same-patient neighbor fraction (Harmony space)...\n")
frac_harmony <- same_patient_frac(harmony_emb, patient)

df <- data.frame(celltype = celltype, patient = patient,
                  frac_pca = frac_pca, frac_harmony = frac_harmony)

# expected fraction under random mixing = patient's own share of cells
# within that compartment (if an island were perfectly mixed, this is the
# "floor" value you'd see purely from composition, not segregation)
expected <- df %>% count(celltype, patient) %>% group_by(celltype) %>%
  mutate(expected_frac = n / sum(n)) %>% ungroup() %>% select(-n)
df <- left_join(df, expected, by = c("celltype", "patient"))

summ <- df %>% group_by(celltype) %>%
  summarise(n = n(),
            mean_frac_pca     = mean(frac_pca),
            mean_frac_harmony = mean(frac_harmony),
            mean_expected     = mean(expected_frac),
            .groups = "drop") %>%
  arrange(desc(mean_frac_pca))
cat("\nPer cell-type: mean same-patient-neighbor fraction (k=30)\n")
cat("  (expected = floor from compartment's own patient composition if fully mixed)\n\n")
print(as.data.frame(summ), row.names = FALSE)

overall <- df %>% summarise(mean_frac_pca = mean(frac_pca), mean_frac_harmony = mean(frac_harmony),
                             mean_expected = mean(expected_frac))
cat("\nOverall (all cells):\n")
print(as.data.frame(overall), row.names = FALSE)

out <- file.path(crc_base, "results/tables/harmony_mixing_check.csv")
write.csv(summ, out, row.names = FALSE)
cat("\nSaved:", out, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "08_check_harmony_mixing_quantitative.sessionInfo.txt"))
})
