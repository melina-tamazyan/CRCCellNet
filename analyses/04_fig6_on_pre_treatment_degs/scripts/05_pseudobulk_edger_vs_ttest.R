#!/usr/bin/env Rscript
# Compare the one-sample t-test (scr/volcano_pseudobulk_lm_crc.R) against a
# proper edgeR-LRT/QLF pseudobulk test, per Squair et al. 2021
# (papers/summaries/squair-2021_false-discoveries-single-cell-de.md).
#
# Reframing: our t-test asks "does per-patient mean(UP module score - DN
# module score) differ from 0?" The directly comparable edgeR analog is a
# PAIRED design on raw pseudobulk counts: for each patient, one pseudobulk
# "sample" for the UP gene panel and one for the DN gene panel (library-size
# offset = that patient's total pseudobulk UMI count), with patient as a
# blocking factor and condition (UP/DN) as the term of interest -- this is
# edgeR's standard paired/repeated-measures design, here applied to raw counts
# instead of AddModuleScore's background-corrected composite.
#
# Compares cell-type level (well-powered, n=6-7 patients) plus the mCAF/ssCAF
# subtypes that motivated this investigation, for On-vs-Pre.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(readxl)
  library(dplyr)
})

source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
excel_in <- file.path(crc_base, "papers", "raw", "Table_S3_DEG_on_vs_pre.xlsx")
tbl_dir  <- file.path(crc_base, "results", "tables")

MIN_CELLS_PER_UNIT <- 5
MIN_UNITS <- 3

# ── 1. Load single-cell object + raw counts ──────────────────────────────────
cat("Loading wang_subtypes_umap.rds ...\n")
sc <- readRDS(file.path(rds_dir, "wang_subtypes_umap.rds"))
counts <- GetAssayData(sc, assay = "RNA", layer = "counts")
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

md <- sc@meta.data
orig <- as.character(md$subtype_final)
md$subtype_renamed <- ifelse(orig %in% names(SUBTYPE_RENAME), SUBTYPE_RENAME[orig], orig)
md$tissue <- dplyr::recode(md$subset, "Liver Metastases" = "LM", "Primary CRC" = "CRC")
md$lib_size <- md$nCount_RNA

# ── 2. Gene panels ────────────────────────────────────────────────────────────
cat("Loading gene panels ...\n")
up_df <- as.data.frame(read_excel(excel_in, sheet = "upregulated"), stringsAsFactors = FALSE)
dn_df <- as.data.frame(read_excel(excel_in, sheet = "downregulated"), stringsAsFactors = FALSE)
up_df <- up_df[order(up_df$pvalue), ]; dn_df <- dn_df[order(dn_df$pvalue), ]
up_df <- up_df[!is.na(up_df$symbol) & nzchar(up_df$symbol), ]
dn_df <- dn_df[!is.na(dn_df$symbol) & nzchar(dn_df$symbol), ]
onpre_up_genes <- intersect(unique(up_df$symbol[1:100]), rownames(sc))
onpre_dn_genes <- intersect(unique(dn_df$symbol[1:100]), rownames(sc))
cat(sprintf("  On-vs-Pre: %d UP genes, %d DN genes\n", length(onpre_up_genes), length(onpre_dn_genes)))


# ── 3. Per-cell panel sums ────────────────────────────────────────────────────
cat("Summing per-cell panel counts ...\n")
md$onpre_up <- Matrix::colSums(counts[onpre_up_genes, , drop = FALSE])
md$onpre_dn <- Matrix::colSums(counts[onpre_dn_genes, , drop = FALSE])

# ── 4. Pseudobulk per (group, sample, tissue) ────────────────────────────────
build_pseudobulk <- function(md, group_col, up_col, dn_col) {
  md %>%
    group_by(.data[[group_col]], sample, tissue) %>%
    summarise(up = sum(.data[[up_col]]), dn = sum(.data[[dn_col]]),
              lib = sum(lib_size), n_cells = n(), .groups = "drop") %>%
    filter(n_cells >= MIN_CELLS_PER_UNIT) %>%
    rename(group = 1)
}

# ── 5. t-test (existing method) vs edgeR paired QLF test (new) ──────────────
compare_group <- function(unit, g, t) {
  sub <- unit[unit$group == g & unit$tissue == t, ]
  if (nrow(sub) < MIN_UNITS) return(NULL)
  n <- nrow(sub)

  # t-test on per-patient log ratio (CPM-based, parallel to AddModuleScore diff)
  cpm_up <- 1e6 * sub$up / sub$lib
  cpm_dn <- 1e6 * sub$dn / sub$lib
  logfc_patient <- log2(cpm_up + 1) - log2(cpm_dn + 1)
  tt <- t.test(logfc_patient, mu = 0)

  # edgeR: paired design, 1 synthetic feature x 2n samples (UP/DN x patient), blocked by patient
  edger_res <- tryCatch({
    y <- matrix(c(sub$up, sub$dn), nrow = 1)
    colnames(y) <- c(paste0("UP_", sub$sample), paste0("DN_", sub$sample))
    lib <- c(sub$lib, sub$lib)
    patient <- factor(rep(sub$sample, 2))
    condition <- factor(rep(c("UP", "DN"), each = n), levels = c("DN", "UP"))
    design <- model.matrix(~ patient + condition)
    if (nrow(design) - qr(design)$rank < 1) stop("insufficient residual df")

    dge <- DGEList(counts = y, lib.size = lib)
    dge <- estimateGLMCommonDisp(dge, design)
    fit <- glmQLFit(dge, design, dispersion = dge$common.dispersion)
    lrt <- glmQLFTest(fit, coef = "conditionUP")
    tt_edger <- topTags(lrt, n = 1)$table
    data.frame(logFC = tt_edger$logFC, PValue = tt_edger$PValue)
  }, error = function(e) data.frame(logFC = NA, PValue = NA))

  data.frame(
    group = g, tissue = t, n_patients = n,
    ttest_logFC = unname(tt$estimate), ttest_p = tt$p.value,
    edger_logFC = edger_res$logFC, edger_p = edger_res$PValue
  )
}

run_comparison <- function(md, group_col, up_col, dn_col, groups_to_test) {
  unit <- build_pseudobulk(md, group_col, up_col, dn_col)
  out <- lapply(groups_to_test, function(gt) compare_group(unit, gt$group, gt$tissue))
  df <- do.call(rbind, Filter(Negate(is.null), out))
  df$ttest_p_adj <- p.adjust(df$ttest_p, method = "BH")
  df$edger_p_adj <- p.adjust(df$edger_p, method = "BH")
  df$ttest_sig <- df$ttest_p_adj < 0.05
  df$edger_sig <- df$edger_p_adj < 0.05
  df$agree <- df$ttest_sig == df$edger_sig
  df[order(df$group, df$tissue), ]
}

# ── 6. Cell-type level (7 types x 2 tissues) ──────────────────────────────────
ct_present <- unique(md$cell_type)
ct_groups <- expand.grid(group = ct_present, tissue = c("LM", "CRC"), stringsAsFactors = FALSE)
ct_groups <- split(ct_groups, seq_len(nrow(ct_groups)))

cat("\n--- On-vs-Pre: cell-type level t-test vs edgeR ---\n")
onpre_ct <- run_comparison(md, "cell_type", "onpre_up", "onpre_dn", ct_groups)
print(onpre_ct[, c("group","tissue","n_patients","ttest_logFC","ttest_p_adj","edger_logFC","edger_p_adj","agree")])


# ── 7. Disputed subtypes: mCAF/ssCAF (motivated this whole check) ───────────
disputed <- c("mCAF_1","mCAF_2","ssCAF_1","ssCAF_2")
disputed_groups <- expand.grid(group = disputed, tissue = c("LM","CRC"), stringsAsFactors = FALSE)
disputed_groups <- split(disputed_groups, seq_len(nrow(disputed_groups)))

cat("\n--- On-vs-Pre: mCAF/ssCAF subtypes t-test vs edgeR ---\n")
onpre_sub <- run_comparison(md, "subtype_renamed", "onpre_up", "onpre_dn", disputed_groups)
print(onpre_sub[, c("group","tissue","n_patients","ttest_logFC","ttest_p_adj","edger_logFC","edger_p_adj","agree")])


# ── 8. Save + summarize agreement ─────────────────────────────────────────────
write.csv(onpre_ct,  file.path(tbl_dir, "compare_ttest_edger_onpre_celltype.csv"), row.names = FALSE)
write.csv(onpre_sub, file.path(tbl_dir, "compare_ttest_edger_onpre_mcaf_sscaf.csv"), row.names = FALSE)

all_df <- rbind(onpre_ct, onpre_sub)
all_df <- all_df[!is.na(all_df$edger_p_adj), ]
cat(sprintf("\n=== Overall agreement: %d/%d (%.0f%%) significance calls match between t-test and edgeR ===\n",
    sum(all_df$agree), nrow(all_df), 100 * mean(all_df$agree)))
cat("Direction (sign of logFC) agreement:", sum(sign(all_df$ttest_logFC) == sign(all_df$edger_logFC)),
    "/", nrow(all_df), "\n")
cat(sprintf("Correlation of -log10(p_adj) between methods: %.3f\n",
    cor(-log10(all_df$ttest_p_adj + 1e-300), -log10(all_df$edger_p_adj + 1e-300), method = "spearman")))

cat("\nDone. Tables:", tbl_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_pseudobulk_edger_vs_ttest.sessionInfo.txt"))
})
