#!/usr/bin/env Rscript
# Gene set dot plot — Epi1–5 subtypes × 10 gene programs
# Uses canonical make_dotplot() from manuscript_figure_utils.R:
#   groups (Epi1-5) as COLUMNS at the TOP, gene sets as ROWS on the RIGHT

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
source(file.path(crc_base, "scr", "manuscript_figure_utils.R"))

rds_dir <- file.path(crc_base, "data", "rds", "wang_subtypes_tme_atlas_by_celltype")
out_dir <- file.path(crc_base, "results", "figures", "epithelial", "gene_set_dotplot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Build gene sets ─────────────────────────────────────────────────────────
load(file.path(Sys.getenv("CRC_ROOT", "."), "data/external/opossom.genesets.RData"))
hs <- opossom.genesets$hsapiens

ensg_to_symbol <- function(gs_entry) {
  ensg <- gs_entry[[1]]
  syms <- suppressMessages(
    mapIds(org.Hs.eg.db, keys = ensg,
           column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  )
  unique(na.omit(as.character(syms)))
}

get_h    <- function(nm) msigdbr(species="Homo sapiens", collection="H") %>%
              filter(gs_name == nm) %>% pull(gene_symbol) %>% unique()
get_3ca  <- function(nm) msigdbr(species="Homo sapiens", collection="C4", subcollection="3CA") %>%
              filter(gs_name == nm) %>% pull(gene_symbol) %>% unique()
get_gobp <- function(nm) msigdbr(species="Homo sapiens", collection="C5", subcollection="GO:BP") %>%
              filter(gs_name == nm) %>% pull(gene_symbol) %>% unique()

gl    <- read.csv(file.path(crc_base, "data", "csv", "Gene_localization.csv"))
chr13 <- unique(gl$Symbol[grepl("^13 ", gl$Chromosome) & nchar(gl$Symbol) > 0])

gene_sets <- list(
  "Wirth Mucosa"             = ensg_to_symbol(hs[["WIRTH_Mucosa"]]),
  "Tirosh MP19 EpiSen"       = get_3ca("GAVISH_3CA_MALIGNANT_METAPROGRAM_19_EPITHELIAL_SENESCENCE"),
  "HALLMARK Spermatogenesis" = get_h("HALLMARK_SPERMATOGENESIS"),
  "Tirosh Epi Stress"        = get_3ca("GAVISH_3CA_METAPROGRAM_EPITHELIAL_STRESS"),
  "Cell Cycle"               = unique(c(cc.genes.updated.2019$s.genes, cc.genes.updated.2019$g2m.genes)),
  "HALLMARK MYC Targets V1"  = get_h("HALLMARK_MYC_TARGETS_V1"),
  "HALLMARK OxPhos"          = get_h("HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
  "Chr 13"                   = chr13,
  "Epi Differentiation"      = get_gobp("GOBP_INTESTINAL_EPITHELIAL_CELL_DIFFERENTIATION"),
  "HALLMARK EMT"             = get_h("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
)

cat("Gene set sizes:\n")
for (nm in names(gene_sets)) cat(sprintf("  %-30s %d genes\n", nm, length(gene_sets[[nm]])))

# ── 2. Load epithelial object ──────────────────────────────────────────────────
cat("\nLoading Tumor_Epithelial_annotated.rds...\n")
sc <- readRDS(file.path(rds_dir, "Tumor_Epithelial_annotated.rds"))
cat(sprintf("  %d cells, %d genes\n", ncol(sc), nrow(sc)))

# ── 3. Score each gene set via canonical score_set() ──────────────────────────
cat("Scoring gene sets...\n")
score_cols  <- character(0)
score_labels <- character(0)

for (nm in names(gene_sets)) {
  pfx <- paste0("GS_", gsub("[^A-Za-z0-9]", "_", nm))
  r   <- score_set(sc, gene_sets[[nm]], pfx)
  pct <- round(100 * length(intersect(gene_sets[[nm]], rownames(sc))) /
                 max(length(gene_sets[[nm]]), 1))
  cat(sprintf("  %-30s %d/%d (%d%%)", nm,
              length(intersect(gene_sets[[nm]], rownames(sc))),
              length(gene_sets[[nm]]), pct))
  if (is.na(r$col)) { cat("  !! Skipped\n"); next }
  sc           <- r$sc
  score_cols   <- c(score_cols,  r$col)
  score_labels <- c(score_labels, nm)
  cat("\n")
}
cat(sprintf("  %d/%d sets scored\n", length(score_cols), length(gene_sets)))

# ── 4. Epi subtype column — canonical Epi_1…Epi_5 from SUBTYPE_RENAME ─────────
EPI_ORDER <- c("Epi Stem-like KRT4+", "Epi Progenitor NETO2+",
               "Epi Metabolic IFI44L+", "Epi Invasive IGF2+",
               "Epi Hepatocyte-like ALB+")
EPI_RENAMED <- SUBTYPE_RENAME[EPI_ORDER]   # Epi_1 … Epi_5

sc$epi_label <- factor(unname(EPI_RENAMED[as.character(sc$epi_subtype_named)]),
                       levels = unname(EPI_RENAMED))

# ── 5. Protocol dot plot via make_dotplot() ────────────────────────────────────
# Desired row order top→bottom (as annotated by user); "Epi Differentiation" excluded
DESIRED_ORDER <- c(
  "HALLMARK Spermatogenesis",
  "Chr 13",
  "HALLMARK MYC Targets V1",
  "Cell Cycle",
  "HALLMARK OxPhos",
  "Tirosh MP19 EpiSen",
  "Wirth Mucosa",
  "Tirosh Epi Stress",
  "HALLMARK EMT"
)

keep      <- match(DESIRED_ORDER, score_labels)
keep      <- keep[!is.na(keep)]
ord_cols  <- score_cols[keep]
ord_labels <- score_labels[keep]

make_dotplot(sc, ord_cols, ord_labels,
             "Gene set scores across CRC epithelial subtypes",
             file.path(out_dir, "epi_gene_set_dotplot.png"),
             group_col  = "epi_label",
             width      = 9,
             height     = 4.9,
             label_size = 17)

cat("\nDone. Output:", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "16_epi_geneset_dotplot.sessionInfo.txt"))
})
