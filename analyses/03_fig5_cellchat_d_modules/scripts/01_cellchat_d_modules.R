#!/usr/bin/env Rscript
# cellchat_d_modules.R
#
# CellChat ligand-receptor networks filtered per D module (D1-D28).
# Exact same workflow as cellchat_deg_on_pre_comparison.R but using D module
# gene sets from Table_S2_D_modules.xlsx instead of on/pre DEG gene lists.
#
# For each D module: CellChatDB is restricted to LR interactions where at
# least one partner (ligand, receptor, or complex subunit) is in that module's
# gene set. This isolates which cell-type communication routes operate through
# each NMF gene program.
#
# Output:
#   results/figures/cellchat_d_modules/
#     circle_D{N}_count.pdf         — individual circle plot per module
#     circle_panel.png              — all modules in one panel (4 col)
#     total_interactions_barplot.png — D module ranking by total interactions
#     interaction_heatmap.png        — cell-type-pair × D module heat map
#   data/rds/cellchat_d_modules/
#     cellchat_D{N}.rds             — CellChat object per module

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(readxl)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(png)
  library(grid)
  library(gridExtra)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
raw_dir  <- file.path(crc_base, "papers", "raw")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_d_modules")
rds_out  <- file.path(rds_dir, "cellchat_d_modules")
dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(rds_out,  recursive = TRUE, showWarnings = FALSE)

SUBSAMPLE_FRAC <- 0.25
MIN_CELLS      <- 10
MIN_LR_IN_DB   <- 3    # skip module if fewer than this LR interactions survive
set.seed(42)

# ── Helper: expand complex names to subunit genes ─────────────────────────────
expand_complex <- function(name, complex_df) {
  out <- character(0)
  for (nm in name) {
    if (!is.na(nm) && nm != "" && nm %in% rownames(complex_df)) {
      subs <- as.character(complex_df[nm, ])
      out  <- c(out, subs[!is.na(subs) & subs != ""])
    } else if (!is.na(nm) && nm != "") {
      out <- c(out, nm)
    }
  }
  out
}

# ── Helper: subset CellChatDB to interactions involving a gene set ────────────
subset_db_by_genes <- function(db, gene_vec, label = "") {
  idf        <- db$interaction
  complex_df <- db$complex
  gene_set   <- unique(as.character(gene_vec))

  in_set <- vapply(seq_len(nrow(idf)), function(i) {
    genes <- expand_complex(c(idf$ligand[i], idf$receptor[i]), complex_df)
    for (col in c("agonist", "antagonist", "co_A_receptor", "co_inhibitory")) {
      if (col %in% colnames(idf)) {
        val <- idf[[col]][i]
        if (!is.na(val) && val != "")
          genes <- c(genes, expand_complex(val, complex_df))
      }
    }
    any(genes %in% gene_set)
  }, logical(1))

  n_keep <- sum(in_set)
  cat(sprintf("  [%s] %d / %d LR interactions retained\n", label, n_keep, nrow(idf)))
  list(db = if (n_keep > 0) subsetDB(db, search = idf$interaction_name[in_set], key = "interaction_name") else NULL,
       n_lr = n_keep)
}

# ── Helper: run standard CellChat pipeline ────────────────────────────────────
run_cellchat_pipeline <- function(cc, label) {
  cat(sprintf("  Running pipeline: %s\n", label))
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean")
  cc <- filterCommunication(cc, min.cells = MIN_CELLS)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc
}

# ── Section 1: Load D module gene sets ────────────────────────────────────────
cat("\n── Section 1: Load D module gene sets ───────────────────────────────────\n")
raw_d   <- as.data.frame(read_excel(
  file.path(raw_dir, "Table_S2_D_modules.xlsx"), sheet = "Genes"))
mod_ids <- sub(" .*", "", colnames(raw_d))
gene_sets <- setNames(lapply(seq_along(mod_ids), function(i) {
  g <- trimws(as.character(raw_d[[i]]))
  unique(g[!is.na(g) & nzchar(g) & g != "NA"])
}), mod_ids)
cat(sprintf("  %d D modules loaded\n", length(gene_sets)))
for (m in names(gene_sets)) cat(sprintf("    %s: %d genes\n", m, length(gene_sets[[m]])))

# ── Section 2: Load Seurat object and subsample ───────────────────────────────
cat("\n── Section 2: Load and subsample Seurat object ──────────────────────────\n")
sc_full <- readRDS(file.path(rds_dir, "wang_subtypes_umap_filtered.rds"))
cat(sprintf("  Full object: %d cells\n", ncol(sc_full)))
DefaultAssay(sc_full) <- "RNA"

# 25% proportional subsample per cell type
cell_types <- unique(sc_full$celltype)
keep_cells <- unlist(lapply(cell_types, function(ct) {
  idx <- which(sc_full$celltype == ct)
  sample(idx, size = max(1, round(length(idx) * SUBSAMPLE_FRAC)), replace = FALSE)
}))
sc <- sc_full[, keep_cells]
rm(sc_full); gc()
cat(sprintf("  Subsampled: %d cells\n", ncol(sc)))
print(table(sc$celltype))

# ── Section 3: Pre-filter CellChatDB ─────────────────────────────────────────
cat("\n── Section 3: Pre-check CellChatDB coverage per module ─────────────────\n")
CellChatDB <- CellChatDB.human
db_checks <- lapply(names(gene_sets), function(m) {
  r <- subset_db_by_genes(CellChatDB, gene_sets[[m]], label = m)
  list(module = m, n_lr = r$n_lr, db = r$db)
})
skip_modules <- sapply(db_checks, function(x) x$n_lr < MIN_LR_IN_DB)
cat(sprintf("\n  Modules with >= %d LR interactions: %d / %d\n",
            MIN_LR_IN_DB, sum(!skip_modules), length(mod_ids)))
if (any(skip_modules)) {
  cat("  Skipping:", paste(mod_ids[skip_modules], collapse = ", "), "\n")
}

# ── Section 4: Run CellChat per module ───────────────────────────────────────
cat("\n── Section 4: Run CellChat per D module ─────────────────────────────────\n")
count_list <- list()   # module → count matrix

for (i in seq_along(db_checks)) {
  chk <- db_checks[[i]]
  mid <- chk$module
  if (chk$n_lr < MIN_LR_IN_DB) {
    cat(sprintf("  [SKIP] %s — only %d LR pairs\n", mid, chk$n_lr))
    next
  }

  rds_f <- file.path(rds_out, paste0("cellchat_", mid, ".rds"))
  if (file.exists(rds_f)) {
    cat(sprintf("  [CACHED] %s — loading from disk\n", mid))
    cc <- readRDS(rds_f)
  } else {
    cat(sprintf("  [RUN] %s (%d LR pairs, %d module genes)\n",
                mid, chk$n_lr, length(gene_sets[[mid]])))
    cc <- createCellChat(object = sc, meta = sc@meta.data, group.by = "celltype")
    cc@DB <- chk$db
    cc <- tryCatch(
      run_cellchat_pipeline(cc, mid),
      error = function(e) { message("  ERROR in ", mid, ": ", e$message); NULL }
    )
    if (is.null(cc)) next
    saveRDS(cc, rds_f)
    cat(sprintf("  Saved: %s\n", basename(rds_f)))
  }

  # Extract count matrix
  if (!is.null(cc@net$count)) {
    cnt <- cc@net$count
    cat(sprintf("    Total interactions: %d  |  groups: %s\n",
                sum(cnt, na.rm = TRUE), paste(rownames(cnt), collapse = ", ")))
    count_list[[mid]] <- cnt
  }

  # Circle plot (per module)
  pdf_f <- file.path(out_dir, sprintf("circle_%s_count.pdf", mid))
  if (!file.exists(pdf_f) && !is.null(cc@net$count)) {
    tryCatch({
      pdf(pdf_f, width = 8, height = 7)
      netVisual_circle(cc@net$count,
                       vertex.weight = as.numeric(table(cc@idents)),
                       weight.scale  = TRUE,
                       label.edge    = FALSE,
                       title.name    = sprintf("%s — interaction count", mid))
      dev.off()
    }, error = function(e) {
      dev.off(); message("  Circle plot error for ", mid, ": ", e$message)
    })
  }
}

cat(sprintf("\nCompleted: %d / %d modules have CellChat results\n",
            length(count_list), sum(!skip_modules)))

# ── Section 5: Summary barplot ────────────────────────────────────────────────
cat("\n── Section 5: Summary barplot ───────────────────────────────────────────\n")
bar_df <- data.frame(
  module = names(count_list),
  total  = sapply(count_list, function(m) sum(m, na.rm = TRUE))
)
bar_df <- bar_df[order(-bar_df$total), ]
bar_df$module <- factor(bar_df$module, levels = bar_df$module)

p_bar <- ggplot(bar_df, aes(x = module, y = total, fill = total)) +
  geom_col() +
  scale_fill_gradientn(colors = rev(RColorBrewer::brewer.pal(9, "YlOrRd")), name = "Count") +
  labs(title = "Total CellChat interactions per D module",
       subtitle = sprintf("LR database filtered to each module's gene set | %d%% subsample | min %d cells/group",
                          round(SUBSAMPLE_FRAC * 100), MIN_CELLS),
       x = NULL, y = "Interaction count") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title  = element_text(face = "bold", hjust = 0.5),
        legend.position = "none")

ggsave(file.path(out_dir, "total_interactions_barplot.png"),
       p_bar, width = 12, height = 5, dpi = 200, bg = "white")
ggsave(file.path(out_dir, "total_interactions_barplot.pdf"),
       p_bar, width = 12, height = 5)
cat("  Saved: total_interactions_barplot.png\n")

# ── Section 6: Interaction heatmap (cell-type pair × D module) ────────────────
cat("\n── Section 6: Interaction heatmap ───────────────────────────────────────\n")
if (length(count_list) > 0) {
  # Build unified set of cell-type-pair labels
  all_types <- sort(unique(unlist(lapply(count_list, rownames))))
  all_pairs <- as.vector(outer(all_types, all_types, function(s, t) paste0(s, " → ", t)))

  # Build matrix: rows = D modules (in numeric order), cols = cell-type pairs
  mod_order <- intersect(mod_ids, names(count_list))
  mat <- matrix(0, nrow = length(mod_order), ncol = length(all_pairs),
                dimnames = list(mod_order, all_pairs))

  for (mid in mod_order) {
    cnt <- count_list[[mid]]
    for (s in rownames(cnt)) {
      for (t in colnames(cnt)) {
        pair_label <- paste0(s, " → ", t)
        if (pair_label %in% colnames(mat))
          mat[mid, pair_label] <- cnt[s, t]
      }
    }
  }

  # Remove all-zero columns
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  cat(sprintf("  Heatmap: %d modules × %d cell-type pairs\n", nrow(mat), ncol(mat)))

  col_fun <- colorRamp2(c(0, max(mat) / 2, max(mat)),
                        c("white", "#FEA500", "#B2182B"))

  ht <- Heatmap(mat,
                name           = "Interactions",
                col            = col_fun,
                cluster_rows   = TRUE,
                cluster_columns = TRUE,
                row_names_side = "left",
                column_names_rot = 45,
                column_names_gp  = gpar(fontsize = 9),
                row_names_gp     = gpar(fontsize = 10),
                column_title   = "Cell-type pairs (source → target)",
                row_title      = "D module",
                column_title_gp = gpar(fontsize = 12, fontface = "bold"),
                row_title_gp    = gpar(fontsize = 12, fontface = "bold"),
                heatmap_legend_param = list(title = "Interaction\ncount"))

  png(file.path(out_dir, "interaction_heatmap.png"),
      width = max(14, ncol(mat) * 0.6), height = max(8, nrow(mat) * 0.4),
      units = "in", res = 180, bg = "white")
  draw(ht)
  dev.off()

  pdf(file.path(out_dir, "interaction_heatmap.pdf"),
      width = max(14, ncol(mat) * 0.6), height = max(8, nrow(mat) * 0.4))
  draw(ht)
  dev.off()
  cat("  Saved: interaction_heatmap.png/.pdf\n")

  # Save count matrix as CSV
  write.csv(mat,
            file.path(crc_base, "results/tables/cellchat_d_module_interaction_counts.csv"))
  cat("  Saved: cellchat_d_module_interaction_counts.csv\n")
}

# ── Section 7: Circle plot panel (PNG montage) ────────────────────────────────
cat("\n── Section 7: Circle plot panel ─────────────────────────────────────────\n")
circle_files <- file.path(out_dir, sprintf("circle_%s_count.pdf", names(count_list)))
circle_files <- circle_files[file.exists(circle_files)]
cat(sprintf("  %d circle PDFs found\n", length(circle_files)))

# Save summary table
summary_df <- do.call(rbind, lapply(names(count_list), function(m) {
  cnt <- count_list[[m]]
  data.frame(module = m,
             n_genes = length(gene_sets[[m]]),
             total_interactions = sum(cnt, na.rm = TRUE),
             n_cell_type_pairs  = sum(cnt > 0, na.rm = TRUE))
}))
summary_df <- summary_df[order(-summary_df$total_interactions), ]
write.csv(summary_df,
          file.path(crc_base, "results/tables/cellchat_d_module_summary.csv"),
          row.names = FALSE)
cat("  Saved: cellchat_d_module_summary.csv\n")
cat("\nAll done. Output: results/figures/cellchat_d_modules/\n")
print(summary_df)

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "01_cellchat_d_modules.sessionInfo.txt"))
})
