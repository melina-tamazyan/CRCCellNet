#!/usr/bin/env Rscript
# cellchat_fcgr_igg_spatial.R
# Spatially constrained CellChat for a CUSTOM FcgR-IgG database (not in CellChatDB.human):
#   ligands IGHG1-4  ->  receptors FCGR1A, FCGR2A, FCGR2B, FCGR3A   (16 pairs, pathway "IgG-FcgR")
# Per Visium section (C1-C4, L1-L2). Groups = compartments from label transfer
# (predicted.id from 01_label_transfer_spatial_broad_sct.R; spots with a maximum score below 0.5 dropped).
# Spatial settings follow cellchat_wang_sp.R: truncatedMean(trim 0.1), distance.use, interaction.range 250 um,
# scale.distance 0.1, contact.range 100 um. Spot pitch is set to 100 um (median NN distance).
# Outputs:
#   data/rds/cellchat_fcgr_igg_spatial.rds                    list of 6 CellChat objects (new file)
#   results/tables/cellchat_fcgr_igg_spatial_LR.csv           all LR rows (thresh = 1): source, target, pair, prob, pval, section
#   results/figures/cellchat_fcgr_igg_spatial/*.png/pdf       sender x receiver probability per section
suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(dplyr); library(ggplot2); library(patchwork) })
ROOT <- Sys.getenv("CRC_ROOT", "."); setwd(ROOT); set.seed(42)
SAMPLES <- c("C1", "C2", "C3", "C4", "L1", "L2")
dir.create("results/figures/cellchat_fcgr_igg_spatial", recursive = TRUE, showWarnings = FALSE)

# ---- custom database ------------------------------------------------------------
db0 <- CellChatDB.human
tpl <- db0$interaction[db0$interaction$annotation == "Secreted Signaling", ][1, , drop = FALSE]
pairs <- expand.grid(L = paste0("IGHG", 1:4), R = c("FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A"), stringsAsFactors = FALSE)
newI <- tpl[rep(1, nrow(pairs)), , drop = FALSE]
for (cn in colnames(newI)) if (is.character(newI[[cn]])) newI[[cn]] <- ""
newI$interaction_name <- paste0(pairs$L, "_", pairs$R); rownames(newI) <- newI$interaction_name
newI$pathway_name <- "IgG-FcgR"; newI$ligand <- pairs$L; newI$receptor <- pairs$R
newI$evidence <- "Custom: IgG Fc binding to FcgR"; newI$annotation <- "Secreted Signaling"
newI$interaction_name_2 <- paste0(pairs$L, " - ", pairs$R)
newI$ligand.symbol <- pairs$L; newI$receptor.symbol <- pairs$R; newI$is_neurotransmitter <- FALSE
db <- list(interaction = newI, complex = db0$complex, cofactor = db0$cofactor, geneInfo = db0$geneInfo)

# ---- spatial data + compartment groups --------------------------------------------
sp  <- readRDS("data/rds/wang_spatial_tme_subtypes.rds")
run_cc <- function(X, xy, grp, sf) {
  meta <- data.frame(labels = factor(grp), samples = "s1", row.names = colnames(X))
  cc <- createCellChat(object = X, meta = meta, group.by = "labels", datatype = "spatial", coordinates = xy, spatial.factors = sf)
  cc@DB <- db
  cc <- subsetData(cc); cc <- identifyOverExpressedGenes(cc); cc <- identifyOverExpressedInteractions(cc, variable.both = FALSE)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, distance.use = TRUE, interaction.range = 250,
                          scale.distance = 0.1, contact.dependent = TRUE, contact.range = 100, nboot = 200)
  filterCommunication(cc, min.cells = 10)     # pathway-level step skipped: computeCommunProbPathway fails with a single pathway
}
FC <- c("FCGR1A", "FCGR2A", "FCGR3A", "FCGR2B"); IG <- paste0("IGHG", 1:4)
ccl <- list(A = list(), B = list()); lr_all <- list()
for (s in SAMPLES) {
  o <- sp[[s]]; if ("SCT" %in% Assays(o)) DefaultAssay(o) <- "SCT"
  X0 <- GetAssayData(o, layer = "data"); xy0 <- as.matrix(GetTissueCoordinates(o)[, 1:2]); xy0 <- xy0[colnames(X0), , drop = FALSE]
  nn <- median(apply(as.matrix(dist(xy0)), 1, function(v) min(v[v > 0]))); sf <- data.frame(ratio = 100 / nn, tol = 32.5)
  # A: compartments from label transfer
  gA <- ifelse(o$prediction.score.max >= 0.5, as.character(o$predicted.id), NA); kA <- !is.na(gA)
  # B: expression-defined spot classes (top 10% FcgR / IgG score)
  fs <- Matrix::colMeans(X0[intersect(FC, rownames(X0)), , drop = FALSE]); is_ <- Matrix::colMeans(X0[intersect(IG, rownames(X0)), , drop = FALSE])
  fh <- fs >= quantile(fs, 0.9) & fs > 0; ih <- is_ >= quantile(is_, 0.9) & is_ > 0
  gB <- ifelse(fh & ih, "FcgR+IgG high", ifelse(fh, "FcgR high", ifelse(ih, "IgG high", "Other")))
  for (tag in c("A", "B")) {
    k <- if (tag == "A") kA else rep(TRUE, ncol(X0)); g <- if (tag == "A") gA else gB
    cc <- tryCatch(run_cc(X0[, k], xy0[k, ], g[k], sf), error = function(e) { cat(s, tag, "FAILED:", conditionMessage(e), "
"); NULL })
    if (is.null(cc)) next
    ccl[[tag]][[s]] <- cc
    lr <- subsetCommunication(cc, thresh = 1); if (nrow(lr)) lr_all[[paste(s, tag)]] <- cbind(grouping = tag, section = s, lr)
    cat(s, tag, ": groups =", paste(levels(cc@idents), collapse = ", "), "| LR rows =", nrow(lr), "| p<0.05 =", sum(lr$pval < 0.05), "
")
  }
}
saveRDS(ccl, "data/rds/cellchat_fcgr_igg_spatial.rds")
LR <- bind_rows(lr_all); write.csv(LR, "results/tables/cellchat_fcgr_igg_spatial_LR.csv", row.names = FALSE)

# ---- figure: summed IgG-FcgR probability, sender x receiver, per section --------------------
P <- LR |> group_by(grouping, section, source, target) |> summarise(prob = sum(prob), p_min = min(pval), .groups = "drop") |>
  mutate(sig = p_min < 0.05, section = factor(section, SAMPLES))
for (tag in c("A", "B")) {
  Q <- P[P$grouping == tag, ]; if (!nrow(Q)) next
  pf <- ggplot(Q, aes(target, source, fill = prob)) + geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(sig, "*", "")), size = 7, vjust = 0.75) + facet_wrap(~section, nrow = 2) +
    scale_fill_gradient(low = "#FEE0D2", high = "#B2182B", name = "Summed
probability") +
    labs(title = paste0("Spatial CellChat IgG (IGHG1-4) to FcgR - grouping ", tag, ifelse(tag == "A", " (compartments, label transfer)", " (expression-defined spot classes)")),
         x = "Receiver", y = "Sender", caption = "* p < 0.05 for at least one IgG-FcgR pair (200 permutations)") +
    theme_minimal(base_size = 13) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  ggsave(sprintf("results/figures/cellchat_fcgr_igg_spatial/igg_fcgr_sender_receiver_%s.png", tag), pf, width = 16, height = 9, dpi = 180, bg = "white")
}
options(width = 200, digits = 3)
print(LR |> filter(pval < 0.05) |> group_by(grouping, section, source, target) |> summarise(n_pairs = n(), prob = sum(prob), .groups = "drop") |> arrange(grouping, section, desc(prob)), n = 80)

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "13_cellchat_fcgr_igg_spatial.sessionInfo.txt"))
})
