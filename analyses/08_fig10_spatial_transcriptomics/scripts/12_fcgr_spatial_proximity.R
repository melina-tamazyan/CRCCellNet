#!/usr/bin/env Rscript
# fcgr_spatial_proximity.R
# Are FcgammaR-expressing spots close enough to IgG-rich spots to allow FcgR-IgG interaction?
#   FcgR score : mean SCT expression of FCGR1A, FCGR2A, FCGR3A (activating) and FCGR2B (inhibitory)
#   IgG score  : mean SCT expression of IGHG1-IGHG4
# "High" = top 10% of spots within a section (and the score must be > 0).
# Distances: Visium centre-to-centre spacing (median nearest-neighbour distance) is set to 100 um.
# Metrics per section (observed vs 2,000 permutations shuffling IgG-high labels over all tissue spots):
#   same-spot overlap, % FcgR-high spots with an IgG-high spot within 100 / 250 um, median NN distance,
#   Spearman FcgR vs IgG score across spots.
# NOTE: CellChatDB has no FcgR-IgG pairs (checked), so the spatial CellChat objects cannot test this.
# Outputs: results/tables/fcgr_spatial_proximity.csv
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })
ROOT <- Sys.getenv("CRC_ROOT", "."); setwd(ROOT); set.seed(1)
SAMPLES <- c("C1", "C2", "C3", "C4", "L1", "L2")
ACT <- c("FCGR1A", "FCGR2A", "FCGR3A"); INH <- "FCGR2B"; IGG <- paste0("IGHG", 1:4); TOP <- 0.10; NPERM <- 2000
sp <- readRDS("data/rds/wang_spatial_tme_subtypes.rds")
res <- list(); spots <- list()
for (s in SAMPLES) {
  o <- sp[[s]]; if ("SCT" %in% Assays(o)) DefaultAssay(o) <- "SCT"
  X <- GetAssayData(o, layer = "data")
  fg <- intersect(c(ACT, INH), rownames(X)); ig <- intersect(IGG, rownames(X))
  fscore <- Matrix::colMeans(X[fg, , drop = FALSE]); iscore <- Matrix::colMeans(X[ig, , drop = FALSE])
  xy <- as.matrix(GetTissueCoordinates(o)[, 1:2]); xy <- xy[colnames(X), , drop = FALSE]; stopifnot(!anyNA(xy))
  D <- as.matrix(dist(xy)); diag(D) <- Inf
  D <- D / median(apply(D, 1, min)) * 100               # micrometres, 100 um spot pitch
  fh <- fscore >= quantile(fscore, 1 - TOP) & fscore > 0
  ih <- iscore >= quantile(iscore, 1 - TOP) & iscore > 0
  stat <- function(ihl) {
    Dh <- D[fh, ihl, drop = FALSE]; nn <- apply(Dh, 1, min)
    c(same = mean(ihl[fh]), within100 = mean(nn <= 100), within250 = mean(nn <= 250), median_nn = median(nn))
  }
  spots[[s]] <- data.frame(sample = s, x = xy[, 1], y = xy[, 2], FcgR_high = fh, IgG_high = ih)
  obs <- stat(ih)
  null <- replicate(NPERM, stat(seq_along(ih) %in% sample(length(ih), sum(ih))))
  pv <- function(i, upper = TRUE) (1 + sum(if (upper) null[i, ] >= obs[i] else null[i, ] <= obs[i])) / (NPERM + 1)
  res[[s]] <- data.frame(sample = s, spots = length(fscore), n_FcgR_high = sum(fh), n_IgG_high = sum(ih),
    FcgR_genes = paste(fg, collapse = ","), IgG_genes = paste(ig, collapse = ","),
    same_spot_obs = obs["same"], same_spot_null = mean(null["same", ]), p_same = pv(1),
    within100_obs = obs["within100"], within100_null = mean(null["within100", ]), p_within100 = pv(2),
    within250_obs = obs["within250"], within250_null = mean(null["within250", ]), p_within250 = pv(3),
    median_nn_um_obs = obs["median_nn"], median_nn_um_null = mean(null["median_nn", ]), p_nn = pv(4, FALSE),
    spearman_FcgR_IgG = cor(fscore, iscore, method = "spearman"), spacing_um = 100, row.names = NULL)
  cat(s, "done\n")
}
R <- bind_rows(res); write.csv(R, "results/tables/fcgr_spatial_proximity.csv", row.names = FALSE)
options(width = 220, digits = 3); print(R[, c("sample", "n_FcgR_high", "n_IgG_high", "same_spot_obs", "same_spot_null", "p_same", "within100_obs", "within100_null",
  "p_within100", "within250_obs", "within250_null", "p_within250", "median_nn_um_obs", "median_nn_um_null", "p_nn", "spearman_FcgR_IgG")])

# ---- figure -------------------------------------------------------------------
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(tidyr) })
S <- bind_rows(spots) |> mutate(sample = factor(sample, SAMPLES),
  cls = factor(case_when(FcgR_high & IgG_high ~ "Both", FcgR_high ~ "FcgR-high", IgG_high ~ "IgG-high", TRUE ~ "Other"),
               c("Other", "IgG-high", "FcgR-high", "Both")))
pA <- ggplot(S[order(S$cls), ], aes(x, -y, colour = cls)) + geom_point(size = 0.5) + facet_wrap(~sample, nrow = 1, scales = "free") +
  scale_colour_manual(values = c(Other = "grey85", `IgG-high` = "#2166AC", `FcgR-high` = "#E08214", Both = "#B2182B"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + theme_void(base_size = 13) +
  theme(strip.text = element_text(face = "bold", size = 14), legend.position = "bottom") + labs(title = "A  FcgR-high and IgG-high spots (top 10% each)")
L <- R |> select(sample, same_spot_obs, same_spot_null, within100_obs, within100_null, within250_obs, within250_null) |>
  pivot_longer(-sample, names_to = c("metric", "kind"), names_pattern = "(.*)_(obs|null)") |>
  mutate(metric = factor(metric, c("same_spot", "within100", "within250"), c("Same spot", "IgG-high spot within 100 um", "IgG-high spot within 250 um")),
         kind = factor(kind, c("obs", "null"), c("Observed", "Random placement")), sample = factor(sample, SAMPLES))
pB <- ggplot(L, aes(sample, value * 100, fill = kind)) + geom_col(position = position_dodge(0.8), width = 0.75) + facet_wrap(~metric, nrow = 1) +
  scale_fill_manual(values = c(Observed = "#B2182B", `Random placement` = "grey70"), name = NULL) +
  labs(title = "B  Share of FcgR-high spots with an IgG-high spot", x = NULL, y = "% of FcgR-high spots") + theme_classic(base_size = 13) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))
fig <- pA / pB + plot_layout(heights = c(1.1, 1))
ggsave("results/figures/spatial_transcriptomics/fcgr_igg_proximity.png", fig, width = 20, height = 11, dpi = 180, bg = "white")
ggsave("results/figures/spatial_transcriptomics/fcgr_igg_proximity.pdf", fig, width = 20, height = 11, bg = "white")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "12_fcgr_spatial_proximity.sessionInfo.txt"))
})
