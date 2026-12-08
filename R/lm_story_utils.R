# lm_story_utils.R — shared helpers for the LM-vs-primary-CRC story figures (scr/lm_story_fig*.R)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(cowplot); library(magick) })
ROOT <- Sys.getenv("CRC_ROOT", "."); setwd(ROOT)
source("scr/manuscript_figure_utils.R")                       # CELLTYPE_PALETTE
SITES <- c("CRC", "LM"); SITE_LABEL <- c(CRC = "Primary CRC", LM = "Liver metastases")
SITE_COL <- c(CRC = "#1B7DB8", LM = "#D95F02")
EPI_PAL <- c("Epi Stem-like KRT4+" = "#FDBF6F", "Epi Progenitor NETO2+" = "#5549A1", "Epi Metabolic IFI44L+" = "#A60644",
             "Epi Invasive IGF2+" = "#B2DF8A", "Epi Hepatocyte-like ALB+" = "#E78AC3")
FIG_DIR <- "results/figures/liver_mets_story"; for (s in SITES) dir.create(file.path(FIG_DIR, s), recursive = TRUE, showWarnings = FALSE)
TBL_DIR <- "results/tables/lm_story"; dir.create(TBL_DIR, recursive = TRUE, showWarnings = FALSE)
th <- function(b = 13) theme_classic(base_size = b) + theme(plot.title = element_text(face = "bold", size = b + 2), strip.background = element_blank(), strip.text = element_text(face = "bold"))
site_title <- function(site, txt) plot_annotation(title = paste0(SITE_LABEL[[site]], " — ", txt),
                                                  theme = theme(plot.title = element_text(face = "bold", size = 20, colour = SITE_COL[[site]])))
save_fig <- function(p, site, name, w, h) {
  f <- file.path(FIG_DIR, site, name)
  ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 180, bg = "white"); ggsave(paste0(f, ".pdf"), p, width = w, height = h, bg = "white")
  cat("saved", f, "\n") }
img_panel <- function(path, ttl = NULL) { p <- ggdraw() + draw_image(image_trim(image_read(path), fuzz = 8)); if (!is.null(ttl)) p <- p + labs(title = ttl) + theme(plot.title = element_text(face = "bold", size = 14)); p }
