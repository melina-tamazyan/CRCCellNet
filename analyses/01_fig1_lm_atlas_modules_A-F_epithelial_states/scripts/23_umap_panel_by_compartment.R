suppressPackageStartupMessages(library(magick))

ROOT   <- Sys.getenv("CRC_ROOT", ".")
outdir <- file.path(ROOT, "results/figures/dotplots_41subtypes")

W <- 600   # tile width (same as individual plots)

# ── Compartment groupings in ORDERED_DISPLAY order ───────────────────────────
COMPARTMENTS <- list(
  Epithelial  = c("Epi_1", "Epi_2", "Epi_3", "Epi_4", "Epi_5"),
  `T & NK`    = c("T_CD4", "Treg", "Tfh", "T_CD8_1", "T_CD8_2", "NK_1", "NK_2"),
  Myeloid     = c("Mac_1", "Mac_2", "Mac_3", "Mac_4", "Mono_1", "Mono_2",
                  "cDC2", "pDC", "mregDC", "Mye_Prolif"),
  Fibroblasts = c("mCAF_1", "mCAF_2", "ssCAF_1", "ssCAF_2", "iCAF_1",
                  "Fib_Prolif", "Pericyte_1", "SMC_vascular_1", "SMC_vascular_2"),
  Endothelial = c("Artery", "Vein", "Tip", "Endo_Prolif"),
  `B & Plasma` = c("B_mem", "B_naive", "B_Prolif", "Plasma"),
  Mast        = c("Mast", "Mast_Prolif")
)

# ── Load a tile ───────────────────────────────────────────────────────────────
load_tile <- function(disp) {
  slug <- gsub("[^A-Za-z0-9]+", "_", disp)
  f    <- file.path(outdir, paste0("umap_", slug, ".png"))
  if (!file.exists(f)) { warning("Missing: ", f); return(NULL) }
  image_scale(image_read(f), paste0(W, "x"))
}

# ── Load all tiles once, get tile height ─────────────────────────────────────
cat("Loading tiles...\n")
all_tiles <- setNames(
  lapply(unlist(COMPARTMENTS, use.names = FALSE), load_tile),
  unlist(COMPARTMENTS, use.names = FALSE)
)
H <- image_info(all_tiles[[1]])$height
cat(sprintf("  Tile size: %d x %d\n", W, H))

blank_tile <- image_blank(W, H, color = "white")

# ── Label tile width: same as one UMAP tile ──────────────────────────────────
LABEL_W <- W

make_label_tile <- function(label) {
  img <- image_blank(LABEL_W, H, color = "#F0F0F0")
  # Annotate with compartment name, vertically centred
  image_annotate(img, label,
                 gravity = "center",
                 size    = 56,
                 weight  = 700,
                 color   = "#1A1A1A")
}

# ── Max subtypes in any compartment (sets row width) ─────────────────────────
max_n <- max(lengths(COMPARTMENTS))   # 10 (Myeloid)
cat(sprintf("  Max subtypes per compartment: %d\n", max_n))

# ── Build one row per compartment ────────────────────────────────────────────
rows <- lapply(names(COMPARTMENTS), function(ct) {
  subtypes <- COMPARTMENTS[[ct]]
  tiles    <- lapply(subtypes, function(d) {
    t <- all_tiles[[d]]
    if (is.null(t)) blank_tile else t
  })

  # Pad to max_n with blanks
  n_pad <- max_n - length(tiles)
  if (n_pad > 0) tiles <- c(tiles, rep(list(blank_tile), n_pad))

  label_tile <- make_label_tile(ct)
  row_imgs   <- c(list(label_tile), tiles)

  img_strip <- image_append(do.call(c, row_imgs), stack = FALSE)

  # Thin horizontal separator line (2 px grey)
  sep <- image_blank(image_info(img_strip)$width, 2, color = "#CCCCCC")
  image_append(c(img_strip, sep), stack = TRUE)
})

# ── Stack all rows ────────────────────────────────────────────────────────────
panel <- image_append(do.call(c, rows), stack = TRUE)

out <- file.path(outdir, "umap_all_subtypes_41_by_compartment.png")
image_write(panel, out, format = "png")
cat("Saved:", out, "\n")
cat("Dimensions:", image_info(panel)$width, "x", image_info(panel)$height, "px\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "23_umap_panel_by_compartment.sessionInfo.txt"))
})
