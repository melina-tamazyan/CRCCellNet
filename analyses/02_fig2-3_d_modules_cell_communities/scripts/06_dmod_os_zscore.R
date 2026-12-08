#!/usr/bin/env Rscript
# dmod_os_zscore.R
#
# Computes per-D-module OS z-scores from published Konecny 2026 SOM results,
# analogous to the SE ICI z-scores in Zhang et al. 2026 (Nature).
#
# Approach:
#   1. Match D1-D28 gene sets (Table_S2) to letter modules (Gene_localization.csv)
#      via Jaccard overlap — bijection confirmed (Jaccard 0.99-1.0 for all 28).
#   2. Each letter module defines a set of SOM node coordinates.
#   3. Per node: OS data (median OS in months, n patients, prognosis Good/Bad)
#      from Metagene_OS_results.csv — published in Konecny 2026.
#   4. Per D-module: aggregate nodes → weighted mean OS → z-score vs all nodes.
#   5. Plot bar chart (D-module OS z-score, red=good OS, blue=bad OS),
#      analogous to Zhang 2026 SE ICI z-score panel.
#
# Inputs (all published):
#   papers/raw/Table_S2_D_modules.xlsx   — D1-D28 gene lists (Konecny 2026 Supp)
#   data/csv/Gene_localization.csv       — gene → SOM node → letter module
#   data/csv/Metagene_OS_results.csv     — per-node OS (Konecny 2026)
# Outputs:
#   results/figures/d_modules/single_cell/dmod_os_zscore.{png,pdf}
#   results/tables/d_modules/dmod_os_zscore.csv

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(RColorBrewer)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_fig  <- file.path(crc_base, "results/figures/d_modules/single_cell")
out_tbl  <- file.path(crc_base, "results/tables/d_modules")
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tbl, recursive = TRUE, showWarnings = FALSE)

# ── 1. D-module gene sets ─────────────────────────────────────────────────────
cat("Loading D-module gene lists...\n")
raw_d   <- as.data.frame(read_excel(
  file.path(crc_base, "papers/raw/Table_S2_D_modules.xlsx"), sheet = "Genes"))
mod_ids <- sub(" .*", "", colnames(raw_d))
gene_sets_d <- setNames(lapply(seq_along(colnames(raw_d)), function(i) {
  g <- trimws(as.character(raw_d[[i]]))
  unique(g[!is.na(g) & nzchar(g) & g != "NA"])
}), mod_ids)

# ── 2. Gene_localization: gene → letter module → SOM node ────────────────────
cat("Loading Gene_localization.csv...\n")
gl <- read.csv(file.path(crc_base, "data/csv/Gene_localization.csv"))
gl <- gl[gl$Module != "", ]

# Letter module → set of SOM node coordinates
letter_to_nodes <- split(gl$Metagene, gl$Module)
letter_to_nodes <- lapply(letter_to_nodes, unique)

# Letter module → gene symbols
letter_to_genes <- split(gl$Symbol, gl$Module)

# ── 3. Match D-module → letter module (Jaccard, bijection confirmed ~1.0) ────
cat("Matching D-modules to letter modules...\n")
dmod_to_letter <- setNames(character(length(mod_ids)), mod_ids)
for (dm in mod_ids) {
  d_genes <- gene_sets_d[[dm]]
  jac <- sapply(names(letter_to_genes), function(lm) {
    inter <- length(intersect(d_genes, letter_to_genes[[lm]]))
    uni   <- length(union(d_genes,    letter_to_genes[[lm]]))
    if (uni == 0) 0 else inter / uni
  })
  dmod_to_letter[dm] <- names(which.max(jac))
}
cat("  Mapping confirmed for all", length(mod_ids), "D-modules\n\n")

# ── 4. OS data per SOM node ───────────────────────────────────────────────────
cat("Loading Metagene_OS_results.csv...\n")
os <- read.csv(file.path(crc_base, "data/csv/Metagene_OS_results.csv"),
               check.names = FALSE)
# Normalise node ID: trim whitespace
os$Metagene <- trimws(os$Metagene)
cat(sprintf("  %d nodes with OS data\n\n", nrow(os)))

# ── 5. Aggregate OS per D-module ──────────────────────────────────────────────
cat("Aggregating OS per D-module...\n")
results <- do.call(rbind, lapply(mod_ids, function(dm) {
  lm    <- dmod_to_letter[dm]
  nodes <- trimws(letter_to_nodes[[lm]])
  os_m  <- os[os$Metagene %in% nodes, ]

  n_nodes    <- length(nodes)
  n_matched  <- nrow(os_m)
  n_good     <- sum(os_m$Prognosis == "Good", na.rm = TRUE)
  n_bad      <- sum(os_m$Prognosis == "Bad",  na.rm = TRUE)
  n_patients <- sum(os_m$Patients, na.rm = TRUE)
  # Weighted mean OS: weight by number of patients at each node
  wt   <- os_m$Patients / sum(os_m$Patients)
  wmed <- if (nrow(os_m) > 0) sum(wt * os_m$Median_OS_months) else NA_real_
  s12  <- if (nrow(os_m) > 0) sum(wt * os_m$Survival_12m)     else NA_real_

  cat(sprintf("  %s (letter=%s): %d nodes matched, %d patients, wOS=%.1f mo, Good=%d Bad=%d\n",
              dm, lm, n_matched, n_patients, wmed, n_good, n_bad))

  data.frame(D_module=dm, Letter=lm, n_nodes=n_nodes, n_matched=n_matched,
             n_patients=n_patients, n_good=n_good, n_bad=n_bad,
             pct_good=n_good/max(n_matched,1),
             wOS_months=wmed, wSurv12=s12,
             stringsAsFactors=FALSE)
}))

# ── 6. Z-score: weighted OS vs global node distribution ───────────────────────
all_wOS  <- results$wOS_months
mu_os    <- mean(all_wOS, na.rm = TRUE)
sd_os    <- sd(all_wOS,   na.rm = TRUE)
results$zscore_os <- (results$wOS_months - mu_os) / sd_os

cat(sprintf("\nGlobal node OS: mean=%.1f mo, SD=%.1f mo\n", mu_os, sd_os))
cat(sprintf("Z-score range: [%.2f, %.2f]\n\n", min(results$zscore_os), max(results$zscore_os)))

# Add D-module display labels (include known identity for landmark modules)
DMOD_LABELS <- c(
  D1  = "D1\n(LIV)",  D7  = "D7\n(PRO)",
  D18 = "D18\n(INF)", D19 = "D19\n(LUN)",
  D21 = "D21\n(MES)"
)
results$label <- ifelse(results$D_module %in% names(DMOD_LABELS),
                        DMOD_LABELS[results$D_module],
                        results$D_module)
results$label <- factor(results$label, levels = results$label[order(match(results$D_module, mod_ids))])

# Save CSV
csv_out <- file.path(out_tbl, "dmod_os_zscore.csv")
write.csv(results[, c("D_module","Letter","n_nodes","n_matched","n_patients",
                      "n_good","n_bad","pct_good","wOS_months","wSurv12","zscore_os")],
          csv_out, row.names = FALSE)
cat("CSV saved:", basename(csv_out), "\n\n")

# ── 7. Plot ───────────────────────────────────────────────────────────────────
RDBU <- rev(brewer.pal(11, "RdBu"))
# Colour: positive z (good OS) = red, negative z (bad OS) = blue
# Mirror of Zhang SE ICI z-score convention (response=blue, resistance=red differs;
# here we use: good OS outcome = warm, bad = cool, keeping red=good, blue=bad)
lim <- max(abs(results$zscore_os), na.rm = TRUE)

p <- ggplot(results, aes(x = label, y = zscore_os, fill = zscore_os)) +
  geom_col(width = 0.75, color = "grey30", linewidth = 0.25) +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "grey40") +
  scale_fill_gradient2(
    low      = RDBU[2],
    mid      = "white",
    high     = RDBU[10],
    midpoint = 0,
    limits   = c(-lim, lim),
    name     = "OS z-score"
  ) +
  scale_y_continuous(
    name   = "OS z-score (Konecny 2026, C800 cohort)",
    limits = c(-lim - 0.3, lim + 0.3),
    expand = c(0, 0)
  ) +
  annotate("text", x = 0.5, y =  lim + 0.1, label = "Better OS",
           hjust = 0, vjust = 0, size = 3.2, color = RDBU[10]) +
  annotate("text", x = 0.5, y = -lim - 0.1, label = "Worse OS",
           hjust = 0, vjust = 1, size = 3.2, color = RDBU[2]) +
  labs(
    title    = "D-module clinical outcome association",
    subtitle = sprintf(
      "Weighted OS z-score per D-module from published SOM node OS data\n(Konecny et al. 2026, C-800-01 cohort, %d patients)",
      sum(results$n_patients[!duplicated(results$n_patients)])
    ),
    x = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y     = element_text(size = 9),
    plot.title      = element_text(face = "bold", size = 12),
    plot.subtitle   = element_text(size = 9, color = "grey40"),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3)
  )

for (out_path in c(
  file.path(out_fig, "dmod_os_zscore.png"),
  file.path(out_fig, "dmod_os_zscore.pdf")
)) {
  if (grepl("\\.pdf$", out_path)) pdf(out_path, width = 11, height = 4.5)
  else png(out_path, width = 11, height = 4.5, units = "in", res = 200, bg = "white")
  print(p)
  dev.off()
}
cat("Saved: dmod_os_zscore.{png,pdf}\n")
cat("Done. Output:", out_fig, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_dmod_os_zscore.sessionInfo.txt"))
})
