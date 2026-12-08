#!/usr/bin/env Rscript
# cellchat_deg_infoflow.R
# Information flow barplot for On-vs-Pre DEG-filtered CellChat analysis.
# Computes total communication probability per signaling pathway from the
# merged CellChat netP$prob arrays; produces ranked horizontal barplots.

suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
  library(dplyr)
})

crc_base <- Sys.getenv("CRC_ROOT", ".")
out_dir  <- file.path(crc_base, "results", "figures", "cellchat_deg_infoflow")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

COL_PRE <- "#4393C3"   # blue  = Pre-treatment
COL_ON  <- "#D6604D"   # red   = On-treatment

# ── Helper: extract information flow from merged CellChat object ──────────────
# cc@netP is a named list: list("Pre-treatment" = list(pathways, prob), ...)
# prob is a 3D array [sender x receiver x pathway]; info flow = sum per pathway.
extract_infoflow <- function(cc) {
  conds <- names(cc@netP)
  rows  <- lapply(conds, function(cond) {
    prob <- cc@netP[[cond]][["prob"]]      # [n x n x k]
    paths <- dimnames(prob)[[3]]
    flow  <- vapply(paths, function(p) sum(prob[, , p]), numeric(1))
    data.frame(pathway   = paths,
               flow      = flow,
               condition = cond,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# ── Helper: stacked proportional barplot (Pre + On = 1 per pathway) ───────────
make_infoflow_plot <- function(df, title) {
  # All pathways across both conditions (zero-fill missing)
  all_paths <- unique(df$pathway)
  all_conds <- c("Pre-treatment", "On-treatment")
  full <- expand.grid(pathway = all_paths, condition = all_conds,
                      stringsAsFactors = FALSE)
  df <- merge(full, df, by = c("pathway", "condition"), all.x = TRUE)
  df$flow[is.na(df$flow)] <- 0

  # Normalise per pathway so stacked bar = 1
  df <- df %>%
    group_by(pathway) %>%
    mutate(prop = flow / sum(flow)) %>%
    ungroup()

  # Sort: Pre-dominant pathways at top (descending Pre proportion)
  pre_prop <- df %>%
    filter(condition == "Pre-treatment") %>%
    arrange(desc(prop)) %>%
    pull(pathway)
  df$pathway  <- factor(df$pathway,  levels = pre_prop)
  df$condition <- factor(df$condition, levels = c("On-treatment", "Pre-treatment"))

  n_paths <- length(all_paths)
  h       <- max(4, 0.28 * n_paths + 1.5)

  ggplot(df, aes(x = prop, y = pathway, fill = condition)) +
    geom_col(position = "stack", width = 0.7, color = NA, alpha = 0.92) +
    geom_vline(xintercept = 0.5, linetype = "dashed",
               color = "grey50", linewidth = 0.4) +
    scale_fill_manual(values = c("Pre-treatment" = COL_PRE,
                                 "On-treatment"  = COL_ON),
                      name = NULL,
                      guide = guide_legend(reverse = TRUE)) +
    scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1),
                       labels = c("0", "0.25", "0.50", "0.75", "1.00"),
                       expand = expansion(mult = c(0, 0.01))) +
    labs(title    = title,
         subtitle = "Proportion of information flow per pathway  |  dashed line = 0.5",
         x = "Relative information flow",
         y = NULL) +
    theme_classic(base_size = 12) +
    theme(
      plot.title      = element_text(face = "bold", size = 13),
      plot.subtitle   = element_text(size = 9, color = "grey45"),
      axis.text.y     = element_text(size = 10),
      axis.text.x     = element_text(size = 10),
      axis.title.x    = element_text(size = 11),
      legend.position = "top",
      legend.text     = element_text(size = 11),
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3)
    )
}

# ── Cell-type level ───────────────────────────────────────────────────────────
cat("Loading cell-type merged CellChat...\n")
cc_ct  <- readRDS(file.path(crc_base, "data", "rds", "cellchat_deg_on_pre_merged.rds"))
df_ct  <- extract_infoflow(cc_ct)
cat(sprintf("  Pathways: Pre=%d  On=%d  Union=%d\n",
            sum(df_ct$condition == "Pre-treatment"),
            sum(df_ct$condition == "On-treatment"),
            length(unique(df_ct$pathway))))

p_ct   <- make_infoflow_plot(df_ct, "Information flow — Cell types (On vs Pre DEG-filtered)")
n_ct   <- length(unique(df_ct$pathway))
h_ct   <- max(4, 0.35 * n_ct + 1.5)

ggsave(file.path(out_dir, "infoflow_celltype.png"),
       p_ct, width = 7, height = h_ct, dpi = 180, bg = "white")
ggsave(file.path(out_dir, "infoflow_celltype.pdf"),
       p_ct, width = 7, height = h_ct, bg = "white")
cat(sprintf("  Saved: infoflow_celltype.png\n"))

# ── Subtype level ─────────────────────────────────────────────────────────────
cat("Loading subtype merged CellChat...\n")
cc_sub <- readRDS(file.path(crc_base, "data", "rds", "cellchat_deg_on_pre_subtypes_merged.rds"))
df_sub <- extract_infoflow(cc_sub)
cat(sprintf("  Pathways: Pre=%d  On=%d  Union=%d\n",
            sum(df_sub$condition == "Pre-treatment"),
            sum(df_sub$condition == "On-treatment"),
            length(unique(df_sub$pathway))))

p_sub  <- make_infoflow_plot(df_sub, "Information flow — Subtypes (On vs Pre DEG-filtered)")
n_sub  <- length(unique(df_sub$pathway))
h_sub  <- max(4, 0.30 * n_sub + 1.5)

ggsave(file.path(out_dir, "infoflow_subtypes.png"),
       p_sub, width = 7, height = h_sub, dpi = 180, bg = "white")
ggsave(file.path(out_dir, "infoflow_subtypes.pdf"),
       p_sub, width = 7, height = h_sub, bg = "white")
cat(sprintf("  Saved: infoflow_subtypes.png\n"))

cat("\nDone. Figures in:\n ", out_dir, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_cellchat_deg_infoflow.sessionInfo.txt"))
})
