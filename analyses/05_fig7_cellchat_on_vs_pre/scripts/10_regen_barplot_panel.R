suppressPackageStartupMessages({library(CellChat); library(ggplot2)})
crc_base <- Sys.getenv("CRC_ROOT", ".")
rds_dir  <- file.path(crc_base, "data", "rds")
out_dir  <- file.path(crc_base, "results", "figures", "cell_communication", "cellchat_deg_on_pre")
cellchat.pre <- readRDS(file.path(rds_dir, "cellchat_deg_pre.rds"))
cellchat.on  <- readRDS(file.path(rds_dir, "cellchat_deg_on.rds"))
total_pre <- sum(cellchat.pre@net[["count"]], na.rm = TRUE)
total_on  <- sum(cellchat.on@net[["count"]],  na.rm = TRUE)
bar_df <- data.frame(
  Condition    = factor(c("Pre-treatment", "On-treatment"),
                        levels = c("Pre-treatment", "On-treatment")),
  Interactions = c(total_pre, total_on)
)
p_bar <- ggplot(bar_df, aes(x = Condition, y = Interactions, fill = Condition)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = Interactions), vjust = -0.4, size = 4.5, fontface = "bold") +
  scale_fill_manual(values = c("Pre-treatment" = "#2166AC", "On-treatment" = "#B2182B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Total interactions", y = "Count", x = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
ggsave(file.path(out_dir, "barplot_panel.png"), p_bar, width = 4, height = 4.5, dpi = 180, bg = "white")
cat("Done. Pre:", total_pre, "| On:", total_on, "\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "10_regen_barplot_panel.sessionInfo.txt"))
})
