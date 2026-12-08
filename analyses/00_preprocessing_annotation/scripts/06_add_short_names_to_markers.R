source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R"))

f  <- file.path(Sys.getenv("CRC_ROOT", "."), "results/tables/subtype_final_markers.csv")
df <- read.csv(f, stringsAsFactors = FALSE)
cat("Read:", nrow(df), "rows\n")

# Add short name column
df$subtype_short <- unname(SUBTYPE_RENAME[df$cluster])
unmapped <- is.na(df$subtype_short)
if (any(unmapped))
  cat("Unmapped clusters:", paste(unique(df$cluster[unmapped]), collapse = ", "), "\n")

# Filter: keep only p_val_adj < 0.05
df <- df[!is.na(df$p_val_adj) & df$p_val_adj < 0.05, ]
cat("After p_val_adj < 0.05 filter:", nrow(df), "rows\n")

# Place subtype_short right after cluster
cl_idx <- which(colnames(df) == "cluster")
rest   <- setdiff(colnames(df), c(colnames(df)[seq_len(cl_idx)], "subtype_short"))
df     <- df[, c(colnames(df)[seq_len(cl_idx)], "subtype_short", rest)]

write.csv(df, f, row.names = FALSE)
cat("Saved:", f, "\n")
cat("Final:", nrow(df), "rows |",
    sum(!is.na(df$subtype_short)), "mapped |",
    sum(is.na(df$subtype_short)), "unmapped\n")

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "06_add_short_names_to_markers.sessionInfo.txt"))
})
