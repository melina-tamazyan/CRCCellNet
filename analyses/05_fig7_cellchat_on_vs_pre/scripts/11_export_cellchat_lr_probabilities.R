#!/usr/bin/env Rscript
# export_cellchat_lr_probabilities.R
# Extract ligand-receptor communication tables (all columns) and pathway-level
# tables from On/Pre CellChat objects. Read-only on RDS inputs.
#
# Outputs -> results/tables/cellchat_lr_probabilities/
#   <set>_<cond>_LR.csv       subsetCommunication(): source,target,ligand,receptor,
#                             prob,pval,interaction_name,pathway_name,annotation...
#   <set>_<cond>_pathway.csv  subsetCommunication(slot.name="netP")
#   <set>_<cond>_prob_array.rds  raw @net$prob array (source x target x LR)
suppressPackageStartupMessages(library(CellChat))

out <- "results/tables/cellchat_lr_probabilities"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

objs <- list(
  celltype_deg     = c(pre = "data/rds/cellchat_deg_pre.rds",
                       on  = "data/rds/cellchat_deg_on.rds"),
  subtype_deg      = c(pre = "data/rds/cellchat_deg_pre_subtypes.rds",
                       on  = "data/rds/cellchat_deg_on_subtypes.rds")
)

for (set in names(objs)) for (cond in names(objs[[set]])) {
  tag <- paste0(set, "_", cond)
  cc  <- readRDS(objs[[set]][[cond]])
  lr  <- subsetCommunication(cc, thresh = 1)          # all pairs, no p-value cut
  lr_sig <- subsetCommunication(cc)                   # default thresh 0.05
  pw  <- subsetCommunication(cc, slot.name = "netP", thresh = 1)
  write.csv(lr,  file.path(out, paste0(tag, "_LR_all.csv")),         row.names = FALSE)
  write.csv(lr_sig, file.path(out, paste0(tag, "_LR_p0.05.csv")),    row.names = FALSE)
  write.csv(pw,  file.path(out, paste0(tag, "_pathway.csv")),        row.names = FALSE)
  saveRDS(cc@net$prob, file.path(out, paste0(tag, "_prob_array.rds")))
  message(tag, ": LR_all=", nrow(lr), " LR_p0.05=", nrow(lr_sig), " pathway=", nrow(pw))
  rm(cc); gc(verbose = FALSE)
}

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "11_export_cellchat_lr_probabilities.sessionInfo.txt"))
})
