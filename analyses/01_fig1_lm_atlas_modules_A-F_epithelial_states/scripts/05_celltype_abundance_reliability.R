#!/usr/bin/env Rscript
# celltype_abundance_reliability.R
# Is the LM-vs-pCRC cell-type abundance reading reliable?
# Hypothesis under test: B & mast enriched in pCRC; fibroblasts & T/NK enriched in LM.
#
# Design facts (from orig.ident): CCL/LCL = CD45+ fraction (B, mast, myeloid, T/NK only);
# CCT/LCT = tumour-enriched fraction (epithelial, fibroblast, endothelial only).
# => abundance is only interpretable WITHIN a fraction, and the unit of replication is the patient.
#
# Per cell type, within its fraction:
#   naive      pooled binomial (Fisher) test on cell counts       (pseudoreplicated)
#   quasi      quasibinomial GLM on patient counts, all patients   (dispersion-aware)
#   paired     quasibinomial with patient fixed effect, patients present in both sites
#   wilcox     exact Wilcoxon on patient proportions (unpaired) / signed-rank (paired)
#   perm       exact permutation test on mean difference of logit proportions
#   boot       patient-level (cluster) bootstrap 95% CI of the proportion difference
#   loo        leave-one-patient-out: does direction/size persist?
#   disp       Pearson dispersion (X2/df) of counts across patients within site
# Outputs: results/tables/celltype_ratios/abundance_reliability.csv, loo.csv, per_patient.csv
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr) })

ROOT <- Sys.getenv("CRC_ROOT", ".")
out  <- file.path(ROOT, "results/tables/celltype_ratios"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

md <- readRDS(file.path(ROOT, "data/rds/wang_subtypes_umap.rds"))@meta.data
md$fraction <- ifelse(substr(md$orig.ident, 3, 3) == "L", "CD45+", "Tumor-enriched")
md$site     <- ifelse(md$subset == "Liver Metastases", "LM", "pCRC")
md$patient  <- md$sample

md$site <- factor(md$site, levels = c("pCRC", "LM"))
cnt <- md %>% count(fraction, site, patient, celltype, name = "k") %>%
  complete(nesting(fraction, site, patient), celltype, fill = list(k = 0)) %>%
  group_by(fraction, site, patient) %>% mutate(n = sum(k), p = k / n) %>% ungroup()
# keep only cell types that belong to that fraction (>=1 cell overall)
present <- cnt %>% group_by(fraction, celltype) %>% filter(sum(k) > 0) %>% ungroup()
write.csv(present, file.path(out, "abundance_per_patient.csv"), row.names = FALSE)

logit <- function(p, n) { p <- (p * n + 0.5) / (n + 1); log(p / (1 - p)) }   # empirical-logit, handles 0
perm_p <- function(x, g) {  # exact permutation on mean logit difference
  lab <- which(g == "LM"); idx <- combn(length(x), length(lab))
  obs <- mean(x[g == "LM"]) - mean(x[g == "pCRC"])
  d <- apply(idx, 2, function(i) mean(x[i]) - mean(x[-i]))
  mean(abs(d) >= abs(obs) - 1e-12)
}
diff_boot <- function(d, B = 2000) {
  pa <- split(d, d$site)
  rep <- replicate(B, {
    s <- lapply(pa, function(z) z[sample(nrow(z), replace = TRUE), ])
    sum(s$LM$k) / sum(s$LM$n) - sum(s$pCRC$k) / sum(s$pCRC$n)
  })
  quantile(rep, c(.025, .975))
}

res <- list(); loo <- list()
for (fr in unique(present$fraction)) for (ct in unique(present$celltype[present$fraction == fr])) {
  d <- present %>% filter(fraction == fr, celltype == ct)
  dLM <- d %>% filter(site == "LM"); dP <- d %>% filter(site == "pCRC")
  pooled <- c(LM = sum(dLM$k) / sum(dLM$n), pCRC = sum(dP$k) / sum(dP$n))
  naive  <- fisher.test(matrix(c(sum(dLM$k), sum(dLM$n - dLM$k), sum(dP$k), sum(dP$n - dP$k)), 2))$p.value
  qb  <- glm(cbind(k, n - k) ~ site, family = quasibinomial, data = d)
  p_q <- coef(summary(qb))["siteLM", "Pr(>|t|)"]
  both <- intersect(dLM$patient, dP$patient)
  dp <- d %>% filter(patient %in% both)
  p_pair <- tryCatch(coef(summary(glm(cbind(k, n - k) ~ patient + site, family = quasibinomial, data = dp)))["siteLM", "Pr(>|t|)"],
                     error = function(e) NA)
  w_un <- wilcox.test(dLM$p, dP$p, exact = FALSE)$p.value
  wide <- dp %>% select(patient, site, p) %>% pivot_wider(names_from = site, values_from = p)
  w_pair <- tryCatch(wilcox.test(wide$LM, wide$pCRC, paired = TRUE, exact = TRUE)$p.value, error = function(e) NA)
  lg <- logit(d$p, d$n)
  pp <- perm_p(lg, d$site)
  ci <- diff_boot(d)
  # dispersion within site: Pearson X2/df of counts vs a common binomial rate
  disp <- sapply(list(LM = dLM, pCRC = dP), function(z) { r <- sum(z$k) / sum(z$n)
    sum((z$k - z$n * r)^2 / (z$n * r * (1 - r))) / (nrow(z) - 1) })
  # leave-one-patient-out on the pooled-by-patient difference
  for (pt in unique(d$patient)) {
    z <- d %>% filter(patient != pt)
    zz <- z %>% group_by(site) %>% summarise(pr = sum(k) / sum(n), .groups = "drop")
    loo[[length(loo) + 1]] <- data.frame(fraction = fr, celltype = ct, left_out = pt,
      diff = zz$pr[zz$site == "LM"] - zz$pr[zz$site == "pCRC"])
  }
  full_diff <- unname(pooled["LM"] - pooled["pCRC"])
  lo <- do.call(rbind, loo); lo <- lo[lo$fraction == fr & lo$celltype == ct, ]
  res[[length(res) + 1]] <- data.frame(
    fraction = fr, celltype = ct, n_LM = nrow(dLM), n_pCRC = nrow(dP), n_paired = length(both),
    prop_LM = pooled["LM"], prop_pCRC = pooled["pCRC"], diff_LM_minus_pCRC = full_diff,
    boot_lo = ci[1], boot_hi = ci[2],
    p_naive_pooled = naive, p_quasibinom = p_q, p_paired_quasibinom = p_pair,
    p_wilcox_unpaired = w_un, p_wilcox_paired = w_pair, p_perm_logit = pp,
    dispersion_LM = disp["LM"], dispersion_pCRC = disp["pCRC"],
    loo_same_sign = mean(sign(lo$diff) == sign(full_diff)),
    row.names = NULL)
}
R <- bind_rows(res)
for (cl in c("p_naive_pooled", "p_quasibinom", "p_paired_quasibinom", "p_wilcox_unpaired", "p_wilcox_paired", "p_perm_logit"))
  R[[sub("^p_", "q_", cl)]] <- ave(R[[cl]], R$fraction, FUN = function(x) p.adjust(x, "BH"))
R$ci_excludes_0 <- R$boot_lo > 0 | R$boot_hi < 0
write.csv(R, file.path(out, "abundance_reliability.csv"), row.names = FALSE)
write.csv(do.call(rbind, loo), file.path(out, "abundance_reliability_loo.csv"), row.names = FALSE)

options(width = 200, digits = 3)
print(R %>% select(fraction, celltype, n_LM, n_pCRC, n_paired, prop_LM, prop_pCRC, boot_lo, boot_hi,
                   p_naive_pooled, p_quasibinom, p_paired_quasibinom, p_wilcox_unpaired, p_wilcox_paired,
                   p_perm_logit, dispersion_LM, dispersion_pCRC, loo_same_sign))

# ---- Session info (added for reproducibility) ----
local({
  si_dir <- file.path(Sys.getenv("CRC_ROOT", "."), "results", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(si_dir, "05_celltype_abundance_reliability.sessionInfo.txt"))
})
