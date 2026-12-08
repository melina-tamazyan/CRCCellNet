# Shared palette, scores, and plotting helpers for manuscript figures.

MANUSCRIPT_PALETTE <- c(
  "DC cDC1 CLEC9A+" = "#1f77b4", "DC cDC2 CD1C+" = "#aec7e8", "DC mregDC LAMP3+" = "#ff7f0e",
  "DC pDC TCF4+" = "#ffbb78", "Mac C1QC+" = "#2ca02c", "Mac ISG15+" = "#98df8a",
  "Mac MARCO+" = "#d62728", "Mac SPP1+" = "#ff9896", "Mast CPA3+" = "#9467bd",
  "Mono CD14+" = "#c5b0d5", "Mono CD16+" = "#8c564b", "Osteoclast CTSK+" = "#c49c94",
  # legacy grey proliferating names (kept for backward compat)
  "Proliferating_Fibroblasts" = "#FF6B35", "Proliferating_B cells" = "#005B96",
  "Proliferating_Endothelial" = "#6A0572",
  # current proliferating subtypes — bold distinct colours, clearly not grey
  "Fibroblasts_Proliferating"   = "#FF6B35",   # burnt orange
  "Myeloid_Proliferating"       = "#00843D",   # forest green
  "B_Proliferating"             = "#005B96",   # navy blue
  "Endothelial_Proliferating"   = "#9B1B8A",   # vivid purple
  "Mast_Proliferating"          = "#C62828",   # deep red
  "T_NK_Proliferating"          = "#E65100",   # amber-orange
  "Epi_Proliferating"           = "#1A237E",   # indigo
  "B germinal RGS13+" = "#7f7f7f",
  "B mem BANK1+" = "#bcbd22", "B naive AFF3+" = "#dbdb8d", "Plasma JCHAIN+" = "#17becf",
  "NK CD16+" = "#9edae5", "NK CD56+" = "#393b79", "T CD4+/CD40LG+" = "#FFD700",
  "T CD8+/GZMK+" = "#6b6ecf", "T CD8+/ISG15+" = "#9c9ede", "T CD8+/MT+" = "#637939",
  "Tex CD8+/PDCD1+" = "#8ca252", "Tfh NR3C1+" = "#b5cf6b", "Treg FOXP3+" = "#cedb9c",
  "apCAF CD74+" = "#bd9e39", "iCAF CXCL8+" = "#e7ba52", "iCAF ISG15+" = "#e7cb94",
  "mCAF COL4A1+" = "#843c39", "mCAF LRRC15+" = "#ad494a", "ssCAF CXCL14+" = "#d6616b",
  "ssCAF PI16+" = "#e7969c", "Pericyte CCL2+" = "#7b4173", "Pericyte CD248+" = "#a55194",
  "Pericyte ISG15+" = "#ce6dbd", "SMC vascular RERGL+" = "#de9ed6", "SMC vascular WFDC1+" = "#393b79",
  "SMC visceral DES+" = "#5254a3", "Artery GJA5+" = "#6b6ecf", "Capillary CA4+" = "#984ea3",
  "Lymphatic PROX1+" = "#2CA6A4", "Tip ESM1+" = "#4daf4a", "Vein ACKR1+" = "#377eb8",
  "Epi Stem-like KRT4+"      = "#FDBF6F", "Epi Progenitor NETO2+"    = "#5549A1",
  "Epi Metabolic IFI44L+"    = "#A60644", "Epi Invasive IGF2+"        = "#B2DF8A",
  "Epi Hepatocyte-like ALB+" = "#E78AC3",
  # legacy aliases kept for backward compatibility
  "Epi Stem-like DKK4+" = "#FDBF6F", "Epi Progenitor ECM1+" = "#5549A1",
  "Epi Metabolic ISG15+" = "#A60644", "Epi Invasive CXCL8+" = "#B2DF8A",
  "Epi Hepatocyte-like FGG+" = "#E78AC3"
)

CELLTYPE_PALETTE <- c(
  "Tumor / Epithelial" = "#FF94A1",
  "Fibroblasts" = "#3CB44B",
  "T & NK cells" = "#FFE099",
  "Endothelial" = "#0082C8",
  "Myeloid cells" = "#F58231",
  "Mast cells" = "#BA65D6",
  "B cells" = "#2D9696"
)

# Canonical subtype display order: Epi → T/NK → Myeloid → Fib → Pericyte/SMC → Artery/etc → B → Mast
ORDERED_DISPLAY <- c(
  "Epi_1", "Epi_2", "Epi_3", "Epi_4", "Epi_5",
  "T_CD4", "Treg", "Tfh", "T_CD8_1", "T_CD8_2", "T_CD8_3", "T_CD8_4",
  "NK_1", "NK_2", "T_NK_Prolif",
  "Mac_1", "Mac_2", "Mac_3", "Mac_4", "Mono_1", "Mono_2",
  "cDC1", "cDC2", "pDC", "mregDC", "Mye_Prolif", "Osteoclast",
  "mCAF_1", "mCAF_2", "ssCAF_1", "ssCAF_2", "iCAF_1", "iCAF_2", "apCAF", "Fib_Prolif",
  "Pericyte_1", "Pericyte_2", "Pericyte_3",
  "SMC_vascular_1", "SMC_vascular_2", "SMC_visceral",
  "Artery", "Capillary", "Vein", "Tip", "Lymphatic", "Endo_Prolif",
  "B_mem", "B_naive", "B_germinal", "B_Prolif", "Plasma",
  "Mast", "Mast_Prolif"
)

# Canonical cell-type order: matches ORDERED_DISPLAY grouping
CELLTYPE_ORDER <- c(
  "Tumor / Epithelial", "T & NK cells", "Myeloid cells",
  "Fibroblasts", "Endothelial", "B & plasma cells", "Mast cells"
)

SCORE_FEATURES <- c("ON_score", "PD_score", "LM_score", "LMM_score")
SCORE_LABELS <- c(
  "On-treatment signature",
  "Progressive disease signature",
  "Liver metastasis signature",
  "Linear mixed model signature"
)
names(SCORE_LABELS) <- SCORE_FEATURES

DCLUSTER_ORDER <- c(
  "D-Cluster A", "D-Cluster A1", "D-Cluster B", "D-Cluster B1", "D-Cluster C", "D-Cluster C1",
  "D-Cluster D", "D-Cluster D1", "D-Cluster E", "D-Cluster E1", "D-Cluster F", "D-Cluster F1",
  "D-Cluster G", "D-Cluster G1", "D-Cluster H", "D-Cluster H1", "D-Cluster I", "D-Cluster I1",
  "D-Cluster J", "D-Cluster J1", "D-Cluster K", "D-Cluster L", "D-Cluster M", "D-Cluster N",
  "D-Cluster O", "D-Cluster P", "D-Cluster Q", "D-Cluster R", "D-Cluster S", "D-Cluster T",
  "D-Cluster U", "D-Cluster V", "D-Cluster W", "D-Cluster X", "D-Cluster Y", "D-Cluster Z"
)

read_spot_genes <- function(csv_path) {
  d <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
  genes <- character(0)
  if ("Symbol" %in% colnames(d)) {
    genes <- c(genes, trimws(as.character(d$Symbol)))
  }
  if (ncol(d) >= 1) {
    genes <- c(genes, trimws(as.character(d[[1]])))
  }
  genes <- unique(genes[!is.na(genes) & genes != ""])
  genes
}

load_dcluster_spots <- function(spot_dir = NULL) {
  if (is.null(spot_dir)) {
    spot_dir <- path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "results/tables/spot_lists_extracted/Spot Lists"))
    zip_path <- path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "papers/Spot Lists (1).zip"))
    if (!dir.exists(spot_dir) && file.exists(zip_path)) {
      dest <- path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "results/tables/spot_lists_extracted"))
      dir.create(dest, recursive = TRUE, showWarnings = FALSE)
      utils::unzip(zip_path, exdir = dest)
    }
  }
  files <- list.files(spot_dir, pattern = "^D-Cluster.*\\.csv$", full.names = TRUE)
  if (!length(files)) {
    stop("No D-Cluster CSV files found in: ", spot_dir)
  }
  spot_lists <- lapply(files, read_spot_genes)
  names(spot_lists) <- gsub("\\.csv$", "", basename(files))
  spot_lists <- spot_lists[intersect(DCLUSTER_ORDER, names(spot_lists))]
  spot_lists <- spot_lists[lengths(spot_lists) > 0]
  spot_lists
}

load_signature_genes <- function() {
  scores_path <- path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "data/scores_c800_filterred.RData"))
  mixed_path <- path.expand(file.path(Sys.getenv("CRC_ROOT", "."), "results/tables/lmm_bt_resp_filtered_list.csv"))
  load(scores_path)
  lm_genes <- unique(na.omit(lm$hgnc_symbol))
  if (all(c("pval", "FC") %in% colnames(lm))) {
    lm_genes <- unique(na.omit(lm$hgnc_symbol[lm$pval < 0.05 & lm$FC > 0]))
  }
  bb_genes <- unique(na.omit(bb$hgnc_symbol))
  onpre_genes <- unique(na.omit(onpre$gene))
  mixed_df <- read.csv(mixed_path, stringsAsFactors = FALSE)
  gene_col <- if ("...1" %in% colnames(mixed_df)) "...1" else colnames(mixed_df)[2]
  mixed_genes <- unique(na.omit(as.character(mixed_df[[gene_col]])))
  list(LM = lm_genes, PD = bb_genes, ON = onpre_genes, Mixed = mixed_genes)
}

SUBTYPE_RENAME <- c(
  "Epi Stem-like KRT4+"      = "Epi_1",
  "Plasma JCHAIN+"           = "Plasma",
  "Epi Progenitor NETO2+"    = "Epi_2",
  "T CD4+/CD40LG+"           = "T_CD4",
  "mCAF COL4A1+"             = "mCAF_1",
  "Treg FOXP3+"              = "Treg",
  "Epi Metabolic IFI44L+"    = "Epi_3",
  "DC cDC2 CD1C+"            = "cDC2",
  "mCAF LRRC15+"             = "mCAF_2",
  "Mac C1QC+"                = "Mac_1",
  "ssCAF CXCL14+"            = "ssCAF_1",
  "T CD8+/GZMK+"             = "T_CD8_1",
  "Pericyte CD248+"           = "Pericyte_1",
  "Epi Invasive IGF2+"       = "Epi_4",
  "SMC vascular WFDC1+"      = "SMC_vascular_1",
  "Mono CD14+"               = "Mono_1",
  "Mac SPP1+"                = "Mac_2",
  "Tip ESM1+"                = "Tip",
  "Mast CPA3+"               = "Mast",
  "Tex CD8+/PDCD1+"          = "T_CD8_2",
  "ssCAF PI16+"              = "ssCAF_2",
  "Fibroblasts_Proliferating" = "Fib_Prolif",
  "Vein ACKR1+"              = "Vein",
  "Myeloid_Proliferating"    = "Mye_Prolif",
  "iCAF CXCL8+"              = "iCAF_1",
  "Endothelial_Proliferating" = "Endo_Prolif",
  "B mem BANK1+"             = "B_mem",
  "SMC vascular RERGL+"      = "SMC_vascular_2",
  "NK CD56+"                 = "NK_1",
  "Mac ISG15+"               = "Mac_3",
  "B_Proliferating"          = "B_Prolif",
  "Mac MARCO+"               = "Mac_4",
  "Tfh NR3C1+"               = "Tfh",
  "DC pDC TCF4+"             = "pDC",
  "Artery GJA5+"             = "Artery",
  "DC mregDC LAMP3+"         = "mregDC",
  "Mono CD16+"               = "Mono_2",
  "NK CD16+"                 = "NK_2",
  "B naive AFF3+"            = "B_naive",
  "Mast_Proliferating"       = "Mast_Prolif",
  "Epi Hepatocyte-like ALB+" = "Epi_5",
  "Capillary CA4+"           = "Capillary",
  "T CD8+/ISG15+"            = "T_CD8_3",
  "Pericyte CCL2+"           = "Pericyte_2",
  "DC cDC1 CLEC9A+"          = "cDC1",
  "SMC visceral DES+"        = "SMC_visceral",
  "T_NK_Proliferating"       = "T_NK_Prolif",
  "Osteoclast CTSK+"         = "Osteoclast",
  "B germinal RGS13+"        = "B_germinal",
  "Pericyte ISG15+"          = "Pericyte_3",
  "Lymphatic PROX1+"         = "Lymphatic",
  "iCAF ISG15+"              = "iCAF_2",
  "apCAF CD74+"              = "apCAF",
  "T CD8+/MT+"               = "T_CD8_4"
)

# MANUSCRIPT_PALETTE re-keyed by short display names (ORDERED_DISPLAY order)
MANUSCRIPT_PALETTE_RENAMED <- c(
  "Epi_1"          = "#FDBF6F", "Epi_2"          = "#5549A1",
  "Epi_3"          = "#A60644", "Epi_4"          = "#B2DF8A",
  "Epi_5"          = "#E78AC3",
  "T_CD4"          = "#FFD700", "Treg"           = "#cedb9c",
  "Tfh"            = "#b5cf6b", "T_CD8_1"        = "#6b6ecf",
  "T_CD8_2"        = "#8ca252", "T_CD8_3"        = "#9c9ede",
  "T_CD8_4"        = "#637939", "NK_1"           = "#393b79",
  "NK_2"           = "#9edae5", "T_NK_Prolif"    = "#E65100",
  "Mac_1"          = "#2ca02c", "Mac_2"          = "#ff9896",
  "Mac_3"          = "#98df8a", "Mac_4"          = "#d62728",
  "Mono_1"         = "#c5b0d5", "Mono_2"         = "#8c564b",
  "cDC1"           = "#1f77b4", "cDC2"           = "#aec7e8",
  "pDC"            = "#ffbb78", "mregDC"         = "#ff7f0e",
  "Mye_Prolif"     = "#00843D", "Osteoclast"     = "#c49c94",
  "mCAF_1"         = "#843c39", "mCAF_2"         = "#ad494a",
  "ssCAF_1"        = "#d6616b", "ssCAF_2"        = "#e7969c",
  "iCAF_1"         = "#e7ba52", "iCAF_2"         = "#e7cb94",
  "apCAF"          = "#bd9e39", "Fib_Prolif"     = "#FF6B35",
  "Pericyte_1"     = "#a55194", "Pericyte_2"     = "#7b4173",
  "Pericyte_3"     = "#ce6dbd", "SMC_vascular_1" = "#393b79",
  "SMC_vascular_2" = "#de9ed6", "SMC_visceral"   = "#5254a3",
  "Artery"         = "#6b6ecf", "Capillary"      = "#984ea3",
  "Vein"           = "#377eb8", "Tip"            = "#4daf4a",
  "Lymphatic"      = "#2CA6A4", "Endo_Prolif"    = "#9B1B8A",
  "B_mem"          = "#bcbd22", "B_naive"        = "#dbdb8d",
  "B_germinal"     = "#7f7f7f", "B_Prolif"       = "#005B96",
  "Plasma"         = "#17becf",
  "Mast"           = "#9467bd", "Mast_Prolif"    = "#C62828"
)

clean_subtype <- function(st) {
  ifelse(st == "Proliferating", "Proliferating", sub("^[^ ]+\\s+", "", st))
}

resolve_palette <- function(levels, base_palette = MANUSCRIPT_PALETTE) {
  present <- unique(as.character(levels))
  cols <- base_palette[intersect(names(base_palette), present)]
  missing <- setdiff(present, names(cols))
  if (length(missing)) {
    extra <- setNames(colorRampPalette(c("#CCCCCC", "#555555"))(length(missing)), missing)
    cols <- c(cols, extra)
  }
  cols[present]
}

add_all_scores <- function(obj, gene_sets = load_signature_genes()) {
  DefaultAssay(obj) <- "RNA"
  g <- rownames(obj)
  obj <- AddModuleScore(obj, features = list(intersect(gene_sets$ON, g)), name = "ON_score", assay = "RNA")
  obj <- AddModuleScore(obj, features = list(intersect(gene_sets$PD, g)), name = "PD_score", assay = "RNA")
  obj <- AddModuleScore(obj, features = list(intersect(gene_sets$LM, g)), name = "LM_score", assay = "RNA")
  obj <- AddModuleScore(obj, features = list(intersect(gene_sets$Mixed, g)), name = "LMM_score", assay = "RNA")
  md <- colnames(obj@meta.data)
  for (s in SCORE_FEATURES) {
    col <- md[grep(paste0("^", s), md)][1]
    obj[[s]] <- obj@meta.data[[col]]
  }
  obj
}

plot_count_bar <- function(meta, group_col, fill_palette = MANUSCRIPT_PALETTE, bar_width = 0.55) {
  df <- as.data.frame(table(meta$subset, meta[[group_col]]))
  colnames(df) <- c("subset", "subtype", "count")
  df$subtype <- factor(df$subtype, levels = names(resolve_palette(df$subtype, fill_palette)))
  ggplot(df, aes(x = subset, y = count, fill = subtype)) +
    geom_bar(stat = "identity", position = "stack", width = bar_width, color = "white", linewidth = 0.15) +
    scale_fill_manual(values = resolve_palette(df$subtype, fill_palette), drop = FALSE) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
    labs(x = NULL, y = "Count", fill = NULL)
}

plot_percent_bar <- function(meta, group_col, fill_palette = MANUSCRIPT_PALETTE, bar_width = 0.55) {
  df <- as.data.frame(table(meta$subset, meta[[group_col]]))
  colnames(df) <- c("subset", "subtype", "count")
  df$subtype <- factor(df$subtype, levels = names(resolve_palette(df$subtype, fill_palette)))
  ggplot(df, aes(x = subset, y = count, fill = subtype)) +
    geom_bar(stat = "identity", position = "fill", width = bar_width, color = "white", linewidth = 0.15) +
    scale_fill_manual(values = resolve_palette(df$subtype, fill_palette), drop = FALSE) +
    scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.key.size = unit(0.3, "cm")) +
    labs(x = NULL, y = "Percentage", fill = "Subtype")
}

make_panel_umap <- function(obj, group_col, title, palette_use = MANUSCRIPT_PALETTE, pt.size = 0.35) {
  cols <- resolve_palette(obj@meta.data[[group_col]], palette_use)
  DimPlot(obj, reduction = "umap", group.by = group_col, pt.size = pt.size,
          label = TRUE, repel = TRUE, cols = cols,label.box = T,label.size = 3) +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10), legend.position = "right")
}

make_feature_umap <- function(obj, feature, title, pt.size = 0.35, grad_colors = rev(RColorBrewer::brewer.pal(11, "RdBu"))) {
  FeaturePlot(obj, features = feature, reduction = "umap", pt.size = pt.size, order = TRUE) +
    scale_color_gradientn(colors = grad_colors) +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10), legend.position = "right")
}

plot_score_violins <- function(
    meta,
    group_col,
    score_cols = SCORE_FEATURES,
    fill_palette = MANUSCRIPT_PALETTE,
    ncol = 1
) {
  score_cols <- intersect(score_cols, colnames(meta))
  df <- meta[, c(group_col, score_cols), drop = FALSE]
  df[[group_col]] <- factor(as.character(df[[group_col]]), levels = names(resolve_palette(df[[group_col]], fill_palette)))
  long <- reshape(
    df,
    varying = score_cols,
    v.names = "score_value",
    timevar = "score_name",
    times = score_cols,
    direction = "long"
  )
  row.names(long) <- NULL
  long$score_name <- factor(long$score_name, levels = score_cols, labels = SCORE_LABELS[score_cols])
  cols <- resolve_palette(levels(df[[group_col]]), fill_palette)
  ggplot(long, aes(x = .data[[group_col]], y = score_value, fill = .data[[group_col]])) +
    geom_violin(trim = FALSE, alpha = 0.85, color = NA) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", alpha = 0.6, color = "black") +
    facet_wrap(~score_name, scales = "free_y", ncol = ncol) +
    scale_fill_manual(values = cols, drop = FALSE) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      legend.position = "none",
      strip.text = element_text(face = "bold")
    ) +
    labs(x = NULL, y = "Module score", fill = NULL)
}

add_dcluster_scores <- function(obj, spot_lists = load_dcluster_spots()) {
  DefaultAssay(obj) <- "RNA"
  g <- rownames(obj)
  features <- lapply(spot_lists, function(gs) intersect(gs, g))
  if (!length(features)) {
    return(obj)
  }
  obj <- AddModuleScore(obj, features = features, name = "DCluster", assay = "RNA")
  n <- length(features)
  obj@misc$dcluster_features <- paste0("DCluster", seq_len(n))
  obj@misc$dcluster_labels <- gsub("^D-Cluster ", "", names(spot_lists)[seq_len(n)])
  obj
}

plot_dcluster_dotplot <- function(obj, group_col, split_by = "subset") {
  if (is.null(obj@misc$dcluster_features)) {
    stop("Run add_dcluster_scores() first.")
  }
  feats <- obj@misc$dcluster_features
  labels <- obj@misc$dcluster_labels
  split_by <- if (split_by %in% colnames(obj@meta.data)) split_by else NULL
  p <- DotPlot(
    obj,
    features = feats,
    group.by = group_col,
    split.by = split_by,
    cols = "Spectral",
    dot.scale = 4
  ) +
    scale_x_discrete(labels = labels) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
      axis.title = element_blank(),
      legend.position = "right"
    ) +
    ggtitle("SOM D-cluster spot module scores") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
  p
}

# Score one gene set as a module score column; returns NA col if <5 genes found.
score_set <- function(sc, genes, prefix) {
  g_in <- intersect(genes, rownames(sc))
  if (length(g_in) < 5) return(list(sc = sc, col = NA))
  sc <- AddModuleScore(sc, features = list(g_in), name = prefix)
  tmp <- paste0(prefix, "1")
  col <- paste0(prefix, "_score")
  sc[[col]] <- sc@meta.data[[tmp]]
  sc@meta.data[[tmp]] <- NULL
  list(sc = sc, col = col)
}

# Protocol dot plot: groups (subtypes/cell types) as COLUMNS at the TOP,
# gene-set scores as ROWS on the RIGHT. Extracts Seurat's DotPlot$data and
# rebuilds manually so axes land correctly without coord_flip ambiguity.
make_dotplot <- function(sc, score_cols, y_labels, title, out_path,
                         group_col = "subtype_display",
                         width = 20, height = 6, label_size = 14) {
  raw <- DotPlot(sc, features = score_cols, group.by = group_col, dot.scale = 5)
  d   <- raw$data

  lbl_map <- setNames(y_labels, score_cols)
  d$feat_label <- factor(lbl_map[as.character(d$features.plot)],
                         levels = rev(y_labels))

  grp_levels <- levels(sc@meta.data[[group_col]])
  if (!is.null(grp_levels))
    d$id <- factor(as.character(d$id), levels = grp_levels)

  dp <- ggplot(d, aes(x = id, y = feat_label,
                      color = avg.exp.scaled, size = pct.exp)) +
    geom_point() +
    scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdBu")),
                          name = "Avg score", na.value = "grey80") +
    scale_size(range = c(0.3, 5), name = "% expressed",
               limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(position = "right") +
    labs(x = NULL, y = NULL, title = title) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 0, vjust = 0, size = 14),
      axis.text.y  = element_text(size = label_size),
      plot.title   = element_text(hjust = 0.5, face = "bold", size = 12),
      legend.position  = "bottom",
      legend.text      = element_text(size = 9),
      legend.title     = element_text(size = 10)
    )
  ggsave(out_path, dp, width = width, height = height, dpi = 200, bg = "white")
  ggsave(sub("\\.png$", ".pdf", out_path), dp, width = width, height = height, bg = "white")
  cat("  Saved:", basename(out_path), "\n")
}

png_to_gg <- function(path, title = NULL) {
  img <- png::readPNG(path)
  g <- ggplot() +
    theme_void() +
    annotation_custom(
      grid::rasterGrob(img, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"), interpolate = TRUE),
      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
    )
  if (!is.null(title)) {
    g <- g + ggtitle(title) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
  }
  g
}

