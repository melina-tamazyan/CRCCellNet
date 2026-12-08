# Fig. 1: single-cell atlas of LM and pCRC, LM modules A-F, epithelial developmental states

**Manuscript:** Fig. 1A-H; Fig. S3

Panel 1C (the LM bulk SOM and LMS1-5 subtypes) comes from Ashekyan et al. 2023 (Cancers 15:3835) and is not recomputed here. `08_analyze_tumor_epithelial_clusters.R`: the original file had a stray character (`}5`) at line 172, removed in this copy. `13_plot_cytotrace2_potency_boxplot.R` was written for an earlier project layout and reads its inputs from `data/rds/` and `data/csv/`. Monocle 2 (DDRTree) could not be completed (igraph incompatibility); the trajectory in the manuscript uses CytoTRACE2 and Monocle 3. Cell-type abundance is compared within sort fraction (CD45+ vs tumour-enriched) with the patient as the replicate (`05_celltype_abundance_reliability.R`).

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/01_fig1_lm_atlas_modules_A-F_epithelial_states/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_umap_celltype_panels_renamed.R` | suppressPackageStartupMessages({ |
| `scripts/02_umap_subtypes_display_names.R` | suppressPackageStartupMessages({ |
| `scripts/03_celltype_ratio_plots.R` | suppressPackageStartupMessages({ |
| `scripts/04_make_fig1c_percent_bar_standalone.R` | Standalone Fig. 1c: cell-type percentage bar (LM vs pCRC), enlarged axis titles, |
| `scripts/05_celltype_abundance_reliability.R` | Is the LM-vs-pCRC cell-type abundance reading reliable? |
| `scripts/06_ashekyan_spots_sc.R` | Map Ashekyan et al. 2023 spot modules (A–F) onto single-cell UMAP. |
| `scripts/07_cluster_tumor_epithelial.R` | Sub-clustering of tumour epithelial cells (PC selection, silhouette-guided resolution, UMAP); writes `Tumor_Epithelial_clustered.rds`, which script 07 names |
| `scripts/08_analyze_tumor_epithelial_clusters.R` | Tumor epithelial: markers, heatmap, CytoTRACE/stemness, functional naming. |
| `scripts/09_annotate_tumor_epithelial.R` | Annotate Tumor_Epithelial_clustered.rds with user-defined subtype names, |
| `scripts/10_run_cytotrace1_tumor_epithelial.R` | suppressPackageStartupMessages({ |
| `scripts/11_run_cytotrace2_tumor_epithelial.R` | CytoTRACE 2 on tumor epithelial cells + potency score boxplot (thesis style). |
| `scripts/12_plot_cytotrace2_epi.R` | suppressPackageStartupMessages({ |
| `scripts/13_plot_cytotrace2_potency_boxplot.R` | CytoTRACE 2 potency boxplot + UMAP (uses package if installed, else saved wang_ep_cyto2.csv). |
| `scripts/14_monocle3_tumor_epithelial.R` | Monocle 3 pseudotime trajectory for Tumor Epithelial subclusters. |
| `scripts/15_epi_trajectory_cytotrace2_monocle3.R` | suppressPackageStartupMessages({ |
| `scripts/16_epi_geneset_dotplot.R` | Gene set dot plot — Epi1–5 subtypes × 10 gene programs |
| `scripts/17_epi_cluster_markers_go.R` | suppressPackageStartupMessages({ |
| `scripts/18_plot_feature_plots_epi.R` | suppressPackageStartupMessages({ |
| `scripts/19_make_epithelial_supplement_figures.R` | Supplement: epithelial top-10 markers heatmap/dotplot + GO (BP) per cluster. |
| `scripts/20_developmental_potency_mapping.R` | Map Kang et al. (CytoTRACE2) developmental potency gene sets onto CRC single-cell data. |
| `scripts/21_developmental_potency_by_celltype.R` | Per-cell-type developmental potency dotplots. |
| `scripts/22_umap_per_subtype_41subtypes.R` | UMAP highlighting each of the 41 subtypes, and the combined panel (needs `wang_subtypes_umap_filtered.rds` from folder 00) |
| `scripts/23_umap_panel_by_compartment.R` | Panel of the per-subtype UMAPs grouped by compartment (run after `23`) |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `Tumor_Epithelial_annotated.rds`, `Tumor_Epithelial_clustered.rds`, `Tumor_Epithelial_cytotrace1.rds`, `Tumor_Epithelial_cytotrace2.rds`, `genesets.RData`, `monocle3_cds.rds`, `wang_subtypes_umap.rds`, `wang_subtypes_umap_filtered.rds`

## Outputs in this folder

- `figures/` (132 PNG files): `figures/ashekyan_spots/single_cell`, `figures/celltype_ratios/ratio_grouped_bar.png`, `figures/celltype_ratios/ratio_grouped_bar_stats.png`, `figures/celltype_ratios/ratio_log2FC_bar.png`, `figures/celltype_ratios/ratio_lollipop_faceted.png`, `figures/celltype_ratios/ratio_panel_all.png`, `figures/celltype_ratios/ratio_per_fraction_barplot.png`, `figures/celltype_ratios/ratio_slope_chart.png`, `figures/developmental_potency/single_cell`, `figures/epithelial/annotation`, `figures/epithelial/clustering`, `figures/epithelial/cytotrace1`, `figures/epithelial/cytotrace2`, `figures/epithelial/gene_set_dotplot`, `figures/epithelial/markers_go`, `figures/epithelial/monocle2`, `figures/epithelial/monocle3`, `figures/epithelial/trajectory`, `figures/epithelial/umap_epi_subtype_named.png`, `figures/umap_by_celltype/umap_celltypes.png`, `figures/umap_by_celltype/umap_subtypes_B_cells.png`, `figures/umap_by_celltype/umap_subtypes_Endothelial.png`, `figures/umap_by_celltype/umap_subtypes_Fibroblasts.png`, `figures/umap_by_celltype/umap_subtypes_Mast_cells.png`, `figures/umap_by_celltype/umap_subtypes_Myeloid_cells.png`, `figures/umap_by_celltype/umap_subtypes_T_NK_cells.png`, `figures/umap_by_celltype/umap_subtypes_Tumor_Epithelial.png`, `figures/umap_by_celltype/umap_subtypes_by_celltype_panel.png`, `figures/umap_by_celltype/umap_subtypes_by_celltype_panel_renamed.png`, `figures/umap_by_celltype/umap_subtypes_by_celltype_panel_renamed_nolabels.png` ..., `figures/umap_41subtypes`
- `tables/` (19 files): `tables/celltype_ratios`, `tables/cytotrace2_result.csv`, `tables/epi_markers_go`, `tables/epith_cl_go.csv`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
