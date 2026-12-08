# Fig. 7: CellChat ON vs PRE (DEG-filtered ligand-receptor database)

**Manuscript:** Fig. 7A-D; Fig. S5

Main analysis: CellChatDB filtered by ON/PRE DEGs (p < 0.05), 25% subsample, cell-type and subtype level. Exported ligand-receptor probability tables are in `tables/cellchat_lr_probabilities/` (`*_LR_all.csv`, `*_LR_p0.05.csv`, `*_pathway.csv`).

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/05_fig7_cellchat_on_vs_pre/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_cellchat_deg_on_pre_comparison.R` | Compares CellChat communication networks under two conditions |
| `scripts/02_cellchat_deg_on_pre_subtypes.R` | Same DEG on-vs-pre CellChat comparison as |
| `scripts/03_cellchat_deg_heatmaps.R` | Sender × receiver interaction heatmaps for the DEG on-vs-pre |
| `scripts/04_cellchat_deg_subtype_heatmap_panel.R` | Assembles 6 subtype-level CellChat DEG heatmaps into one panel: |
| `scripts/05_cellchat_deg_infoflow.R` | Information flow barplot for On-vs-Pre DEG-filtered CellChat analysis. |
| `scripts/06_cellchat_deg_dotplots.R` | Dot plots of DEG-filtered CellChat interactions. |
| `scripts/07_cellchat_deg_celltype_expression.R` | For each cell type and subtype in wang_subtypes_umap.rds, |
| `scripts/08_cellchat_deg_on_pre_panel.R` | Reload saved CellChat objects and assemble a multi-panel |
| `scripts/09_cellchat_deg_comprehensive_panel.R` | Assembles all CellChat DEG-filtered results into a single |
| `scripts/10_regen_barplot_panel.R` | suppressPackageStartupMessages({library(CellChat); library(ggplot2)}) |
| `scripts/11_export_cellchat_lr_probabilities.R` | Extract ligand-receptor communication tables (all columns) and pathway-level |
| `scripts/12_cellchat_subtype_full.R` | CellChat at subtype level from wang_subtypes_umap.rds. |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `cellchat_deg_on.rds`, `cellchat_deg_on_pre_merged.rds`, `cellchat_deg_on_pre_subtypes_merged.rds`, `cellchat_deg_on_subtypes.rds`, `cellchat_deg_pre.rds`, `cellchat_deg_pre_subtypes.rds`, `cellchat_subtype_full.rds`, `wang_subtypes_umap.rds`

## Outputs in this folder

- `figures/` (66 PNG files): `figures/cell_communication/cellchat_deg_dotplots`, `figures/cell_communication/cellchat_deg_heatmaps`, `figures/cell_communication/cellchat_deg_on_pre`, `figures/cell_communication/cellchat_deg_on_pre_subtypes`, `figures/cell_communication/cellchat_deg_panel`, `figures/cellchat_deg_dotplots/ct_dotplot_diff.png`, `figures/cellchat_deg_dotplots/ct_dotplot_on.png`, `figures/cellchat_deg_dotplots/ct_dotplot_panel.png`, `figures/cellchat_deg_dotplots/ct_dotplot_pre.png`, `figures/cellchat_deg_dotplots/sub_dotplot_diff.png`, `figures/cellchat_deg_dotplots/sub_dotplot_on.png`, `figures/cellchat_deg_dotplots/sub_dotplot_panel.png`, `figures/cellchat_deg_dotplots/sub_dotplot_pre.png`, `figures/cellchat_deg_heatmaps/ct_diff_count.png`, `figures/cellchat_deg_heatmaps/ct_diff_weight.png`, `figures/cellchat_deg_heatmaps/ct_on_count.png`, `figures/cellchat_deg_heatmaps/ct_on_weight.png`, `figures/cellchat_deg_heatmaps/ct_panel_count.png`, `figures/cellchat_deg_heatmaps/ct_panel_weight.png`, `figures/cellchat_deg_heatmaps/ct_pre_count.png`, `figures/cellchat_deg_heatmaps/ct_pre_weight.png`, `figures/cellchat_deg_heatmaps/sub_diff_count.png`, `figures/cellchat_deg_heatmaps/sub_diff_weight.png`, `figures/cellchat_deg_heatmaps/sub_on_count.png`, `figures/cellchat_deg_heatmaps/sub_on_weight.png`, `figures/cellchat_deg_heatmaps/sub_pre_count.png`, `figures/cellchat_deg_heatmaps/sub_pre_weight.png`, `figures/cellchat_deg_infoflow/infoflow_celltype.png` ...
- `tables/` (20 files): `tables/cellchat_deg_interactions`, `tables/cellchat_lr_probabilities`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
