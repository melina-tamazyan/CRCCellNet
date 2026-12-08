# Fig. 5: CellChat networks restricted to each D-module

**Manuscript:** Fig. 5A-B (pathway signal flow panels 5C-E: see bulk SOM note)

For each D-module, CellChatDB.human is restricted to ligand-receptor pairs with at least one partner (or complex subunit) in the module, then CellChat is run on a 25% subsample per cell type. Pathway-signal-flow panels (Fig. 5C-E) come from the oposSOM browser and are not recomputed here.

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/03_fig5_cellchat_d_modules/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_cellchat_d_modules.R` | CellChat ligand-receptor networks filtered per D module (D1-D28). |
| `scripts/02_cellchat_d_modules_heatmap_v2.R` | Replot interaction_heatmap.png with: |
| `scripts/03_cellchat_dmod_weight_circles.R` | Generate interaction-weight circle plots for all D modules from cached RDS, |
| `scripts/04_cellchat_D18_D21_plots.R` | Heatmaps and dotplots for CellChat D-modules D18 and D21. |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `wang_subtypes_umap_filtered.rds`

## Outputs in this folder

- `figures/` (16 PNG files): `figures/cellchat_d_modules/D18_D21`, `figures/cellchat_d_modules/circle_panel_all_dmods.png`, `figures/cellchat_d_modules/circle_panel_top9.png`, `figures/cellchat_d_modules/circle_panel_top9_weight.png`, `figures/cellchat_d_modules/dmod_int_ratio_barplots.png`, `figures/cellchat_d_modules/interaction_heatmap.png`, `figures/cellchat_d_modules/interaction_heatmap_v2.png`, `figures/cellchat_d_modules/total_interactions_barplot.png`
- `tables/` (2 files): `tables/cellchat_d_module_interaction_counts.csv`, `tables/cellchat_d_module_summary.csv`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
