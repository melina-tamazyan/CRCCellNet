# Figs. 2-3: C800 D-modules (D1-D28) mapped to cell categories and cell types

**Manuscript:** Fig. 2B,D,E; Fig. 3A,D (bulk panels 2A,2C,3B,3C: see bulk SOM note)

Panels 2A, 2C, 3B and 3C (C800 bulk SOM heatmap, module sizes, molecular types, response and survival associations) come from the bulk SOM analysis (Konecny, Tamazyan et al. 2026, Oncogene; oposSOM browser) and are not recomputed here. D-module gene lists: Table S2 of that paper (`papers/raw/Table_S2_D_modules.xlsx`).

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/02_fig2-3_d_modules_cell_communities/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_d_modules_mapping.R` | Map Table_S2 D modules (NMF spot programs) onto single-cell + spatial data. |
| `scripts/02_d_modules_celltype_bubble.R` | D modules × 7 major cell types — DotPlot style matching subtype plot. |
| `scripts/03_d_modules_subtypes_sorted_bubble.R` | D modules × subtypes dot plot — subtypes re-ordered by major cell type group. |
| `scripts/04_d_modules_celltype_pies.R` | Dominant-module pie charts, D-modules x cell types and subtypes (plus proportion tables) |
| `scripts/05_regen_dotplots_41subtypes.R` | Protocol-style dot plots using the 41-subtype filtered SC object |
| `scripts/06_dmod_os_zscore.R` | Computes per-D-module OS z-scores from published Konecny 2026 SOM results, |
| `scripts/07_volcano_pseudobulk_d_modules.R` | Pseudobulk volcano for D modules — same structure as volcano_pseudobulk_lm_crc.R |

## Inputs

Script `01` needs `wang_spatial_tme_subtypes.rds`: run `08_fig10_spatial_transcriptomics/scripts/01_label_transfer_spatial_broad_sct.R` first.

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `SE_consensus_markers.rds`, `wang_spatial_tme_subtypes.rds`, `wang_subtypes_umap.rds`, `wang_subtypes_umap_filtered.rds`

## Outputs in this folder

- `figures/` (44 PNG files): `figures/d_modules/single_cell`, `figures/d_modules/volcano_pseudobulk`, `figures/dotplot/dotplot_SE_x_subtypes.png`, `figures/dotplot/dotplot_d_modules_x_subtypes.png`, `figures/dotplot/dotplot_deg_groups_x_subtypes.png`, `figures/dotplot/dotplot_metagenes_x_subtypes.png`, `figures/dotplot/dotplot_spots_x_subtypes.png` ...
- `tables/` (10 files): `tables/d_modules`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
