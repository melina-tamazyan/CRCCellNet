# Fig. 6: ON- vs PRE-treatment DEGs projected onto cell types (patient-level pseudobulk)

**Manuscript:** Fig. 6A-D

ON-vs-PRE DEGs: Table S3 of Konecny, Tamazyan et al. 2026 (`papers/raw/Table_S3_DEG_on_vs_pre.xlsx`). Scores are averaged per cell type x patient x tissue before testing (pseudobulk, one-sample t-test, BH correction), as described in the Methods; `pseudobulk_edger_vs_ttest.R` compares this with edgeR-QLF.

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/04_fig6_on_pre_treatment_degs/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_deg_on_vs_pre_sc.R` | Single-cell mapping of on-vs-pre DEG groups (Table_S3) onto wang_subtypes_umap.rds. |
| `scripts/02_deg_on_vs_pre_pies.R` | Dominant-group pie charts for the on-vs-pre DEG score analysis. |
| `scripts/03_deg_umap_by_celltype.R` | Feature plots of on-vs-pre DEG module scores per cell type. |
| `scripts/04_deg_umap_celltype_panel.R` | suppressPackageStartupMessages(library(magick)) |
| `scripts/05_pseudobulk_edger_vs_ttest.R` | Compare the one-sample t-test (scr/volcano_pseudobulk_lm_crc.R) against a |
| `scripts/06_volcano_pseudobulk_41subtypes.R` | Pseudobulk On-vs-Pre subtype volcano for the 41-subtype filtered object. |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `wang_subtypes_umap.rds`, `wang_subtypes_umap_filtered.rds`

## Outputs in this folder

- `figures/` (26 PNG files), `figures/volcano_pseudobulk_41subtypes`
- `tables/` (2 files): `tables/d_module_pseudobulk_onpre_combined.csv`, `tables/d_module_pseudobulk_onpre_lm_crc.csv`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
