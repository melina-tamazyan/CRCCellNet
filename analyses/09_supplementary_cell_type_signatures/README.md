# Supplementary: cell-type signature comparison (Fig. S1) and cell-type UMAPs (Fig. S3)

**Manuscript:** Fig. S1, Fig. S3

Fig. S1 compares cell types with earlier signature schemes (Tirosh et al., CIBERSORT LM22, Bagaev et al.) using oposSOM gene-set collections (`data/external/opossom.genesets.RData`). Fig. S4 (KEGG pathway signal flow) comes from the oposSOM browser.

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/09_supplementary_cell_type_signatures/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_fig_s1_reformat_dotplots_41subtypes.R` | Same 4 reformatted dotplots as scr/fig_s1_reformat_dotplots.R, but |
| `scripts/02_run_opossom_subtypes.R` | Runs the oposSOM package on wang_subtypes_umap_filtered.rds (41 subtypes). |
| `scripts/03_som_wang_subtypes.R` | Runs oposSOM on Wang CRC data grouped by 54 fine subtypes (ORDERED_DISPLAY). |
| `scripts/04_tme_pathway_dotplot.R` | Dot plots: Tirosh/Cybersort/Bagaev pathway scores × 54 Wang CRC subtypes |
| `scripts/05_opossom_pathway_heatmap.R` | Heatmap: oposSOM Tirosh/Bagaev/Cybersort pathway scores |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `Fibroblasts_wang2026.rds`, `genesets.RData`, `wang_som_10_24_pre.RData`, `wang_subtypes_gsz_env.RData`, `wang_subtypes_umap.rds`, `wang_subtypes_umap_filtered.rds`

## Outputs in this folder

- `figures/` (8 PNG files): `figures/opossom_pathways/tme_pathway_dotplot_fibroblasts.png`, `figures/opossom_pathways/tme_pathway_dotplot_macrophages.png`, `figures/opossom_pathways/tme_pathway_dotplot_tnk.png`, `figures/opossom_pathways/tme_pathway_dotplot_tnk_exhaustion.png`, `figures/subtype_function_dotplots/A_fibroblast_fig1e_dotplot_41subtypes.png`, `figures/subtype_function_dotplots/B_bcell_markers_dotplot_41subtypes.png`, `figures/subtype_function_dotplots/C_fibroblast_geneset_dotplot_41subtypes.png`, `figures/subtype_function_dotplots/D_myeloid_geneset_dotplot_41subtypes.png` ...
- `tables/` (0 files): none

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
