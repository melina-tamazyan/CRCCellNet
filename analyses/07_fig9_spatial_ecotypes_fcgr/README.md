# Fig. 9 and FcGR section: spatial-ecotype signatures, D-module x SE correlation, FcGR biology

**Manuscript:** Fig. 9A-G; section 'FcGR tailoring shapes immunogenicity'

Spatial-ecotype (SE1-SE9) consensus markers: Zhang et al. 2026 (see data/README.md; `papers/raw/SE_consensus_markers.rds`). The Oldham et al. FcgR-blockade validation uses GEO GSE335831. Correlations between D-modules and SEs are computed across all cells (cell level); `d18_se7_correlation.R` also reports patient- and subtype-level correlations and notes the 12-gene overlap between D18 and SE7.

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/07_fig9_spatial_ecotypes_fcgr/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_spatial_ecotypes_mapping.R` | Map Spatial EcoTyper SE1-SE9 marker gene sets onto: |
| `scripts/02_spatial_ecotypes_fix_subtype_dotplot.R` | Quick fix: regenerate only the SE x subtype dot plot with correct orientation |
| `scripts/03_spatial_ecotypes_megapanel.R` | Assemble SE1-SE9 spatial panel PNGs into one megapanel. |
| `scripts/04_plot_se_d_spearman_heatmap.R` | Direct cell-level Spearman correlation between D-module scores and SE scores. |
| `scripts/05_d18_se7_correlation.R` | d18_se7_correlation.R — r and p for D18 (INF module) vs SE7, same scoring as plot_se_d_spearman_heatmap.R |
| `scripts/06_oldham_gse335831_validation.R` | Loads GSE335831 (Oldham et al. 2026), integrates all 4 treatment conditions, |
| `scripts/07_oldham_label_transfer_wang.R` | Label transfer: Oldham 2026 mouse myeloid (4 conditions) → Wang CRC human. |
| `scripts/08_oldham_conditions_wang_umap.R` | Maps the 4 Oldham treatment condition signatures onto the full Wang CRC UMAP. |
| `scripts/09_oldham_modules_wang_umap.R` | Maps the 6 Oldham et al. 2026 Fig G modules (human orthologs) onto the |
| `scripts/10_oldham_transfer_dotplot.R` | Dot plot of Oldham label-transfer prediction scores (ctrl/aFcRIIB/ipi/combo) |
| `scripts/11_oldham_results_plots.R` | Three outputs from the Oldham FcγR label transfer results: |
| `scripts/12_oldham_spearman_se_x_condition.R` | Spearman correlation heatmap: SE1–SE9 × 4 Oldham condition scores |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `SE_consensus_markers.rds`, `oldham_gse335831_integrated.rds`, `oldham_gse335831_merged.rds`, `oldham_gse335831_myeloid.rds`, `oldham_wang_anchors.rds`, `wang_spatial_tme_subtypes.rds`, `wang_subtypes_umap.rds`

## Outputs in this folder

- `figures/` (28 PNG files): `figures/oldham_validation/cluster_marker_dotplot.png`, `figures/oldham_validation/figG_reproduction_heatmap.png`, `figures/oldham_validation/module_scores_by_condition.png`, `figures/oldham_validation/oldham_dotplot_celltypes.png`, `figures/oldham_validation/oldham_dotplot_subtypes.png`, `figures/oldham_validation/oldham_spearman_dmod_x_condition.png`, `figures/oldham_validation/oldham_spearman_se_x_condition.png`, `figures/oldham_validation/oldham_transfer_dotplot.png`, `figures/oldham_validation/umap_condition_cluster.png`, `figures/oldham_validation/umap_key_module_scores.png`, `figures/oldham_validation/umap_myeloid.png`, `figures/oldham_validation/wang_umap_condition_scores.png`, `figures/oldham_validation/wang_umap_condition_transfer.png`, `figures/oldham_validation/wang_umap_conditions.png`, `figures/oldham_validation/wang_umap_oldham_modules.png` ...
- `tables/` (3 files): `tables/d18_se7_correlation.csv`, `tables/oldham_validation`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
