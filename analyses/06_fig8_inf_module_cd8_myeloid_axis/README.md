# Fig. 8: myeloid-to-lymphoid axis in the INF module, metagenes and prognosis

**Manuscript:** Fig. 8A-E

Metagene coordinates and hazard ratios (Fig. 8B) come from the C800 SOM (oposSOM); per-metagene gene lists are read from `data/csv/Gene_localization.csv` and `data/csv/metaGenes_28x40_33x40.csv`.

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/06_fig8_inf_module_cd8_myeloid_axis/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/01_metagenes_j_mapping.R` | Map metaGenes_28x40_33x40.csv (6 Module J metagenes) onto single-cell + spatial data. |
| `scripts/02_inf_spot_cd8mac_fraction.R` | For each metagene containing INF spot genes, score all cells and compute |
| `scripts/03_inf_spot_cd8mac_fraction_plots.R` | Replicates metagenes_j_tcell_fraction.R methodology for the INF spot metagenes: |
| `scripts/04_inf_spot_module_j_plots.R` | Module J only (38 metagenes): stacked bar, score-weighted bar, fraction table. |
| `scripts/05_metagenes_j_tcell_fraction.R` | For each of the 6 Module J metagenes (M28x40–M33x40): |
| `scripts/06_metagenes_j_tcell_fraction_onpre.R` | Reproduces the two Module J fraction barplots with Pre vs On separation: |
| `scripts/07_metagenes_j_deg_score_overlay.R` | For each Module J metagene (M28x40–M33x40), takes top-quartile cells and shows: |
| `scripts/08_metagenes_d18_cd8_mac_fraction.R` | For each of the 28 D-modules from Konecny et al. 2026 (Tomas paper): |
| `scripts/09_metagenes_spote_cd8_mac_fraction.R` | For each of the 40 metagenes in SOM Spot E (Inflammation/Angiogenesis): |
| `scripts/10_dotplot_immunotype_panel.R` | Immunotype marker panel dot plot, "the protocol" house style (subtypes/cell |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `wang_spatial_tme_subtypes.rds`, `wang_subtypes_umap.rds`

## Outputs in this folder

- `figures/` (44 PNG files): `figures/immunotype_panel/single_cell`, `figures/metagenes_d18/single_cell`, `figures/metagenes_j/single_cell`, `figures/metagenes_j/spatial`, `figures/metagenes_spote/single_cell`
- `tables/` (2 files): `tables/Overexpression Spots E.csv`, `tables/Gene localization.csv` (oposSOM inputs read by script 09; not created by these scripts)

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.

Not copied (over the size limit; regenerate with the scripts): results\figures\metagenes_j: spatial\all_metagenes_j_spatial_panel.png
