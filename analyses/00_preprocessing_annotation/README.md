# Preprocessing, integration and cell-type annotation of GSE225857

**Manuscript:** Methods; Table S1; basis of all single-cell figures

These scripts document how the canonical single-cell object `data/rds/wang_subtypes_umap.rds` (61,566 cells, 7 compartments, 54 subtypes in `subtype_final`) was built from GEO GSE225857. They were developed iteratively, so some steps read intermediate objects written by earlier scripts; the order below is the order they were run. The starting object `wang_lm_crc_origannot.rds` is the GSE225857 count matrix with the authors' original annotation; no ambient-RNA correction was applied in this project. `wang_subtypes_umap_filtered.rds` (41 subtypes, 61,339 cells) is written by `filter_assigned_subtypes.R`.

## Quick start: rebuild the final object from GEO

`tables/final_cell_barcodes.csv.gz` lists the 61,566 cells used for every figure: object barcode, GEO barcode and file, patient, library, sort fraction, tissue, `celltype` (7 compartments), `subtype_final` (54 cell types), nCount/nFeature, percent.mt and UMAP coordinates.

To skip the annotation steps below, download `GSM7058754_immune_counts.txt.gz` and `GSM7058755_non_immune_counts.txt.gz` from GEO GSE225857, put them in `<CRC_ROOT>/data/raw/` together with `final_cell_barcodes.csv.gz`, and run:

```bash
Rscript analyses/00_preprocessing_annotation/scripts/00_build_final_object_from_geo.R
```

This subsets the GEO counts to the listed cells and writes `<CRC_ROOT>/data/rds/wang_subtypes_umap.rds` with the final labels, UMAP and log-normalised data (about 8 GB RAM). Tested on 2026-12-04: the counts, labels and UMAP are identical to the object used for the manuscript, and the normalised values differ by less than 1e-14. All later analyses can then be run directly. Scripts 01–12 document how the annotation was originally made; `12_export_final_cell_barcodes.R` wrote the barcode table from the original object.

## Run order

Set `CRC_ROOT` to the working project folder (see the repository README), then run the scripts in numeric order from that folder:

```bash
export CRC_ROOT=/path/to/working_project      # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/working_project"
Rscript analyses/00_preprocessing_annotation/scripts/01_<script>.R
```

| Script | Description (from the script header) |
|---|---|
| `scripts/00_build_final_object_from_geo.R` | Shortcut: rebuild the final object from the GEO count files and `final_cell_barcodes.csv.gz` |
| `scripts/01_wang_subtypes_tme_atlas.R` | subtypes |
| `scripts/02_run_umap_wang_subtypes_tme_atlas.R` | Re-run UMAP on wang_subtypes_tme_atlas with data-driven PC selection. |
| `scripts/03_run_umap_wang_subtypes_tme_atlas_by_celltype.R` | Per-celltype UMAP on wang_subtypes_tme_atlas with data-driven PC selection. |
| `scripts/04_filter_assigned_subtypes.R` | Labels cells as Assigned / Unassigned by a minimum-cell-count threshold, |
| `scripts/05_find_subtype_markers.R` | FindAllMarkers on subtype_final (54 subtypes, 61,566 cells) |
| `scripts/06_add_short_names_to_markers.R` | source(file.path(Sys.getenv("CRC_ROOT", "."), "scr/manuscript_figure_utils.R")) |
| `scripts/07_test_harmony_integration.R` | Exploratory test: does Harmony integration (batch = patient "sample") |
| `scripts/08_check_harmony_mixing_quantitative.R` | Quantitative check (not just visual): for each cell, what fraction of its |
| `scripts/09_umap_by_sample_qc.R` | Quick QC: UMAP of wang_subtypes_umap.rds colored by patient and by library, |
| `scripts/10_umap_by_sample_3stage_panel.R` | 3-panel UMAP colored by patient sample, across the 3 pipeline stages of |
| `scripts/11_doublet_mast_prolif.R` | Doublet check for Mast_Proliferating (60 cells; plasma-marker co-expression flagged). |
| `scripts/12_export_final_cell_barcodes.R` | Writes `final_cell_barcodes.csv.gz` (barcodes, GEO barcodes, final labels, UMAP) from the final object |

## Inputs

Data objects read by these scripts (under `<CRC_ROOT>/data/rds/` unless a path says otherwise; how to obtain them: `data/README.md`): `wang_lm_crc_origannot.rds`, `wang_seurat_origannot.rds`, `wang_atlas_annot.rds`, `scTME_reference_dataset.rds` (`data/external/`), `reference_tme_atlas_stanford.rds`, `wang_subtypes_tme_atlas.rds`, `wang_subtypes_tme_atlas_umap.rds`, `wang_subtypes_umap.rds`, `wang_subtypes_umap_filtered.rds`, `wang_subtypes_umap_harmony_TEST.rds`

## Outputs in this folder

- `figures/` (12 PNG files): `figures/atlas/global_umap`, `figures/atlas/per_celltype`, `figures/atlas/scores`, `figures/qc/umap_assigned_unassigned.png`, `figures/qc/umap_by_sample_3stage_panel.png`, `figures/qc/umap_by_sample_qc.png`, `figures/qc/umap_harmony_comparison.png`
- `tables/` (4 files): `tables/doublet_mast_prolif`, `tables/harmony_mixing_check.csv`, `tables/subtype_final_markers.csv`

Figures are the PNG versions of what the scripts wrote to `<CRC_ROOT>/results/figures/` (large images down-scaled to at most 2,400 px; PDFs are not included). Tables are the CSV/TSV/XLSX files the scripts wrote to `<CRC_ROOT>/results/tables/`.
