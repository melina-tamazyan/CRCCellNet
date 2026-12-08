# mcrc-cell-community-networks

Analysis code, figures and result tables for the manuscript

> **From Transcriptomic States to Cell Community Networks Governing Immunotherapy Response in Metastatic Colorectal Cancer**
> Tamazyan M, Konecny T, Zadirako N, Grigoryan A, Kostjuk K, Loeffler-Wirth H, Nikoghosyan M, Bourdelais S, Mednick G, Delepine C, Chand D, Binder H. (manuscript in preparation)

The study maps bulk-transcriptome modules of microsatellite-stable metastatic colorectal cancer (MSS mCRC), from 280 liver metastases (modules A–F) and from the C800 immunotherapy trial (65 tumours, 28 D-modules, ON- vs PRE-treatment genes), onto single-cell and spatial transcriptomes of primary CRC and liver metastases (GEO GSE225857). This resolves the cell communities, cell–cell communication networks and tissue compartments behind each module.

Every analysis is in its own folder with its scripts, the figures it produced and the tables it wrote.

## Repository layout

```
mcrc-cell-community-networks/
├── README.md                  this file
├── R/                         helper scripts sourced by the analyses (palettes, plotting functions)
├── analyses/
│   └── NN_<analysis>/
│       ├── README.md          what it does, manuscript panels, run order, inputs, outputs
│       ├── scripts/           scripts, numbered in run order
│       ├── figures/           PNG figures produced by the scripts
│       └── tables/            CSV / TSV / XLSX tables produced by the scripts
├── data/README.md             input data: where to download each file and where to put it
└── docs/
    ├── environment.md         R / Python versions and packages
    └── reproducibility.md     seeds per script, scripts without a seed, package default seeds
```

## Analyses and manuscript figures

| Folder | Manuscript |
|---|---|
| [`00_preprocessing_annotation`](analyses/00_preprocessing_annotation) | Methods, Table S1: cell-type annotation of GSE225857 (61,566 cells, 7 compartments, 54 cell types) |
| [`01_fig1_lm_atlas_modules_A-F_epithelial_states`](analyses/01_fig1_lm_atlas_modules_A-F_epithelial_states) | Fig. 1, Fig. S3: atlas, LM vs pCRC abundance, LM modules A–F on cells, epithelial states, CytoTRACE2, trajectory |
| [`02_fig2-3_d_modules_cell_communities`](analyses/02_fig2-3_d_modules_cell_communities) | Figs. 2–3: D-modules D1–D28 mapped to cell categories and cell types |
| [`03_fig5_cellchat_d_modules`](analyses/03_fig5_cellchat_d_modules) | Fig. 5A–B: CellChat networks per D-module |
| [`04_fig6_on_pre_treatment_degs`](analyses/04_fig6_on_pre_treatment_degs) | Fig. 6: ON vs PRE treatment genes on cell types (patient-level pseudobulk) |
| [`05_fig7_cellchat_on_vs_pre`](analyses/05_fig7_cellchat_on_vs_pre) | Fig. 7, Fig. S5: CellChat ON vs PRE |
| [`06_fig8_inf_module_cd8_myeloid_axis`](analyses/06_fig8_inf_module_cd8_myeloid_axis) | Fig. 8: myeloid-to-lymphoid axis in the INF module |
| [`07_fig9_spatial_ecotypes_fcgr`](analyses/07_fig9_spatial_ecotypes_fcgr) | Fig. 9 and the FcGR section: spatial ecotypes SE1–SE9, D-module x SE correlation, FcγR |
| [`08_fig10_spatial_transcriptomics`](analyses/08_fig10_spatial_transcriptomics) | Fig. 10: Visium sections C1–C4 and L1–L2 |
| [`09_supplementary_cell_type_signatures`](analyses/09_supplementary_cell_type_signatures) | Figs. S1, S3: cell-type signature comparison, cell-type UMAPs |

Folder 10 is not part of manuscript version 6.

**Bulk SOM panels are not recomputed here.** The bulk self-organising-map analyses (Fig. 1C; Figs. 2A, 2C; Figs. 3B–C; Fig. 4; pathway-signal-flow panels in Fig. 5 and Fig. S4; metagene hazard ratios in Fig. 8) were done with oposSOM and are described in Ashekyan et al. 2023 (Cancers 15:3835) and Konecny, 2026 (Oncogene, doi:10.1038/s41388-026-03861-2). The SOM-transformed data can be browsed at <http://gondwanaland.izbi.uni-leipzig.de:5978/?dataset=15> (LM) and <http://gondwanaland.izbi.uni-leipzig.de:5978/?dataset=C800> (C800).

## How to reproduce

1. **Install the software** listed in [`docs/environment.md`](docs/environment.md) (R 4.6.0, Seurat 5, CellChat 2, inferCNV, CytoTRACE2, Monocle 3, and others).
2. **Create a working folder** (`CRC_ROOT`) with this layout:
   ```
   CRC_ROOT/
   ├── data/raw/        GEO downloads (GSE225857)
   ├── data/rds/        Seurat / CellChat objects created by the scripts
   ├── data/csv/        gene lists from bulk modules (see data/README.md)
   ├── data/external/   external references and gene-set collections
   ├── papers/raw/      supplementary tables used as gene sets
   ├── scr/             copy the files of R/ here (they are sourced as scr/<file>.R)
   ├── results/         figures/ and tables/ are written here
   └── work/            temporary files
   ```
   Run [`R/setup_folders.R`](R/setup_folders.R) once (with `CRC_ROOT` set) to create all folders, including every output folder. Download the inputs as described in [`data/README.md`](data/README.md), which also lists the few files that no script here creates.
3. **Point the scripts at it** and run each analysis in the numbered order given in its README: Run `analyses/08_fig10_spatial_transcriptomics/scripts/01_label_transfer_spatial_broad_sct.R` before folders 02, 06 and 07: they read the spatial object it creates.
   ```bash
   export CRC_ROOT=/path/to/CRC_ROOT                   # Windows PowerShell: $env:CRC_ROOT = "C:/path/to/CRC_ROOT"
   cd "$CRC_ROOT"
   Rscript /path/to/mcrc-cell-community-networks/analyses/00_preprocessing_annotation/scripts/00_build_final_object_from_geo.R
   ```
   Every analysis reads the canonical object `data/rds/wang_subtypes_umap.rds` (61,566 cells). The quickest way to build it is `analyses/00_preprocessing_annotation/scripts/00_build_final_object_from_geo.R`, which subsets the GEO count files to the cells in [`final_cell_barcodes.csv.gz`](analyses/00_preprocessing_annotation/tables/final_cell_barcodes.csv.gz) and adds the final labels and UMAP; the result is identical to the object used for the manuscript.

### Notes on the scripts

- The scripts are the code that produced the figures. Absolute paths were replaced with paths relative to `CRC_ROOT` (`Sys.getenv("CRC_ROOT", ".")`); nothing else was changed, except the spatial label transfer and cell-type panel (see the [Fig. 10 README](analyses/08_fig10_spatial_transcriptomics/README.md)), the epithelial naming steps (`01_.../scripts/08` no longer saves cluster names; `09` sets them) and one stray character removed from `analyses/01_.../scripts/08_analyze_tumor_epithelial_clusters.R` (noted in that folder's README).
- Seeds: scripts with random steps keep the seed used in the original run. Six scripts had random steps without a seed, so their exact results can differ slightly on re-run; see [`docs/reproducibility.md`](docs/reproducibility.md).
- Every script writes its `sessionInfo()` to `<CRC_ROOT>/results/session_info/` when it finishes.
- Large intermediate objects (`.rds`, several GB) are not in the repository and are created by the scripts.

## Figures and tables in this repository

Figures are PNG copies of the script outputs. Images over 1.5 MB were down-scaled to at most 2,400 px for the repository; the scripts write full-resolution PNG and PDF files. Per-section spatial images are omitted where a combined six-section panel exists. Tables over 50 MB are not included and are regenerated by the scripts.

## Data availability

- Single-cell and spatial transcriptomes: GEO [GSE225857](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225857) (Wang et al. 2023).
- Liver-metastasis bulk transcriptomes: GEO [GSE159216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159216).
- C800 bulk transcriptomes and gene sets: Konecny et al. 2026, Oncogene.
