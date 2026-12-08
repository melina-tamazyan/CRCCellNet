# Input data

No data files are stored in this repository. This page lists every input the scripts read, where it comes from, and where to put it inside the working folder `CRC_ROOT` (see the repository README).

## Primary data

| Input | Source | Put it in |
|---|---|---|
| Single-cell RNA-seq counts and metadata (immune and non-immune fractions; GSM7058754, GSM7058755) | GEO [GSE225857](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225857), Wang et al. 2023 | `data/raw/` |
| Final cell list with labels and UMAP (`final_cell_barcodes.csv.gz`) | this repository, `analyses/00_preprocessing_annotation/tables/` | `data/raw/` |
| 10x Visium sections C1–C4 (primary CRC) and L1–L2 (liver metastases), GSM7058756–GSM7058761 | GEO GSE225857 | `data/raw/GSE225857_RAW_un/` |
| FcγR-blockade myeloid single-cell data (Oldham et al.) | GEO [GSE335831](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335831) | `papers/raw/GSE335831/` |

## Reference atlases and models

| Input | Source | Put it in |
|---|---|---|
| Stanford tumour-microenvironment atlas (`scTME_reference_dataset.rds`) | <https://tmeatlas.stanford.edu/> | `data/external/` |
| CytoTRACE2,  CellChatDB.human, EnsDb.Hsapiens.v86 | R packages (see `docs/environment.md`) | installed with the packages |

## Gene sets

| Input | Used by | Source | Put it in |
|---|---|---|---|
| `Table_S2_D_modules.xlsx` (D1–D28 gene lists) | 02, 03, 06, 07, 08 | Konecny, Tamazyan et al. 2026, Oncogene, Table S2 (doi:10.1038/s41388-026-03861-2) | `papers/raw/` |
| `Table_S3_DEG_on_vs_pre.xlsx` (ON vs PRE DEGs) | 04, 05, 08 | same paper, Table S3 | `papers/raw/` |
| `Group Overexpression Spots A.csv` … `F.csv` (LM modules A–F) | 01, 08, 10 | Ashekyan et al. 2023, Cancers 15:3835 | `data/csv/` |
| `SE_consensus_markers.rds`, `SE_CellStates.rds`, `41586_2026_10452_MOESM3_ESM.xlsx` (spatial ecotypes SE1–SE9) | 07, 08 | Zhang et al. 2026, Nature, supplementary tables (gene lists extracted to `.rds`) | `papers/raw/` |
| `Spot Lists (1).zip` (`D-Cluster *.csv` spot lists) | 01 | not created by these scripts | `papers/` |
| `Gene_localization.csv`, `metaGenes_28x40_33x40.csv` (C800 SOM metagenes) | 06 | C800 oposSOM analysis (Konecny, Tamazyan et al. 2026) | `data/csv/` |
| `opossom.genesets.RData` (oposSOM gene-set collection) | 01, 09, 13 | oposSOM R package gene-set collection | `data/external/` |
| `GeneSetCollection_20241108 (2).xlsx` (developmental-potency gene sets) | 01 | `data/external/` |

## Objects created by the scripts

These are written by the analyses and read by later ones (all under `data/rds/`). They are not distributed because of their size (up to several GB).

| Object | Created in | Content |
|---|---|---|
| `wang_subtypes_umap.rds` | 00 (`00_build_final_object_from_geo.R`: GEO counts + `final_cell_barcodes.csv.gz`) | canonical atlas: 61,566 cells, `celltype` (7 compartments), `subtype_final` (54 cell types), UMAP |
| `wang_subtypes_umap_filtered.rds` | 00 (`filter_assigned_subtypes.R`) | 61,339 cells, 41 cell types |
| `wang_subtypes_tme_atlas_by_celltype/*.rds` | 00, 01 | per-compartment objects; `Tumor_Epithelial_annotated.rds`, `Tumor_Epithelial_cytotrace2.rds` |
| `wang_spatial_tme_subtypes.rds` | 08 (script 01) | Visium sections with SCT broad cell-type scores |
| `cellchat_deg_{pre,on}*.rds`, `cellchat_subtype_full.rds` | 05 | CellChat objects ON / PRE |
| `cellchat_d_modules/cellchat_D*.rds` | 03 | CellChat object per D-module |
| `lm_story/*.rds` | 10 | site-specific CellChat objects and the per-cell table |

## Inputs that no script in this repository creates

The scripts below read these files, but the step that wrote them is not part of the repository. Without the file, that script stops at the read step. All paths are relative to `CRC_ROOT`.

| File | Read by | Note |
|---|---|---|
| `data/scores_c800_filterred.RData`, `results/tables/lmm_bt_resp_filtered_list.csv` | `R/manuscript_figure_utils.R` (`load_signature_genes()`) | C800 signature gene lists |
| `data/rds/wang_lm_crc_origannot.rds` | 00 (script 01), 08 (script 01) | GSE225857 cells with the authors' annotation; also the reference for the spatial label transfer (08, script 01) |
| `data/rds/wang_subtypes_tme_atlas_by_celltype/Tumor_Epithelial_clustered.rds` | 01 | epithelial sub-clustering |
| `data/rds/wang_subtypes_tme_atlas_by_celltype/Fibroblasts_wang2026.rds` | 09 | fibroblast re-annotation |
| `data/csv/Metagene_OS_results.csv` | 02 (script 06) | per-metagene survival results, Konecny et al. 2026 |
| `data/csv/wang_ep_cyto2.csv` | 01 (script 13) | saved CytoTRACE2 scores |
| `results/SOM/... - Results/` | 06 (script 09), 09 (script 06) | oposSOM output folders |
| `results/infercnv/pancancer_cor/`, `results/tables/infercnv_cnv_scores_per_cell.csv` | 10 (script 04, figure 2) | inferCNV output; the inferCNV scripts are not included |
