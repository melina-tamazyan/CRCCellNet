## Seeds set by the scripts

These are the seeds the original runs used; they are unchanged. In every script the seed is set before the first random step.

| Script | Seed | Random steps |
|---|---|---|
| `00_preprocessing_annotation/scripts/02_run_umap_wang_subtypes_tme_atlas.R` | 42 | sample() |
| `00_preprocessing_annotation/scripts/03_run_umap_wang_subtypes_tme_atlas_by_celltype.R` | 42 (function default `seed = 42L`) | sample() |
| `00_preprocessing_annotation/scripts/07_test_harmony_integration.R` | 42 | Harmony |
| `01_fig1_lm_atlas_modules_A-F_epithelial_states/scripts/05_celltype_abundance_reliability.R` | 1 | replicate(), sample() |
| `01_fig1_lm_atlas_modules_A-F_epithelial_states/scripts/08_analyze_tumor_epithelial_clusters.R` | 42 | sample() |
| `03_fig5_cellchat_d_modules/scripts/01_cellchat_d_modules.R` | 42 | sample() |
| `05_fig7_cellchat_on_vs_pre/scripts/01_cellchat_deg_on_pre_comparison.R` | 42 | sample() |
| `05_fig7_cellchat_on_vs_pre/scripts/02_cellchat_deg_on_pre_subtypes.R` | 42 | sample() |
| `05_fig7_cellchat_on_vs_pre/scripts/12_cellchat_subtype_full.R` | 42 (`SEED <- 42`) | sample() |
| `08_fig10_spatial_transcriptomics/scripts/12_fcgr_spatial_proximity.R` | 1 | replicate(), sample() |
| `08_fig10_spatial_transcriptomics/scripts/14_cellchat_wang_sp.R` | 42 | CellChat permutation test |


## Random steps without a seed in the original run

These six scripts had random steps but no `set.seed()` when the published outputs were produced. The seed is unknown, so a re-run can differ slightly from the outputs in this repository. Each script carries a note at the top. No seed was added afterwards, because it would not reproduce the published results.

| Script | Random step | Effect on results |
|---|---|---|
| `00_preprocessing_annotation/scripts/01_wang_subtypes_tme_atlas.R` | 1/5 subsample of the Stanford reference per cell type before label transfer | can change a small number of cell-type labels in the atlas |
| `01_fig1_.../scripts/19_make_epithelial_supplement_figures.R` | up to 400 cells per subtype in the marker heatmap | which cells are drawn only |
| `07_fig9_spatial_ecotypes_fcgr/scripts/06_oldham_gse335831_validation.R` | Harmony integration | small changes in the integrated embedding and clusters |
| `08_fig10_spatial_transcriptomics/scripts/02_spatial_harmony_integration.R` | Harmony integration of the Visium sections | small changes in the integrated UMAP |

## Steps that are deterministic through package defaults

The remaining scripts have no random steps of their own. Random steps inside packages use fixed default seeds (checked in the installed versions, see `environment.md`):

| Function | Default seed |
|---|---|
| Seurat `AddModuleScore` (control-gene sampling) | 1 |
| Seurat `RunPCA`, `RunUMAP` | 42 |
| Seurat `FindClusters` | 0 |
| Seurat `SCTransform` | 1448145 |
| CellChat `computeCommunProb` (permutation test) | 1 |
| CytoTRACE2 `cytotrace2` | 14 |
| Monocle 3 `preprocess_cds`, `reduce_dimension`, `align_cds` | 2016 |
| Monocle 3 `cluster_cells` | 42 |
