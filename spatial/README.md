# Spatial transcriptomics

HRA007551. The analysis includes seven pretreatment sections and 19,848 spots. The input root contains `objects/FigS3_spatial_object_with_scores.rds` with the registered Spatial assay, section metadata, tissue images and coordinates.

| Panels | Script |
| --- | --- |
| Figure 1B–F | [Figure1_ST_main.R](code/Figure1_ST_main.R) |
| Supplementary Figures S1–S3 | [Figure1_ST_supplementary.R](code/Figure1_ST_supplementary.R) |

## Run from this directory

```sh
export FIG1_ROOT="/path/to/Figure1_ST"
Rscript --vanilla code/install_dependencies.R full
Rscript --vanilla code/run_all.R --mode=full --analysis=auto
```

The installer is optional if the R packages are present. The launcher runs both scripts and checks that the spot sets, scores, core labels and differential expression results agree. Results are under `results/ST15/forest/main/` and `results/ST15/forest/supplementary/`. The default formats are PDF and 600 dpi PNG.

## Input options

- `--analysis=auto` reads `tables/Figure1E_hypoxic_core_vs_noncore_DEG.csv` when available and otherwise computes differential expression. Enrichment uses the corresponding ranked statistics.
- `--analysis=recompute` uses the Spatial assay and [the tested feature list](config/ST15_features.txt). This list contains 15,144 gene identifiers.
- `--analysis=archive` uses the saved differential table and `tables/Figure1F_GSEA_results.csv`. The enrichment panel is S3F.
- `--mode=tables` uses complete per-spot exports, including expression, scores, coordinates and BNIP3L values. Spatial gene maps require the expression data for each spot.

The hypoxic core is defined within each section at the top 15% of hypoxia scores. The sensitivity analyses cover alternative cutoffs and exclusion of BNIP3L. Figure 1F reports section-specific Spearman correlations with spatial block bootstrap intervals. The default settings are 2,000 resamples and a block side of five spot spacings.
