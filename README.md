# FUNDC1 and hypoxia in oral squamous cell carcinoma

R code for spatial transcriptomics, single-cell RNA sequencing and bulk RNA sequencing in oral squamous cell carcinoma (OSCC).

| Analysis | Figures | Entry point | Data |
| --- | --- | --- | --- |
| [Spatial transcriptomics](spatial/README.md) | 1B–F, S1–S3 | [run_all.R](spatial/code/run_all.R) | HRA007551 |
| [Single-cell RNA-seq](single_cell/README.md) | 2A–G, S4–S6 | [run_all.R](single_cell/code/run_all.R) | HRA011848 |
| [Bulk RNA-seq](bulk/README.md) | 6B–H, S12A–F | [Figure 6](bulk/Fig6_main.R) and [Figure S12](bulk/FigS12_supplementary.R) | Hypoxic OSCC cell libraries |

## Running the analyses

Each directory contains its own input specification, dependencies and commands. Run each workflow in a separate R session. The following commands use project directories supplied through environment variables.

```sh
Rscript --vanilla spatial/code/run_all.R --root="$FIG1_ROOT"
Rscript --vanilla single_cell/code/run_all.R --root="$FIG2_ROOT"
Rscript --vanilla bulk/Fig6_main.R --root="$FIG6_ROOT" --mode=saved
Rscript --vanilla bulk/FigS12_supplementary.R --root="$FIG6_ROOT" --mode=saved
```

## Data access

The repository contains analysis scripts, gene identifiers and configuration files. Study datasets, individual-level metadata, processed objects and licensed pathway collections must be obtained separately. Data access is subject to the conditions of the corresponding studies. The workflows start from the processed inputs described in each directory. Figures 1A and 6A are study schematics.
