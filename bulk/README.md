# Bulk RNA-seq

The comparison is hypoxic FUNDC1 knockdown versus hypoxic shRNA control. Each group has three independent libraries.

| Script | Panels | Output directory | Formats |
| --- | --- | --- | --- |
| [Fig6_main.R](Fig6_main.R) | Fig6B–Fig6H | `07_figures/Fig6/` | PNG and PDF |
| [FigS12_supplementary.R](FigS12_supplementary.R) | FigS12A–FigS12F | `07_figures/FigS12/` | PNG and PDF |

## Input data

Set `FIG6_ROOT` to the project containing both directories. Each script runs independently. The saved analysis uses the following files.

| Location | Required files |
| --- | --- |
| `05_deseq2/` | `DEG_all.tsv` and `vst_matrix.tsv` or the equivalent `vsd.rds` |
| `06_enrichment/` | `ego_up.rds`, `ego_dn.rds` and `gsea_hallmark.rds` |

The gene identifier is `gene`. The expression matrix contains `H_shRNA1` through `H_shRNA3` and `H_shF1` through `H_shF3`. When paired text exports are available they are checked against the result objects. All Hallmark statistics and curves use the same full GSEA object.

## Dependencies

For the saved TSV matrices, install the packages below in a compatible R and Bioconductor environment. Heatmap annotation used `org.Hs.eg.db` 3.20.0. An exported annotation map can be supplied using `--symbols=/path/to/symbol_map.tsv`.

```r
install.packages(c("BiocManager", "data.table", "ggplot2", "ggrepel",
                   "pheatmap", "matrixStats", "RColorBrewer"))
BiocManager::install(c("DOSE", "enrichplot", "AnnotationDbi", "org.Hs.eg.db"))
```

## Run from this directory

```sh
export FIG6_ROOT="/path/to/Project_FUNDC1_Hypoxia"
Rscript --vanilla Fig6_main.R --mode=saved
Rscript --vanilla FigS12_supplementary.R --mode=saved
```

Use `--check-only=1` to inspect paths or `--out=PATH` to write a separate output tree. The panel manifests are `99_logs/Fig6_manifest.tsv` and `99_logs/FigS12_manifest.tsv`. The corresponding log directories contain gene lists, expression summaries, pathway statistics, input checksums and session information. Existing same-name files are backed up before replacement.

## Reanalysis

Raw counts and enrichment require DESeq2, SummarizedExperiment, clusterProfiler, GO.db, fgsea and BiocParallel. Use readxl for Excel inputs and msigdbr if a Hallmark membership table is unavailable.

- `--mode=refit` starts from `03_data/counts_raw.tsv` or `--counts=FILE`. The table must include Ensembl gene IDs and six integer count columns. The default output is `Fig6_refit/`. Run the other script in saved mode with this new directory as its root.
- `--mode=enrich` calculates GO BP and Hallmark enrichment from the existing DESeq2 and VST tables in a separate directory, `Fig6_enrich/`. Supply `--hallmark=FILE` for a two-column TSV of all 50 human Hallmark sets with `term` and Entrez `gene` identifiers.
- Gene selection requires adjusted P < 0.05 and absolute log2 fold change > 1. Figure 6E uses 25 genes per direction. S12A uses the first 100 distinct mapped symbols ranked by adjusted P and then absolute effect size. Tables are ranked after identifier mapping.
