# Single-cell RNA-seq

HRA011848. The study includes six patients with paired tumor and adjacent non-tumor specimens.

| Analysis | Script |
| --- | --- |
| Figure 2A–G | [Figure2_scRNA_main.R](code/Figure2_scRNA_main.R) |
| Supplementary Figures S4–S6 | [Figure2_scRNA_supplementary.R](code/Figure2_scRNA_supplementary.R) |
| Processing from an annotated Seurat object | [rebuild.R](code/rebuild.R) |
| Paired epithelial pseudobulk | [refit_pseudobulk.R](code/refit_pseudobulk.R) |

## Run from this directory

```sh
export FIG2_ROOT="/path/to/study"
Rscript --vanilla code/install_dependencies.R --profile=plot
Rscript --vanilla tests/check_project.R
Rscript --vanilla code/run_all.R
Rscript --vanilla tests/check_run.R
```

The optional installer checks dependencies. The input root contains `tumor/`, `patient/` and `paired/`. Each has an `04_tables/` directory. Existing stage directories can also be located by their input tables or specified with `--tumor=PATH`, `--patient=PATH` and `--paired=PATH`. The [input map](config/table_map.tsv) links analysis tables with exported source data.

Tumor inputs include the global cell metadata and the saved Seurat object with UMAP coordinates under `tumor/00_objects/`. Figure S5A requires an epithelial Seurat object containing the UMAP and normalized RNA expression, or the matching `S5a_epithelial_UMAP_RNA.csv` table. The output directory is `Figure2_scRNA_results/` unless set with `--out=PATH`. The [plot specification](config/plots.tsv) lists panel sizes.

## Table input

To render from a complete source-data export, use a separate output directory.

```sh
Rscript --vanilla code/run_all.R --tables=/path/to/04_source_data --out=/path/to/output
```

## Upstream analyses

For a full rebuild, install the `analysis` dependency profile and supply the annotated RNA count object `sce.all.filt` in an RData file. Use a fresh analysis directory. The gene membership CSV has columns `pathway` and `gene`. The [reference package versions](config/reference_versions.tsv) identify the statistical environment.

```sh
Rscript --vanilla code/rebuild.R --root=/path/to/new_analysis --input=/path/to/sce.all.filt.rda --gene-sets=/path/to/GSEA_gene_sets.csv
Rscript --vanilla code/run_all.R --root=/path/to/new_analysis
```

To refit the paired edgeR model and enrichment analysis from aggregate counts, use the `refit` dependency profile. Provide the original membership table in `paired/04_tables/` or specify `--gene-sets=FILE`.

```sh
Rscript --vanilla code/refit_pseudobulk.R --root="$FIG2_ROOT" --refit-out=/path/to/new_comparison
```
