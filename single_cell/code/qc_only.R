qfile <- if (nzchar(tables)) file.path(tables,'S4_QC_retained_tumor_cells.csv') else
  file.path(TUMOR,'04_tables','Fig2_global_metadata_with_program_scores.csv')
qfile <- input_file(qfile)
if (file.exists(qfile)) {
  qm <- get_csv(qfile)
} else if (!nzchar(tables)) {
  previous <- file.path(opt('out','FIG2_OUT',file.path(base,'Figure2_scRNA_results')),
                        '04_source_data','S4_QC_retained_tumor_cells.csv')
  if (file.exists(previous)) qm <- get_csv(previous) else {
    need('Seurat')
    ob <- readRDS(remember(input_file(file.path(TUMOR,'00_objects','Fig2_global_with_program_scores.rds'))))
    qm <- ob[[]]; qm$cell <- rownames(qm)
    rm(ob)
  }
} else stop('Missing QC table: ',qfile)
qm$patient_id <- factor(qm$patient_id,levels=patients)
check_qc(qm)
load_code('qc.R')
plots <- list(S4a=pS4a,S4b=pS4b,S4c=pS4c)
for (k in names(plots)) save_plot(plots[[k]],k,65,65,'')
