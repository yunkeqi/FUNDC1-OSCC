scope <- opt('scope','FIG2_SCOPE','all')
check(scope %in% c('all','partial','main','supp'),'Use all, main, supp or partial')
m <- read.delim(file.path(repo,'config','table_map.tsv'),stringsAsFactors=FALSE)
is_main <- startsWith(m$export,'Fig2')
if (scope=='main') m <- m[!startsWith(m$export,'Supp_'),]
if (scope=='supp') m <- m[!is_main | m$export=='Fig2f_all_DE_genes.csv',]
feat <- opt('features','FIG2_FEATURES')
epi <- opt('epithelial','FUNDC1_FIG2_EPITHELIAL_RDS')
rds <- FALSE
if (mode=='tables') {
  check(nzchar(tables),'Set FIG2_TABLES to the 04_source_data directory')
  files <- file.path(tables,m$export[m$export!='pair_eligibility.csv'])
  if (scope!='main') files <- c(files,file.path(tables,'S4_QC_retained_tumor_cells.csv'))
} else {
  files <- c(file.path(inputs[m$stage],'04_tables',m$input),
             file.path(TUMOR,'04_tables','Fig2_global_metadata_with_program_scores.csv'))
  global <- input_file(file.path(TUMOR,'00_objects','Fig2_global_with_program_scores.rds'))
  rds <- file.exists(global)
  if (rds || !nzchar(tables)) files <- c(files,global)
}
if (mode=='tables' || (!rds && nzchar(tables))) {
  files <- c(files,file.path(tables,'Fig2a_saved_UMAP_and_celltypes.csv'))
  if (scope!='supp') files <- c(files,file.path(tables,'Fig2b_marker_dotplot.csv'))
}
if (scope %in% c('all','supp')) {
  if (!nzchar(epi) && !nzchar(feat) && mode=='original') {
    paths <- input_file(file.path(TUMOR,'00_objects',c('Fig2_epithelial_program_scores.rds','Fig2_epithelial_processed.rds')))
    if (any(file.exists(paths)) || !nzchar(tables)) epi <- if (any(file.exists(paths))) paths[file.exists(paths)][1] else paths[1]
  }
  if (nzchar(epi) && !has_arg('features')) {
    files <- c(files,epi)
    rds <- TRUE
  } else files <- c(files,if (nzchar(feat)) feat else file.path(tables,'S5a_epithelial_UMAP_RNA.csv'))
}
files <- input_file(files)
missing <- files[!file.exists(files) | dir.exists(files) | file.size(files)==0]
if (length(missing)) stop('Missing or empty input(s):\n',paste(missing,collapse='\n'),call.=FALSE)
need(c('ggplot2','scales','ggrepel','cowplot','dplyr','tidyr',if (rds) c('Seurat','SeuratObject')))
check(!nzchar(tables) || (!inside(tables,out) && !inside(out,tables)),'Choose an output outside the table source')
message('Preflight: ',length(files),' nonempty files | ',mode,' | ',scope,' | output ',out)
