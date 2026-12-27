INPUT <- opt('input','FUNDC1_SCRNA_INPUT')
check(nzchar(INPUT) && file.exists(INPUT),'Set FUNDC1_SCRNA_INPUT or --input to sce.all.filt.rda.')
INPUT <- canon(INPUT)
GMT <- opt('gmt','FIG2_GMT')
gene_file <- opt('gene-sets','FIG2_GENE_SETS')
check(!nzchar(GMT) || !nzchar(gene_file),'Select one membership source, GMT or CSV')
if (nzchar(gene_file)) check(file.exists(gene_file),'Missing gene membership CSV')
if (nzchar(GMT)) check(file.exists(GMT),'Missing GMT file')
for (p in inputs) {
  check(sum(vapply(inputs,function(q) inside(p,q),logical(1)))==1L,'tumor, patient and paired data directories must be distinct and non-nested')
  check(!file.exists(p) || (dir.exists(p) && !length(list.files(p,all.files=TRUE,no..=TRUE))),
        paste('To protect the original analysis use a fresh --root. Existing stage:',p))
}
load_code('analysis/reference.R')
need(c('Seurat','SeuratObject','Matrix','dplyr','tidyr','tibble','ggplot2','edgeR','statmod','fgsea',
       if (!nzchar(gene_file) && !nzchar(GMT)) 'msigdbr'))
message('Input: ',basename(INPUT),'. Running tumor, patient and paired analyses.')
check_versions <- function() {
  pk <- c(edgeR='4.0.16',fgsea='1.28.0',Seurat='4.3.0.1')
  for (k in names(pk)) if (as.character(packageVersion(k))!=pk[[k]])
    message(k,': ',packageVersion(k),' (reference ',pk[[k]],')')
}
check_versions()
for (script in c('analysis/01_tumor.R','analysis/02_patient.R','analysis/03_paired.R')) {
  message('Running ',script)
  stage <- new.env(parent=environment())
  load_code(script,stage)
  rm(stage); invisible(gc())
}
message('Single-cell analysis completed.')
