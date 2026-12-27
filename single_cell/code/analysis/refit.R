load_code('analysis/reference.R')
need(c('edgeR','statmod','fgsea','dplyr','Matrix'))
suppressPackageStartupMessages(library(dplyr))
folder <- file.path(PAIRED,'04_tables')
read0 <- function(f) read.csv(input_file(file.path(folder,paste0(f,'.csv'))),check.names=FALSE,stringsAsFactors=FALSE)
pmeta <- read0('pseudobulk_sample_metadata')
x <- read0('pseudobulk_raw_counts')
check(!anyDuplicated(x$gene) && setequal(names(x)[-1],pmeta$sample_id),'Raw pseudobulk sample or gene error')
pb <- as.matrix(x[,pmeta$sample_id]); rownames(pb) <- x$gene
expected <- sprintf('P%02d',match(sub('_[NT]$','',pmeta$sample_id),c('A1','A2','A3','B1','B2','B3')))
check(all(pmeta$patient_id==expected) && all(substr(pmeta$sample_id,4,4)==pmeta$tissue) &&
        setequal(pmeta$patient_id,sprintf('P%02d',1:6)) && setequal(pmeta$tissue,c('N','T')) &&
        sum(pmeta$n_cells)==12889,'Pseudobulk donor or specimen mismatch')
valid_pat <- unique(pmeta$patient_id)
fg <- 'FUNDC1'
MIN_PAIRS <- 3L
ROOT <- canon(opt('refit-out','FIG2_REFIT_OUT',file.path(out,'05_logs','paired_refit')))
check(!any(vapply(inputs,function(x) inside(ROOT,x) || inside(x,ROOT),logical(1))),'Use a separate refit output folder')
check(!dir.exists(ROOT) || !length(list.files(ROOT,all.files=TRUE,no..=TRUE)),
      'Refit destination is nonempty. Choose a fresh --refit-out folder.')
for (d in c('00_objects','04_tables','05_logs')) dir.create(file.path(ROOT,d),recursive=TRUE,showWarnings=FALSE)
logmsg <- function(...) {
  message(paste(...,collapse=' '))
  cat(paste(...,collapse=' '),'\n',file=file.path(ROOT,'05_logs','refit.log'),append=TRUE)
}
wt <- function(x,n) write.csv(x,file.path(ROOT,'04_tables',n),row.names=FALSE,na='')
write.csv(ref,file.path(ROOT,'05_logs','dependencies.csv'),row.names=FALSE)
GMT <- opt('gmt','FIG2_GMT')
gene_file <- opt('gene-sets','FIG2_GENE_SETS',if (!nzchar(GMT)) input_file(file.path(folder,'GSEA_gene_sets.csv')) else '')
check(!nzchar(GMT) || !nzchar(gene_file),'Select either CSV or GMT')
load_code('analysis/de_gsea.R')
compare <- function(old,new,id,fields,file) {
  stopifnot(!anyDuplicated(old[[id]]),!anyDuplicated(new[[id]]))
  both <- merge(old[,c(id,fields)],new[,c(id,fields)],by=id,all=TRUE,suffixes=c('_saved','_refit'))
  wt(both,file)
  matched <- TRUE
  for (field in fields) {
    a <- both[[paste0(field,'_saved')]]; b <- both[[paste0(field,'_refit')]]
    matched <- matched && near(a,b,tol=1e-7)
    if (field %in% c('FDR','padj')) matched <- matched && all((a<.05)==(b<.05))
    logmsg(field,'max absolute difference',signif(max(abs(a-b),na.rm=TRUE),5),'unmatched or missing',sum(!is.finite(a+b)))
    if (field %in% c('FDR','padj')) logmsg(field,'crossings at 0.05',sum((a<.05)!=(b<.05),na.rm=TRUE))
  }
  matched
}
de_match <- compare(read0('edgeR_T_vs_N_all_tested_genes'),de,'gene',c('logFC','PValue','FDR'),'comparison_DE.csv')
gnew <- read.csv(file.path(ROOT,'04_tables','GSEA_all_results.csv'))
gsea_match <- compare(read0('GSEA_all_results'),gnew,'pathway',c('NES','pval','padj'),'comparison_GSEA.csv')
writeLines(capture.output(sessionInfo()),file.path(ROOT,'05_logs','sessionInfo.txt'))
ok <- de_match && gsea_match
writeLines(if (ok) 'MATCH' else 'DIFFERENCES',file.path(ROOT,'05_logs','comparison_status.txt'))
logmsg(if (ok) 'MATCH' else 'DIFFERENCES', 'Comparison files in',ROOT)
if (!ok && strict=='1') stop('Refit differs from the archived analysis. See comparison files.')
