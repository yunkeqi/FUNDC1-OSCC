# Paired epithelial pseudobulk analysis

ROOT <- PAIRED
set.seed(20260427)
MIN_EPI <- 30L
MIN_PAIRS <- 3L
for (sub in c('00_objects','01_qc','02_panels','03_composite','04_tables','05_logs')) {
  dir.create(file.path(ROOT,sub), recursive=TRUE, showWarnings=FALSE)
}
logfile <- file.path(ROOT,'05_logs','paired_analysis.txt')
writeLines(c(paste('Started',Sys.time()),paste('Input MD5',unname(tools::md5sum(INPUT))),
             paste('Minimum epithelial cells per specimen',MIN_EPI),
             paste('Minimum complete pairs',MIN_PAIRS)),logfile)
logmsg <- function(...) { s <- paste(..., collapse=' '); message(s); cat(s,'\n',file=logfile,append=TRUE) }
req <- c('Seurat','SeuratObject','Matrix','dplyr','tidyr','ggplot2','edgeR','statmod')
miss <- req[!vapply(req,requireNamespace,logical(1),quietly=TRUE)]
if(length(miss)) stop('Install missing packages before running: ',paste(miss,collapse=', '))
suppressPackageStartupMessages({library(Seurat);library(dplyr);library(tidyr);library(ggplot2)})
wt <- function(x,n) write.csv(x,file.path(ROOT,'04_tables',n),row.names=FALSE,na='')
ids <- c('A1','A2','A3','B1','B2','B3')
patients <- sprintf('P%02d',seq_along(ids))
cohort <- expand.grid(tissue=c('N','T'),case=ids,KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
cohort$sample_id <- paste(cohort$case,cohort$tissue,sep='_')
cohort$patient_id <- patients[match(cohort$case,ids)]
cohort <- cohort[order(cohort$patient_id,cohort$tissue),c('sample_id','patient_id','tissue')]
rownames(cohort) <- cohort$sample_id
wt(cohort,'cohort_map.csv')
if(!file.exists(INPUT)) stop('Original RData not found: ',INPUT)
e <- new.env(parent=globalenv()); load(INPUT,envir=e)
if(!exists('sce.all.filt',envir=e,inherits=FALSE)) stop('Missing sce.all.filt')
src <- e$sce.all.filt
if(!inherits(src,'Seurat') || !'RNA'%in%Assays(src)) stop('RNA Seurat object required')
DefaultAssay(src) <- 'RNA'
sm <- src@meta.data
if(!'orig.ident'%in%names(sm)) stop('Missing orig.ident')
sid <- as.character(sm$orig.ident)
if(anyNA(sid) || !all(cohort$sample_id%in%sid)) stop('Missing/invalid specimen labels')
keep <- rownames(sm)[sid%in%cohort$sample_id]
if('Two_groups'%in%names(sm)) {
  expected <- cohort[as.character(sm[keep,'orig.ident']),'tissue']
  if(!isTRUE(all(as.character(sm[keep,'Two_groups'])==expected))) stop('Two_groups conflicts with explicit paired specimen map')
}
src <- subset(src,cells=keep)
if(inherits(src[['RNA']],'Assay5')) {
  src <- SeuratObject::JoinLayers(src,assay='RNA')
  counts <- SeuratObject::LayerData(src,assay='RNA',layer='counts')
} else counts <- GetAssayData(src,assay='RNA',slot='counts')
if(nrow(counts)==0L || !setequal(colnames(counts),keep)) stop('RNA count matrix does not match specimen selection')
if(!inherits(counts,'sparseMatrix')) counts <- Matrix::Matrix(counts,sparse=TRUE)
if(!inherits(counts,'dgCMatrix')) counts <- methods::as(counts,'dgCMatrix')
if(any(!is.finite(counts@x)) || any(counts@x<0) || any(abs(counts@x-round(counts@x))>1e-8)) stop('RNA counts must be finite, nonnegative integers; do not use normalized data for pseudobulk')
if(anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) stop('Duplicate feature or cell identifiers')
md <- data.frame(orig.ident=as.character(sm[colnames(counts),'orig.ident']),row.names=colnames(counts))
md$patient_id <- cohort[md$orig.ident,'patient_id']; md$tissue <- cohort[md$orig.ident,'tissue']
md$celltype_fine_original <- as.character(Idents(src)[colnames(counts)])
if(!any(grepl('Epithel',md$celltype_fine_original,ignore.case=TRUE))) {
  if('celltype'%in%names(sm) && any(grepl('Epithel',sm[colnames(counts),'celltype'],ignore.case=TRUE))) md$celltype_fine_original <- as.character(sm[colnames(counts),'celltype'])
  else stop('Cannot identify original epithelial labels')
}
if(anyNA(md$celltype_fine_original)) stop('Missing cell labels')
fine <- md$celltype_fine_original
coarse <- rep(NA_character_,length(fine))
coarse[grepl('Epithel',fine,ignore.case=TRUE)] <- 'Epithelial'
coarse[grepl('Fibro|CAF',fine,ignore.case=TRUE)] <- 'CAF'
coarse[grepl('Macro|TAM|Dendritic|Mastoc|Mono|Myeloid',fine,ignore.case=TRUE)] <- 'TAM/Myeloid'
coarse[grepl('NK|T cell|T.cells|T/NK',fine,ignore.case=TRUE)] <- 'T/NK'
coarse[grepl('B cell|B.cells|B lineage|B.lineage|Plasma',fine,ignore.case=TRUE)] <- 'B cell'
coarse[grepl('Endothel',fine,ignore.case=TRUE)] <- 'Endothelial'
coarse[is.na(coarse)] <- 'Other'; md$celltype_coarse <- coarse
wt(as.data.frame(table(original_label=fine,coarse_label=coarse)),'celltype_mapping.csv')
md$nCount_RNA <- as.numeric(Matrix::colSums(counts));md$nFeature_RNA <- as.numeric(Matrix::colSums(counts>0))
mt <- grep('^MT[-.]',rownames(counts),ignore.case=TRUE,value=TRUE)
mt_source <- 'Unavailable'; md$percent.mt <- NA_real_
if(length(mt)) {
  mc <- Matrix::colSums(counts[mt,,drop=FALSE])
  if(any(mc>0)) { md$percent.mt <- ifelse(md$nCount_RNA>0,100*mc/md$nCount_RNA,NA_real_);mt_source <- 'Calculated from RNA counts' }
}
if(mt_source=='Unavailable') {
  for(nm in intersect(c('percent.mt','percent_mito','percent.mito'),names(sm))) {
    x <- suppressWarnings(as.numeric(as.character(sm[colnames(counts),nm])))
    if(all(is.finite(x)&x>=0&x<=100)&&any(x>0)) {md$percent.mt<-x;mt_source<-paste('Inherited metadata:',nm);break}
  }
}
logmsg('MT QC source:',mt_source)
qc <- md$nFeature_RNA>200 & md$nFeature_RNA<6000
if(mt_source!='Unavailable') qc <- qc & is.finite(md$percent.mt)&md$percent.mt<20

if (mt_source=='Unavailable') stop('MT fraction missing')
md$qc_pass <- qc
qc_summary <- md %>% group_by(orig.ident,patient_id,tissue) %>% summarise(pre_QC=n(),post_QC=sum(qc_pass),epithelial_pre=sum(celltype_coarse=='Epithelial'),epithelial_post=sum(qc_pass&celltype_coarse=='Epithelial'),.groups='drop') %>% rename(sample_id=orig.ident)
wt(qc_summary,'QC_and_epithelial_counts.csv')
logmsg('Retained cells:',sum(qc),'of',length(qc),' | retained epithelial:',sum(qc&coarse=='Epithelial'))
tumor_qc <- file.path(TUMOR,'04_tables','Fig2_tumor_sample_inclusion.csv')
if(file.exists(tumor_qc)) {
  old <- read.csv(tumor_qc)
  qcc <- qc_summary %>% filter(tissue=='T') %>% left_join(old[,c('sample_id','pre_QC','post_QC')],by='sample_id',suffix=c('_paired','_tumor')) %>% mutate(match_QC=pre_QC_paired==pre_QC_tumor & post_QC_paired==post_QC_tumor)
  wt(qcc,'T_QC_concordance.csv')
  
  if (!all(qcc$match_QC)) stop('PAIRED and TUMOR cohort mismatch')
} else stop('TUMOR tumor count table missing')
stopifnot(sum(qc)==49961L, sum(qc & coarse=='Epithelial')==12889L)
epi_ids <- rownames(md)[qc & md$celltype_coarse=='Epithelial']
if(!length(epi_ids)) stop('No retained epithelial cells')
if(!setequal(unique(md[epi_ids,'tissue']),c('N','T'))) stop('Both tissues must contain retained epithelial cells')
md <- md[epi_ids,,drop=FALSE]; counts <- counts[,epi_ids,drop=FALSE]
rm(src,sm,e,keep,sid,coarse,fine); invisible(gc())
epi <- CreateSeuratObject(counts=counts,assay='RNA',project='OSCC_paired_TN',meta.data=md,min.cells=0,min.features=0)
epi$orig.ident <- md[colnames(epi),'orig.ident']; DefaultAssay(epi)<-'RNA'
epi <- NormalizeData(epi,normalization.method='LogNormalize',scale.factor=1e4,verbose=FALSE)
qc_summary$eligible_specimen <- qc_summary$epithelial_post>=MIN_EPI
elig <- qc_summary %>% group_by(patient_id) %>% summarise(complete_pair=n()==2L&&all(eligible_specimen)&&setequal(tissue,c('N','T')),.groups='drop')
wt(left_join(qc_summary,elig,by='patient_id'),'pair_eligibility.csv')
valid_pat <- elig$patient_id[elig$complete_pair]
logmsg('Eligible complete pairs:',length(valid_pat),' | ',paste(valid_pat,collapse=', '))

sets <- list(
  Hypoxia=c('HIF1A','EPAS1','CA9','SLC2A1','VEGFA','ALDOA','LDHA','PGK1','ENO1','P4HA1','P4HA2','BNIP3','NDRG1'),
  Composite=c('FUNDC1','BNIP3','BNIP3L','HIF1A','CA9','SLC2A1','NDRG1','CALR','HSPA9','VDAC1','MFN2','ITPR3','MCU','SQSTM1','MAP1LC3B','GABARAPL1'),
  MAMs=c('FUNDC1','CALR','HSPA9','VDAC1','VDAC2','MFN2','RMDN3','VAPB','ITPR1','ITPR2','ITPR3','MCU','PACS2'),
  MQC=c('PINK1','PRKN','BNIP3','BNIP3L','FUNDC1','SQSTM1','OPTN','TBK1','MAP1LC3B','GABARAPL1','ATG5','ATG7','DNM1L','MFN1','MFN2','OPA1','TOMM20','VDAC1'),
  EMT=c('VIM','FN1','ITGA5','ITGB1','SNAI1','SNAI2','ZEB1','ZEB2','TWIST1','MMP2','MMP9','TAGLN','COL1A1','COL1A2'))
resolve <- function(g) {
  rn <- rownames(counts); m <- rn[match(toupper(g),toupper(rn))]
  ii <- which(toupper(g)=='RMDN3'&is.na(m)); if(length(ii)) m[ii] <- rn[match('PTPIP51',toupper(rn))]
  m
}
manifest <- bind_rows(lapply(names(sets),function(nm) data.frame(signature=nm,predefined_gene=sets[[nm]],matched_feature=resolve(sets[[nm]]))))
manifest$matched <- !is.na(manifest$matched_feature)
wt(manifest,'gene_signature_manifest.csv')
matched <- lapply(sets,function(g) unique(na.omit(resolve(g))))
over <- expand.grid(signature1=names(sets),signature2=names(sets),KEEP.OUT.ATTRS=FALSE)
over$shared_genes <- mapply(function(a,b) paste(intersect(matched[[a]],matched[[b]]),collapse=';'),over$signature1,over$signature2)
wt(over,'signature_overlap.csv')
for(nm in names(matched)) {
  if(length(matched[[nm]])<2L) stop('Insufficient matched features for ',nm)
  epi <- AddModuleScore(epi,features=list(matched[[nm]]),assay='RNA',name=paste0('paired_',nm,'_'),seed=20260427,nbin=24,ctrl=100)
  epi[[nm]] <- epi@meta.data[[paste0('paired_',nm,'_1')]]
  logmsg(nm,':',length(matched[[nm]]),'matched genes')
}
score_tab <- epi@meta.data %>% select(patient_id,tissue,orig.ident,all_of(names(sets))) %>% pivot_longer(all_of(names(sets)),names_to='program',values_to='score') %>% group_by(patient_id,tissue,orig.ident,program) %>% summarise(n_cells=n(),mean_score=mean(score),median_score=median(score),.groups='drop')
wt(score_tab,'TN_patient_program_scores.csv')
exact_sr <- function(x) {
  x <- x[is.finite(x) & abs(x)>1e-12]
  if(!length(x)) return(1)
  r <- rank(abs(x),ties.method='average'); obs <- abs(sum(sign(x)*r))
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),length(r))))
  mean(abs(as.numeric(signs%*%r))>=obs-1e-10)
}
wide <- score_tab %>% select(patient_id,tissue,program,mean_score) %>% pivot_wider(names_from=tissue,values_from=mean_score) %>% mutate(delta=T-N,eligible=patient_id%in%valid_pat)
wt(wide,'TN_patient_program_deltas.csv')
stat <- wide %>% group_by(program) %>% summarise(n=sum(eligible&is.finite(delta)),positive=sum(delta[eligible]>0,na.rm=TRUE),negative=sum(delta[eligible]<0,na.rm=TRUE),mean_delta=if(n>0) mean(delta[eligible],na.rm=TRUE) else NA_real_,median_delta=if(n>0) median(delta[eligible],na.rm=TRUE) else NA_real_,ci95=if(n>1) qt(.975,n-1)*sd(delta[eligible],na.rm=TRUE)/sqrt(n) else NA_real_,p=if(n>=MIN_PAIRS) exact_sr(delta[eligible]) else NA_real_,.groups='drop') %>% mutate(q_BH=p.adjust(p,method='BH',n=length(sets)),lo=mean_delta-ci95,hi=mean_delta+ci95)
wt(stat,'TN_program_stats.csv')
samples <- cohort$sample_id
sample_idx <- match(md$orig.ident,samples)
if(anyNA(sample_idx)) stop('Pseudobulk sample mapping failed')
Z <- Matrix::sparseMatrix(i=seq_len(nrow(md)),j=sample_idx,x=1,dims=c(nrow(md),length(samples)),dimnames=list(rownames(md),samples))
stopifnot(identical(rownames(md),colnames(counts)))
pb <- as.matrix(counts%*%Z)
colnames(pb)<-samples; rownames(pb)<-rownames(counts)
pmeta <- cohort[samples,,drop=FALSE]; pmeta$n_cells <- as.integer(Matrix::colSums(Z));pmeta$library_size <- colSums(pb);pmeta$eligible <- pmeta$patient_id%in%valid_pat
wt(pmeta,'pseudobulk_sample_metadata.csv')
write.csv(data.frame(gene=rownames(pb),pb,check.names=FALSE),file.path(ROOT,'04_tables','pseudobulk_raw_counts.csv'),row.names=FALSE)
saveRDS(list(counts=pb,sample_meta=pmeta),file.path(ROOT,'00_objects','pseudobulk.rds'))
fg <- resolve('FUNDC1')
if(!is.na(fg)) {
  fcount <- as.numeric(counts[fg,]);fdet <- md %>% mutate(FUNDC1_count=fcount) %>% group_by(orig.ident) %>% summarise(n_detected=sum(FUNDC1_count>0),.groups='drop') %>% rename(sample_id=orig.ident)
  f <- pmeta %>% left_join(fdet,by='sample_id') %>% mutate(n_detected=coalesce(n_detected,0L),total_FUNDC1=as.numeric(pb[fg,sample_id]),detection_pct=ifelse(n_cells>0,100*n_detected/n_cells,NA_real_),raw_CPM=ifelse(library_size>0,1e6*total_FUNDC1/library_size,NA_real_))
  wt(f,'FUNDC1_TN_detection_and_CPM.csv')
  fw <- f %>% select(patient_id,tissue,n_detected,total_FUNDC1,detection_pct,raw_CPM) %>% pivot_wider(names_from=tissue,values_from=c(n_detected,total_FUNDC1,detection_pct,raw_CPM)) %>% mutate(delta_CPM=raw_CPM_T-raw_CPM_N,delta_detection_pct=detection_pct_T-detection_pct_N,eligible=patient_id%in%valid_pat)
  wt(fw,'FUNDC1_TN_patient_deltas.csv')
  
} else stop('FUNDC1 is absent from the RNA matrix')
load_code('analysis/de_gsea.R')
writeLines(capture.output(sessionInfo()),file.path(ROOT,'05_logs','sessionInfo.txt'))
