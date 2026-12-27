# Patient-level contrasts and continuous associations

ROOT <- PATIENT
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})
set.seed(20260427)
if (normalizePath(TUMOR, mustWork=FALSE)==normalizePath(ROOT, mustWork=FALSE)) stop('PATIENT must not overwrite TUMOR')
for (d in c('02_panels','04_tables','05_logs')) dir.create(file.path(ROOT,d),recursive=TRUE,showWarnings=FALSE)
read_tab <- function(f) read.csv(input_file(file.path(TUMOR,'04_tables',f)),stringsAsFactors=FALSE,check.names=FALSE)
write_tab <- function(x,f) write.csv(x,file.path(ROOT,'04_tables',f),row.names=FALSE,na='')
patients <- sprintf('P%02d',1:6)
lineages <- c('Epithelial','CAF','TAM/Myeloid','T/NK','B cell','Endothelial')
prog <- c('Hypoxia','Composite','MAMs','MQC','EMT')
cols <- c('Hypoxia_Score_global','FUNDC1_MAMs_MQC_Score_global','MAMs_Score_global','MQC_Score_global','EMT_Score_global')
global <- read_tab('Fig2_global_metadata_with_program_scores.csv')
epi <- read_tab('Fig2_epithelial_metadata_with_scores.csv')
manifest <- read_tab('Fig2_gene_signature_manifest.csv')
check_meta <- function(x,required) {
  if (!all(required %in% names(x))) stop('Missing metadata columns: ',paste(setdiff(required,names(x)),collapse=', '))
  if (anyDuplicated(x$cell) || anyNA(x$cell)) stop('Duplicate or missing cell identifiers')
  if (!all(x$tissue=='Tumor') || !setequal(unique(x$patient_id),patients)) stop('Expected six tumor-only patients')
  if (!all(grepl('_T$',x$orig.ident))) stop('Non-tumor sample label found')
}
check_meta(global,c('cell','patient_id','tissue','orig.ident','celltype_coarse','nCount_RNA',cols))
check_meta(epi,c('cell','patient_id','tissue','orig.ident','celltype_coarse','Hypoxia_Score','nCount_RNA','epi_cluster'))
if (!all(epi$celltype_coarse=='Epithelial') || !setequal(epi$cell,global$cell[global$celltype_coarse=='Epithelial'])) stop('Epithelial membership differs from TUMOR global metadata')
if (!setequal(unique(global$celltype_coarse),lineages)) stop('Unexpected lineage labels; check tumor annotations')
if (any(!is.finite(as.matrix(global[,cols])))) stop('Non-finite global scores.')
if (nrow(global)!=28922 || nrow(epi)!=6196) warning('TUMOR counts differ from study cohort; inspect in the input data')
long <- global %>% select(cell,patient_id,celltype_coarse,all_of(cols)) %>%
  pivot_longer(all_of(cols),names_to='score_col',values_to='raw_score') %>%
  mutate(program=factor(prog[match(score_col,cols)],levels=prog),
         celltype_coarse=factor(celltype_coarse,levels=lineages)) %>%
  group_by(program) %>% mutate(z=as.numeric(scale(raw_score))) %>% ungroup()
if (any(!is.finite(long$z))) stop('A program has zero variance or invalid scores')
lineage <- long %>% group_by(patient_id,celltype_coarse,program) %>%
  summarise(n_cells=n(),mean_raw=mean(raw_score),mean_z=mean(z),pct_above_global_mean=100*mean(z>0),.groups='drop')
write_tab(lineage,'Fig2_patient_lineage_scores.csv')
pooled <- long %>% mutate(compartment=ifelse(celltype_coarse=='Epithelial','Epithelial','Other_lineages')) %>%
  group_by(patient_id,program,compartment) %>% summarise(n_cells=n(),raw=mean(raw_score),z=mean(z),.groups='drop') %>%
  pivot_wider(names_from=compartment,values_from=c(n_cells,raw,z)) %>%
  mutate(delta_raw=raw_Epithelial-raw_Other_lineages,delta_z=z_Epithelial-z_Other_lineages)
equal_other <- lineage %>% filter(celltype_coarse!='Epithelial') %>% group_by(patient_id,program) %>%
  summarise(n_lineages=n(),other_raw=mean(mean_raw),other_z=mean(mean_z),.groups='drop')
equal <- lineage %>% filter(celltype_coarse=='Epithelial') %>% inner_join(equal_other,by=c('patient_id','program')) %>%
  mutate(delta_raw=ifelse(n_lineages==5,mean_raw-other_raw,NA_real_),delta_z=ifelse(n_lineages==5,mean_z-other_z,NA_real_))
load_code('signed_rank.R')
stat_table <- function(d) d %>% group_by(program) %>% summarise(
  n=sum(is.finite(delta_raw)),positive=sum(delta_raw>0,na.rm=TRUE),
  mean_delta_raw=mean(delta_raw,na.rm=TRUE),mean_delta_z=mean(delta_z,na.rm=TRUE),
  median_delta_raw=median(delta_raw,na.rm=TRUE),
  ci95_z=if(n>1) qt(.975,n-1)*sd(delta_z,na.rm=TRUE)/sqrt(n) else NA_real_,
  p=if(n>=3) exact_signed_rank(delta_raw) else NA_real_,.groups='drop') %>%
  mutate(q_BH=p.adjust(p,method='BH',n=length(prog)))
st <- stat_table(pooled); st_equal <- stat_table(equal)
write_tab(pooled,'Fig2_G_patient_deltas.csv');write_tab(st,'Fig2_G_patient_stats.csv')
write_tab(equal,'Fig2_equal_lineage_patient_deltas.csv');write_tab(st_equal,'Fig2_equal_lineage_stats.csv')
actual_genes <- function(nm) unique(na.omit(manifest$matched_feature[manifest$signature==nm & as.logical(manifest$matched)]))
if (length(actual_genes('Hypoxia'))<2) stop('Missing actual hypoxia gene manifest')
assoc <- bind_rows(lapply(c('MAMs','MQC','EMT'),function(nm){
  shared <- intersect(actual_genes('Hypoxia'),actual_genes(nm))
  bind_rows(lapply(patients,function(pid){
    e <- epi[epi$patient_id==pid,]; x<-e$Hypoxia_Score; y<-e[[paste0(nm,'_Score')]]
    ok<-is.finite(x)&is.finite(y)
    rho<-if(sum(ok)>=30 && length(unique(x[ok]))>1 && length(unique(y[ok]))>1) cor(x[ok],y[ok],method='spearman') else NA_real_
    data.frame(patient_id=pid,program=nm,n_cells=sum(ok),rho=rho,shared_genes=paste(shared,collapse=';'))
  }))
}))
write_tab(assoc,'FigS_hypoxia_continuous_patient_rho.csv')
if (any(nzchar(assoc$shared_genes))) warning('Hypoxia and outcome signatures share actual genes: see association table')
assoc_stat <- assoc %>% group_by(program) %>% summarise(n=sum(is.finite(rho)),mean_rho=mean(rho,na.rm=TRUE),positive=sum(rho>0,na.rm=TRUE),p=if(n>=3) exact_signed_rank(rho) else NA_real_,.groups='drop') %>% mutate(q_BH=p.adjust(p,'BH',n=3))
write_tab(assoc_stat,'FigS_hypoxia_continuous_stats.csv')
rds <- input_file(file.path(TUMOR,'00_objects','Fig2_epithelial_program_scores.rds'))
count_audit <- function(){
  if (!file.exists(rds)) stop('Saved TUMOR epithelial RDS missing: ',rds)
  if (!requireNamespace('Seurat',quietly=TRUE) || !requireNamespace('Matrix',quietly=TRUE)) stop('Seurat and Matrix required for count audit')
  ob <- readRDS(rds)
  if (!inherits(ob,'Seurat')) stop('Invalid epithelial Seurat object')
  if (inherits(ob[['RNA']],'Assay5')) {
    ob <- SeuratObject::JoinLayers(ob,assay='RNA')
    mat <- SeuratObject::LayerData(ob,assay='RNA',layer='counts')
  } else mat <- SeuratObject::GetAssayData(ob,assay='RNA',slot='counts')
  if (!setequal(colnames(mat),epi$cell)) stop('Counts and TUMOR metadata cell sets disagree')
  mat <- mat[,epi$cell,drop=FALSE]
  g <- which(toupper(rownames(mat))=='FUNDC1')
  if(length(g)!=1) stop('FUNDC1 feature absent or ambiguous; inspect probe/reference annotation')
  lib <- as.numeric(Matrix::colSums(mat)); x<-as.numeric(mat[g,])
  if(any(!is.finite(lib)|lib<=0)|any(!is.finite(x)|x<0|abs(x-round(x))>1e-8)) stop('Invalid raw counts')
  if(any(abs(lib-epi$nCount_RNA)>1e-6)) stop('RNA counts disagree with TUMOR metadata library size')
  a <- epi[,c('cell','patient_id','Hypoxia_Score')]; a$FUNDC1_count<-x; a$library_count<-lib
  a$hypoxia_group<-NA_character_
  thresholds <- bind_rows(lapply(patients,function(pid){
    ii<-which(a$patient_id==pid & is.finite(a$Hypoxia_Score)); if(length(ii)<30) stop('Insufficient finite scores for ',pid)
    ix<-ii[order(-a$Hypoxia_Score[ii],a$cell[ii])]; nh<-floor(.15*length(ix)); high<-ix[seq_len(nh)]
    a$hypoxia_group[ii]<<-'Low'; a$hypoxia_group[high]<<-'High'
    data.frame(patient_id=pid,n_finite=length(ii),n_high=nh,threshold=a$Hypoxia_Score[ix[nh]],boundary_tie=a$Hypoxia_Score[ix[nh]]==a$Hypoxia_Score[ix[nh+1L]])
  }))
  write_tab(thresholds,'FUNDC1_counts_hypoxia_thresholds.csv')
  detected <- a %>% group_by(patient_id) %>% summarise(n_cells=n(),n_detected=sum(FUNDC1_count>0),detection_pct=100*n_detected/n_cells,total_FUNDC1=sum(FUNDC1_count),total_library=sum(library_count),CPM=1e6*total_FUNDC1/total_library,.groups='drop')
  write_tab(detected,'FUNDC1_raw_count_detection_by_patient.csv')
  b <- a %>% filter(!is.na(hypoxia_group)) %>% group_by(patient_id,hypoxia_group) %>% summarise(n_cells=n(),n_detected=sum(FUNDC1_count>0),detection_pct=100*n_detected/n_cells,total_FUNDC1=sum(FUNDC1_count),total_library=sum(library_count),CPM=1e6*total_FUNDC1/total_library,.groups='drop')
  write_tab(b,'FUNDC1_pseudobulk_by_hypoxia_group.csv')
  w <- b %>% select(patient_id,hypoxia_group,CPM,detection_pct,total_FUNDC1) %>% pivot_wider(names_from=hypoxia_group,values_from=c(CPM,detection_pct,total_FUNDC1)) %>% mutate(delta_CPM=CPM_High-CPM_Low,delta_detection_pct=detection_pct_High-detection_pct_Low)
  write_tab(w,'FUNDC1_pseudobulk_paired_descriptive.csv')
  TRUE
}

invisible(count_audit())
writeLines(capture.output(sessionInfo()),file.path(ROOT,'05_logs','sessionInfo.txt'))
