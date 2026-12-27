a_file <- file.path(tables,'Fig2a_saved_UMAP_and_celltypes.csv')
b_file <- file.path(tables,'Fig2b_marker_dotplot.csv')
if (mode=='tables') a <- get_csv(a_file)
load_code('cohort.R')
if (mode!='tables') {
  rds <- input_file(file.path(TUMOR,'00_objects','Fig2_global_with_program_scores.rds'))
  if (file.exists(rds)) {
    need(c('Seurat','SeuratObject'))
    ob <- readRDS(remember(rds))
    check(inherits(ob,'Seurat')&&setequal(colnames(ob),md$cell),'TUMOR RDS/metadata cell sets disagree')
    emb<-as.data.frame(Seurat::Embeddings(ob,'umap'))
    check(ncol(emb)==2 && setequal(rownames(emb),md$cell),'Invalid saved TUMOR UMAP')
    a<-data.frame(cell=rownames(emb),UMAP1=emb[,1],UMAP2=emb[,2],stringsAsFactors=FALSE) %>% left_join(md[,c('cell','patient_id','celltype_coarse')],by='cell')
    
    from_object <- TRUE
  } else {
    check(nzchar(tables) && file.exists(a_file),
          paste('Missing global RDS',rds,'or set FIG2_TABLES to a matching 04_source_data directory.'))
    a <- get_csv(a_file)
    from_object <- FALSE
  }
} else from_object <- FALSE
check(nrow(a)==nrow(md) && !anyDuplicated(a$cell) && setequal(a$cell,md$cell) &&
        all(is.finite(a$UMAP1)) && all(is.finite(a$UMAP2)) &&
        all(a$patient_id==md$patient_id[match(a$cell,md$cell)]) &&
        all(a$celltype_coarse==md$celltype_coarse[match(a$cell,md$cell)]), 'UMAP cells, patient mapping or lineage mismatch')
check(!anyNA(a$celltype_coarse),'Missing UMAP labels')
a$celltype_coarse<-factor(a$celltype_coarse,levels=lineages)
write_tab(a,'Fig2a_saved_UMAP_and_celltypes.csv')
set.seed(20260427); aa<-a[sample.int(nrow(a)),]

if (draw_main) {
  markers <- unlist(marker_list,use.names=FALSE)
  if (from_object) {
    markers<-unlist(marker_list,use.names=FALSE); markers<-markers[markers%in%rownames(ob[['RNA']])]
    check(length(markers)>0,'No matched marker genes')
    ob$final_lineage<-factor(md$celltype_coarse[match(colnames(ob),md$cell)],levels=lineages)
    b<-Seurat::DotPlot(ob,assay='RNA',features=markers,group.by='final_lineage',scale=TRUE)$data
    
  } else {
    b <- get_csv(b_file)
  }
  check(all(c('features.plot','id','pct.exp','avg.exp.scaled','avg.exp')%in%names(b)),'Unexpected Seurat DotPlot data format')
  b$features.plot<-factor(as.character(b$features.plot),levels=markers); b$id<-factor(as.character(b$id),levels=rev(lineages))
  
  check(nrow(b)==length(markers)*length(lineages) && !anyNA(b) && all(table(b$id,b$features.plot)==1) &&
          all(b$pct.exp>=0 & b$pct.exp<=100) && all(is.finite(b$avg.exp.scaled)), 'Incomplete or invalid marker grid')
  write_tab(b,'Fig2b_marker_dotplot.csv')
}
if (from_object) { rm(ob); invisible(gc()) }
if (draw_supp) {
  qm <- if (mode=='tables') get_csv(file.path(tables,'S4_QC_retained_tumor_cells.csv')) else md
  check(nrow(qm)==nrow(md) && setequal(qm$cell,md$cell) && !anyDuplicated(qm$cell) &&
          all(qm$patient_id==md$patient_id[match(qm$cell,md$cell)]),'S4 QC table is inconsistent with Fig. 2A')
  qm <- qm[match(a$cell,qm$cell),]
  qm$patient_id <- factor(qm$patient_id,levels=patients)
  check_qc(qm)
  load_code('qc.R')
  if (draw_features) load_code('features.R')
  if (!draw_main) {
    f <- read_tab('paired','edgeR_T_vs_N_all_tested_genes.csv',c('gene','logFC','FDR','PValue','rank_stat'))
    fun <- f[f$gene=='FUNDC1',]
    write_tab(f,'Fig2f_all_DE_genes.csv')
  }
}
