epi_cells <- md$cell[md$celltype_coarse=='Epithelial']
feat_name <- 'S5a_epithelial_UMAP_RNA.csv'
ft_path <- opt('features','FIG2_FEATURES',if(nzchar(tables)) file.path(tables,feat_name) else '')
epi_path <- opt('epithelial','FUNDC1_FIG2_EPITHELIAL_RDS','')
if (!nzchar(epi_path) && !nzchar(Sys.getenv('FIG2_FEATURES')) && !has_arg('features') && mode!='tables') {
  options_epi <- input_file(file.path(TUMOR,'00_objects',c('Fig2_epithelial_program_scores.rds','Fig2_epithelial_processed.rds')))
  if (any(file.exists(options_epi))) epi_path <- options_epi[file.exists(options_epi)][1]
}
if (nzchar(epi_path) && !has_arg('features')) {
  need('Seurat')
  epi <- readRDS(remember(epi_path))
  check(inherits(epi,'Seurat') && setequal(colnames(epi),epi_cells) && 'umap' %in% names(epi@reductions),'Epithelial RDS must contain exactly the 6196 tumor epithelial cells and saved UMAP')
  check(all(genesS5 %in% rownames(epi[['RNA']])),'Missing S5 feature genes in saved epithelial RNA assay')
  
  u <- Seurat::Embeddings(epi,'umap')
  check(ncol(u)==2L && setequal(rownames(u),epi_cells), 'Invalid epithelial UMAP')
  assay <- epi[['RNA']]
  if (inherits(assay,'Assay5')) {
    layers <- grep('^data($|[.])',SeuratObject::Layers(assay),value=TRUE)
    check(length(layers)>0,'Normalized RNA data layer required')
    if (length(layers)>1) assay <- SeuratObject::JoinLayers(assay,layers='data',new='data')
    expmat <- SeuratObject::LayerData(assay,layer=if (length(layers)>1) 'data' else layers[1])
  } else {
    expmat <- SeuratObject::GetAssayData(assay,slot='data')
  }
  check(setequal(colnames(expmat),epi_cells) && all(genesS5 %in% rownames(expmat)), 'Normalized RNA data incomplete')
  ft <- data.frame(cell=rownames(u),UMAP1=u[,1],UMAP2=u[,2],
                   t(as.matrix(expmat[genesS5,rownames(u),drop=FALSE])),check.names=FALSE)
  rm(epi,assay,expmat,u); invisible(gc())
} else {
  check(nzchar(ft_path) && file.exists(ft_path),
        paste('S5A requires the saved epithelial RDS under TUMOR/00_objects or FIG2_FEATURES =',feat_name,
              'Use run_all.R --scope=partial for a deliberately incomplete run.'))
  ft <- get_csv(ft_path)
}
fc <- c('UMAP1','UMAP2',genesS5)
check(nrow(ft)==6196 && !anyDuplicated(ft$cell) && setequal(ft$cell,epi_cells) &&
        all(fc %in% names(ft)) && all(is.finite(as.matrix(ft[,fc]))) &&
        all(as.matrix(ft[,genesS5])>=0), 'Wrong epithelial membership, gene set or expression')
write_tab(ft[,c('cell',fc)],feat_name)
feature_parts <- setNames(lapply(genesS5,function(gene) {
  z <- ft[order(ft[[gene]]),]
  ggplot(z,aes(UMAP1,UMAP2,colour=.data[[gene]])) + geom_point(size=.35) +
    scale_colour_gradientn(colours=c('#D5E1E5','#AFC9C4','#D9C88D','#D79D65','#B96547','#8A3C36'),limits=c(0,5),breaks=0:5,oob=scales::squish,name=NULL)+
    labs(title=gene,x=NULL,y=NULL)+th+theme(axis.text=element_blank(),axis.ticks=element_blank(),axis.line=element_blank(),legend.position='right')
}),genesS5)
