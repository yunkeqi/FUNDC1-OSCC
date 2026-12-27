# Differential expression and gene set enrichment

run_de <- function() {
  if(length(valid_pat)<MIN_PAIRS) {logmsg('DE skipped: insufficient complete eligible pairs.');return(NULL)}
  m <- pmeta[pmeta$eligible,,drop=FALSE]
  if(any(m$library_size<=0) || any(table(m$patient_id)!=2L)) stop('Invalid pseudobulk pairing or library size')
  m$patient_id <- factor(m$patient_id);m$tissue<-factor(m$tissue,levels=c('N','T'))
  design <- model.matrix(~patient_id+tissue,data=m)
  rownames(design)<-m$sample_id
  if(qr(design)$rank<ncol(design)||nrow(design)<=ncol(design)) stop('Paired design is rank deficient or lacks residual df')
  y <- edgeR::DGEList(counts=pb[,m$sample_id,drop=FALSE],samples=m)
  keep_gene <- edgeR::filterByExpr(y,group=m$tissue,min.count=10,min.total.count=15)
  wt(data.frame(gene=rownames(y),retained=keep_gene,total_count=rowSums(y$counts)),'edgeR_gene_filter.csv')
  if(sum(keep_gene)<2L) {logmsg('DE skipped: insufficient expressed genes.');return(NULL)}
  y<-y[keep_gene,,keep.lib.sizes=FALSE]
  y<-edgeR::calcNormFactors(y,method='TMM')
  y<-edgeR::estimateDisp(y,design,robust=TRUE)
  fit<-edgeR::glmQLFit(y,design,robust=TRUE)
  test<-edgeR::glmQLFTest(fit,coef=which(colnames(design)=='tissueT'))
  tab<-edgeR::topTags(test,n=Inf,sort.by='none')$table
  tab$gene<-rownames(tab);tab<-tab[,c('gene',setdiff(names(tab),'gene'))]
  tab$rank_stat<-sign(tab$logFC)*sqrt(pmax(tab$F,0))
  wt(tab,'edgeR_T_vs_N_all_tested_genes.csv')
  wt(data.frame(sample_id=rownames(design),design,check.names=FALSE),'edgeR_design.csv')
  wt(data.frame(sample_id=colnames(y),library_size=y$samples$lib.size,norm_factor=y$samples$norm.factors),'edgeR_TMM_factors.csv')
  lcpm<-edgeR::cpm(y,log=TRUE,prior.count=2)
  write.csv(data.frame(gene=rownames(lcpm),lcpm,check.names=FALSE),file.path(ROOT,'04_tables','edgeR_logCPM.csv'),row.names=FALSE)
  target <- if(is.na(fg)) data.frame(gene='FUNDC1',status='Feature absent') else if(!fg%in%tab$gene) data.frame(gene=fg,status='Not tested: expression filter') else transform(tab[tab$gene==fg,,drop=FALSE],status='Tested in paired edgeR; genome-wide BH FDR')
  wt(target,'FUNDC1_edgeR_status.csv')
  logmsg('Paired edgeR:',nrow(m),'specimens;',length(valid_pat),'pairs;',nrow(tab),'tested genes; FDR<0.05:',sum(tab$FDR<.05,na.rm=TRUE))
  saveRDS(list(y=y,design=design,fit=fit,test=test),file.path(ROOT,'00_objects','edgeR_paired_fit.rds'))
  tab
}
focus_go <- c('GOBP_MITOPHAGY','GOBP_AUTOPHAGY_OF_MITOCHONDRION','GOBP_MITOCHONDRIAL_ORGANIZATION','GOBP_MITOCHONDRION_ORGANIZATION','GOBP_MITOCHONDRIAL_FISSION','GOBP_MITOCHONDRIAL_FUSION','GOBP_AUTOPHAGY','GOBP_RESPONSE_TO_HYPOXIA','GOBP_CELLULAR_RESPONSE_TO_HYPOXIA','GOBP_MITOCHONDRIAL_ELECTRON_TRANSPORT_NADH_TO_UBIQUINONE','GOBP_MITOCHONDRIAL_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT')
focus_h <- c('HALLMARK_HYPOXIA','HALLMARK_OXIDATIVE_PHOSPHORYLATION','HALLMARK_GLYCOLYSIS','HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION','HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY')
get_msig <- function() {
  
  if (nzchar(gene_file)) {
    if (!file.exists(gene_file)) stop('Missing PAIRED gene-set file: ',gene_file)
    gs <- read.csv(gene_file,stringsAsFactors=FALSE)
    if (!all(c('pathway','gene') %in% names(gs)) || anyNA(gs[,c('pathway','gene')]) ||
        anyDuplicated(gs[,c('pathway','gene')])) stop('Invalid gene membership table')
    logmsg('Using saved pathway memberships, MD5',unname(tools::md5sum(gene_file)))
    return(split(gs$gene,gs$pathway))
  }
  if(nzchar(GMT)) {
    if(!file.exists(GMT)) stop('FIG2_GMT not found: ',GMT)
    logmsg('GSEA source: local human MSigDB GMT',GMT,'MD5',unname(tools::md5sum(GMT)))
    return(fgsea::gmtPathways(GMT))
  }
  if(!requireNamespace('msigdbr',quietly=TRUE)) stop('Install msigdbr or supply FIG2_GMT')
  f<-msigdbr::msigdbr; modern <- 'collection'%in%names(formals(f))
  h<-if(modern) f(species='Homo sapiens',collection='H') else f(species='Homo sapiens',category='H')
  bp<-if(modern) f(species='Homo sapiens',collection='C5',subcollection='GO:BP') else f(species='Homo sapiens',category='C5',subcategory='GO:BP')
  db<-bind_rows(h,bp)
  if('db_version'%in%names(db)) logmsg('MSigDB release:',paste(unique(db$db_version),collapse=', '))
  logmsg('msigdbr version:',as.character(packageVersion('msigdbr')))
  split(as.character(db$gene_symbol),db$gs_name)
}
run_gsea <- function(tab) {
  if(is.null(tab)) {logmsg('GSEA skipped: no paired DE results.');return(invisible(NULL))}
  if(!requireNamespace('fgsea',quietly=TRUE)) {logmsg('GSEA skipped: fgsea missing. Install fgsea and rerun.');return(invisible(NULL))}
  allpw <- get_msig()
  use <- unique(c(sort(grep('^HALLMARK_',names(allpw),value=TRUE)),focus_h,focus_go))
  ranks <- tab$rank_stat;names(ranks)<-toupper(tab$gene)
  ranks<-ranks[is.finite(ranks)]
  if(anyDuplicated(names(ranks))) stop('Non-unique upper-case gene symbols in DE ranking; resolve feature IDs before GSEA')
  ranks<-ranks[order(-ranks,names(ranks))]
  wt(data.frame(gene=names(ranks),rank_stat=as.numeric(ranks)),'GSEA_ranked_genes.csv')
  pw <- setNames(lapply(use,function(k) if(k%in%names(allpw)) unique(toupper(allpw[[k]])) else character(0)),use)
  hit <- lapply(pw,intersect,y=names(ranks))
  size <- lengths(hit)
  manifest <- data.frame(pathway=use,source_present=use%in%names(allpw),n_original=lengths(pw),n_ranked=size,eligible=size>=10&size<=500,duplicate_of=NA_character_)
  eligible <- which(manifest$eligible)
  keys <- vapply(hit[eligible],function(x) paste(sort(x),collapse=';'),character(1))
  for(k in which(duplicated(keys))) {
    first <- which(keys==keys[k])[1]; manifest$eligible[eligible[k]]<-FALSE;manifest$duplicate_of[eligible[k]]<-use[eligible[first]]
  }
  wt(manifest,'GSEA_pathway_manifest.csv')
  paths <- hit[manifest$eligible]
  if(!length(paths)) {logmsg('GSEA skipped: no eligible standard pathways.');return(invisible(NULL))}
  gene_manifest<-bind_rows(lapply(names(pw),function(nm) if(length(pw[[nm]])) data.frame(pathway=nm,gene=pw[[nm]],in_rank=pw[[nm]]%in%names(ranks)) else NULL))
  wt(gene_manifest,'GSEA_gene_sets.csv')
  saveRDS(pw,file.path(ROOT,'00_objects','GSEA_gene_sets.rds'))
  set.seed(20260427)
  g <- as.data.frame(fgsea::fgseaMultilevel(pathways=paths,stats=ranks,minSize=10,maxSize=500,eps=0,nproc=1))
  g$leadingEdge<-vapply(g$leadingEdge,paste,collapse=';',FUN.VALUE=character(1))
  g$padj<-p.adjust(g$pval,'BH',n=length(paths))
  wt(g,'GSEA_all_results.csv')
  g$focus <- g$pathway%in%c(focus_h,focus_go)
  focused<-g[g$focus,,drop=FALSE]
  wt(focused,'GSEA_focus_results.csv')
  logmsg('GSEA complete:',length(paths),'eligible pathways; all results saved.')
}

stopifnot(length(valid_pat)==6, nrow(pmeta)==12, identical(colnames(pb),as.character(pmeta$sample_id)),
          all(is.finite(pb)), all(pb>=0), all(pb==round(pb)), all(colSums(pb)==pmeta$library_size),
          !anyDuplicated(rownames(pb)), !anyNA(rownames(pb)), !anyDuplicated(pmeta$sample_id),
          all(pmeta$eligible), all(table(pmeta$patient_id,pmeta$tissue)==1),all(pmeta$n_cells>=30))
de <- run_de()
if (is.null(de)) stop('No paired DE results were produced')
run_gsea(de)
if (!file.exists(file.path(ROOT,'04_tables','GSEA_all_results.csv'))) stop('GSEA did not complete')
