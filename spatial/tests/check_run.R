(function(){
  a <- commandArgs(trailingOnly=TRUE)
  if (!length(a)) stop("Supply the variant directory printed by the plotting script.")
  d <- normalizePath(a[[1]],mustWork=TRUE)
  scope <- if(length(a)>1L) tolower(a[[2]]) else "all"
  stopifnot(scope %in% c("all","s1","s2","s3","changed"))
  read <- function(f,part="tables") read.csv(file.path(d,part,f),check.names=FALSE,
                                             stringsAsFactors=FALSE)
  m <- read(paste0("manifest_",scope,".csv"),"logs")
  expected <- c(all=18L,s1=5L,s2=5L,s3=8L,changed=2L)[[scope]]
  stopifnot(nrow(m)>0L,all(m$written),!anyDuplicated(m$file),all(m$format%in%c("pdf","png")),
            all(table(m$format)==expected),length(unique(m$stem))==expected)
  for (i in seq_len(nrow(m))) {
    f <- file.path(d,m$file[i])
    header <- if (m$format[i]=="pdf") charToRaw("%PDF-") else as.raw(c(137,80,78,71,13,10,26,10))
    stopifnot(file.exists(f),file.size(f)==m$bytes[i],identical(readBin(f,"raw",length(header)),header))
  }
  labels <- paste0("P",1:7)
  sizes <- c(4634L,2020L,3174L,1908L,4111L,2602L,1399L)
  key <- read("ST15_patient_key.csv")
  stopifnot(identical(key$patient,labels),identical(key$n_spots,sizes),sum(sizes)==19848,
            identical(key$section,c("PR1A","PR4A","PR3A","pCR6A","pCR7A","pCR8A","pCR9A")),
            all(key$timepoint=="pre"))
  if (scope %in% c("all","s1")) {
    q <- read("FigS1_spatial_sample_QC_summary.csv")
    stopifnot(identical(q$patient,labels),identical(q$n_spots,sizes),all(q$timepoint=="pre"),
              all(is.finite(q$median_genes)),all(is.finite(q$median_UMI)))
  }
  if (scope %in% c("all","s2")) {
    g <- read("FigS2_genes_displayed.csv")
    co <- read("FigS2_P1_coordinates.csv")
    stopifnot(nrow(g)==20L,!anyDuplicated(g$gene),all(g$patient=="P1"),all(g$timepoint=="pre"),
              all(g$upper>g$lower),identical(as.integer(table(factor(g$group,levels=unique(g$group)))),c(4L,5L,6L,5L)),
              nrow(co)==4634L,!anyDuplicated(co$cell),all(co$patient=="P1"),all(co$timepoint=="pre"),
              all(is.finite(co$x)),all(is.finite(co$y)))
  }
  if (scope %in% c("all","s3","changed")) {
    gsea <- read("FigS3F_GSEA_results.csv")
    sens <- read("FigS3G_BNIP3L_sensitivity.csv")
    stopifnot(nrow(gsea)==5L,all(is.finite(gsea$NES)),!anyDuplicated(gsea$pathway),
              max(abs(p.adjust(gsea$pval,"BH")-gsea$padj))<1e-8,
              identical(sens$patient,c(labels,"Pooled")),identical(sens$n_spots,c(sizes,sum(sizes))),
              all(is.finite(sens$rho_no_BNIP3L_both)),all(is.finite(sens$rho_no_BNIP3L_module)))
  }
  if (scope %in% c("all","s3")) {
    cores <- read("FigS3_hypoxic_core_definition_by_threshold.csv")
    vals <- read("FigS3_scores_by_spot.csv")
    corrs <- read("FigS3_per_sample_spearman_correlation.csv")
    pooled <- read("FigS3_pooled_core_vs_noncore_stats.csv")
    dz <- read("FigS3_sample_level_delta_z.csv")
    stopifnot(nrow(cores)==3*19848,nrow(vals)==19848,!anyDuplicated(vals$spot_id),
              all(cores$timepoint=="pre"),all(vals$timepoint=="pre"),
              identical(as.integer(table(vals$patient)),sizes),nrow(corrs)==56L,nrow(pooled)==27L,
              nrow(dz)==189L,all(corrs$patient %in% labels),all(dz$patient %in% labels),
              max(abs(p.adjust(pooled$p_value,"BH")-pooled$p_adj))<1e-9,
              max(abs(p.adjust(corrs$p_value,"BH")-corrs$p_adj))<1e-9)
    if(scope=="all") stopifnot(setequal(co$cell,vals$spot_id[vals$patient=="P1"]))
    for (pc in c(10,15,20)) {
      one <- cores[cores$threshold_label==paste0("Top",pc,"%"),]
      stopifnot(!anyDuplicated(one$spot_id),setequal(one$spot_id,vals$spot_id))
      j <- match(one$spot_id,vals$spot_id)
      stopifnot(all(one$patient==vals$patient[j]))
      for(id in labels){
        k <- which(one$patient==id)
        x <- one$hypoxia_score[k]
        lim <- as.numeric(quantile(x,1-pc/100,type=7))
        stopifnot(all(abs(lim-one$hypoxia_cutoff[k])<1e-8))
        flag <- one$hypoxic_core[k]
        stopifnot(all(x[flag]>=lim-1e-10),all(x[!flag]<=lim+1e-10))
      }
    }
  }
  cat("PASS |",scope,"|",nrow(m),"files |",length(labels),"pretreatment sections |",sum(sizes),"spots\n")
})()
