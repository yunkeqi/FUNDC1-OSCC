(function(){
  a <- commandArgs(trailingOnly=TRUE)
  if (!length(a)) stop("Supply the main variant path and, optionally, the supplementary variant path.")
  me <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
  here <- dirname(normalizePath(gsub("~+~"," ",me,fixed=TRUE),mustWork=TRUE))
  m <- normalizePath(a[1],mustWork=TRUE)
  s <- if (length(a)>=2L) normalizePath(a[2],mustWork=TRUE) else NULL
  fmt <- if (length(a)>=3L) strsplit(a[3],",",fixed=TRUE)[[1]] else NULL
  dpi <- if (length(a)>=4L) as.numeric(a[4]) else NULL
  boot <- if (length(a)>=5L) as.integer(a[5]) else NULL
  block <- if (length(a)>=6L) as.numeric(a[6]) else NULL
  read <- function(root,f,part="tables") read.csv(file.path(root,part,f),check.names=FALSE,stringsAsFactors=FALSE)
  main <- function(f) read(m,f)
  supp <- function(f) read(s,f)
  dims <- rbind(
    Figure1B_hypoxia_maps=c(9.4,4.8), Figure1C_spatial_maps=c(8.8,8.4),
    Figure1D_correlation=c(6.4,5.2), Figure1E_volcano=c(7.4,7.2),
    Figure1F_section_forest=c(8.6,7), Figure1_full=c(14,18),
    FigS1A_spatial_spots_per_sample=c(5.6,3.8), FigS1B_detected_genes=c(5.6,3.8),
    FigS1C_UMI_counts=c(5.6,3.8), FigS1D_detected_genes_vs_UMI_counts=c(5.6,3.8),
    FigS1_ST_QC_overview=c(10.8,8.2),
    FigS2A_hypoxia_gene_maps=c(10.8,3.4), FigS2B_MAMs_gene_maps=c(12.8,3.4),
    FigS2C_MQC_mitophagy_gene_maps=c(10,6.2), FigS2D_mito_dynamics_gene_maps=c(12.8,3.4),
    FigS2_extended_spatial_gene_maps_combined=c(13.5,17),
    FigS3A_core_threshold_definition=c(10.8,4), FigS3B_core_vs_noncore_boxplot_Top15=c(10.8,8.8),
    FigS3C_robustness_deltaZ_summary=c(8.6,6.4), FigS3D_sample_level_deltaZ_dotplot=c(11.5,8.6),
    FigS3E_per_sample_correlation=c(10.6,5.8), FigS3F_enrichment=c(8.6,7),
    FigS3G_BNIP3L_sensitivity=c(8.6,7), FigS3_hypoxic_core_robustness_combined=c(13.5,34))
  small <- function(x,y,tol=1e-7) {
    stopifnot(length(x)>0L,length(x)==length(y),all(is.finite(x)),all(is.finite(y)),max(abs(x-y))<=tol)
  }
  manifest <- function(path, idx) {
    meta <- readLines(file.path(path,"logs","run_all.txt"),warn=FALSE)
    stopifnot("Status OK" %in% meta,"Scope all" %in% meta)
    mm <- read(path,"manifest_all.csv","logs")
    formats <- unique(mm$format)
    if (!is.null(fmt)) stopifnot(setequal(formats,fmt))
    res <- as.numeric(sub("^PNG resolution ","",grep("^PNG resolution ",meta,value=TRUE)))
    stopifnot(length(res)==1L,is.finite(res),is.null(dpi) || dpi==res)
    stopifnot(nrow(mm)==length(idx)*length(formats),all(mm$written),!anyDuplicated(mm$file),
              all(formats %in% c("pdf","png")),all(mm$bytes>0))
    for(ext in formats) stopifnot(setequal(mm$stem[mm$format==ext],rownames(dims)[idx]))
    for(i in seq_len(nrow(mm))) {
      t <- mm[i,]
      f <- file.path(path,t$file)
      stopifnot(file.exists(f),file.size(f)==t$bytes,basename(f)==paste0(t$stem,".",t$format))
      if(t$format=="png") {
        h <- readBin(f,"raw",24L)
        stopifnot(identical(h[1:8],as.raw(c(137,80,78,71,13,10,26,10))))
        px <- readBin(h[17:24],"integer",n=2L,size=4L,endian="big")
        if(any(abs(px-dims[t$stem,]*res)>1)) stop("Unexpected pixel size: ",basename(f))
      } else stopifnot(identical(readBin(f,"raw",5L),charToRaw("%PDF-")))
    }
    mm
  }
  x <- manifest(m,1:6)
  key <- main("ST15_patient_key.csv")
  labels <- paste0("P",1:7)
  ids <- c("PR1A","PR4A","PR3A","pCR6A","pCR7A","pCR8A","pCR9A")
  sizes <- c(4634L,2020L,3174L,1908L,4111L,2602L,1399L)
  stopifnot(identical(labels,key$patient),identical(key$section,ids),
            identical(key$n_spots,sizes),all(key$timepoint=="pre"))
  maps <- main("Figure1_map_sections.csv")
  b <- main("Figure1B_scale_limits.csv")
  cc <- main("Figure1C_scale_limits.csv")
  stopifnot(identical(maps$panel,c("B","B","C")),identical(maps$patient,c("P2","P3","P1")),
            identical(maps$section,ids[c(2,3,1)]),all(maps$timepoint=="pre"),
            identical(b$patient,labels[2:3]),nrow(cc)==4L,all(cc$patient=="P1"),
            all(b$upper>b$lower),all(cc$upper>cc$lower))
  if(all(b$scale=="shared")) stopifnot(diff(b$lower)==0,diff(b$upper)==0)
  asg <- main("Figure1E_DE_group_assignment.csv")
  stopifnot(nrow(asg)==sum(sizes),!anyDuplicated(asg$cell),all(asg$timepoint=="pre"),
            all(asg$patient==labels[match(asg$TPA_sample,ids)]),
            identical(as.integer(table(factor(asg$patient,levels=labels))),sizes),
            all(asg$Fig1_DE_group %in% c("HypoxicCore","NonHypoxic")))
  d <- main("Figure1D_spearman.csv")
  dd <- main("Figure1D_displayed_spots.csv")
  f <- main("Figure1F_section_forest.csv")
  stopifnot(identical(d$patient,c(labels,"Pooled")),identical(d$n,c(sizes,sum(sizes))),
            nrow(dd)==4000L,!anyDuplicated(dd$cell),all(dd$cell %in% asg$cell),
            identical(f$section,ids),identical(f$patient,labels),identical(f$n_spots,sizes),
            all(f$lower95>=-1 & f$lower95<=f$upper95 & f$upper95<=1),
            all(f$resampling=="spatial_block"),all(f$n_blocks>=10),all(f$replicates>=200L),
            identical(f$seed,12300L+c(1L,3L,2L,4:7)))
  if(!is.null(boot)) stopifnot(all(f$replicates==boot))
  if(!is.null(block)) stopifnot(all(abs(f$block_side_in_spacings-block)<1e-9))
  small(f$rho,d$rho[1:7])
  small(dd$hypoxia,asg$HypoxiaScore_auto[match(dd$cell,asg$cell)])
  small(dd$module,asg$FUNDC1MQC_manual_score[match(dd$cell,asg$cell)])
  deg <- main("Figure1E_hypoxic_core_vs_noncore_DEG.csv")
  stopifnot(nrow(deg)==15144L,!anyDuplicated(deg$gene),all(is.finite(deg$avg_log2FC)),
            all(deg$assay=="Spatial"),all(deg$p_val_adj>=0 & deg$p_val_adj<=1))
  verdict <- ifelse(deg$p_val_adj<.05 & abs(deg$avg_log2FC)>=.15,
                    ifelse(deg$avg_log2FC>0,"Up","Down"),"NS")
  stopifnot(identical(verdict,deg$status))
  cat("PASS | Main |",nrow(x),"files |",nrow(asg),"spots |",sum(verdict=="Up"),"higher |",
      sum(verdict=="Down"),"lower | pooled rho",format(d$rho[8],digits=6),"\n")
  if(is.null(s)) return(invisible(TRUE))
  y <- manifest(s,7:24)
  stopifnot(setequal(x$format,y$format))
  exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  code <- system2(exe,c("--vanilla",shQuote(file.path(here,"check_run.R")),shQuote(s)))
  if (code!=0L) stop("Supplementary file validation failed.")
  stopifnot(identical(key,supp("ST15_patient_key.csv")))
  z <- supp("FigS3_scores_by_spot.csv")
  k <- match(asg$cell,z$spot_id)
  stopifnot(!anyNA(k),all(asg$patient==z$patient[k]),all(asg$TPA_sample==z$sample_plot[k]))
  small(asg$HypoxiaScore_auto,z[["Hypoxia score"]][k])
  small(asg$FUNDC1MQC_manual_score,z[["FUNDC1-MAMs-MQC score"]][k])
  core <- supp("FigS3_hypoxic_core_definition_by_threshold.csv")
  core <- core[core$threshold_label=="Top15%",]
  stopifnot(all((asg$Fig1_DE_group=="HypoxicCore")==core$hypoxic_core[match(asg$cell,core$spot_id)]))
  co <- supp("FigS2_P1_coordinates.csv")
  stopifnot(setequal(co$cell,asg$cell[asg$patient=="P1"]))
  lim <- supp("FigS2_genes_displayed.csv")
  joint <- c("FUNDC1","CA9")
  for(field in c("lower","upper")) small(cc[[field]][match(joint,cc$feature)],lim[[field]][match(joint,lim$gene)])
  se <- supp("FigS3_per_sample_spearman_correlation.csv")
  se <- se[se$feature_label=="FUNDC1-MAMs-MQC score",]
  small(f$rho,se$rho[match(f$patient,se$patient)])
  sn <- "FigS3G_BNIP3L_sensitivity.csv"
  sg <- supp(sn)
  stopifnot(identical(main(sn),sg))
  small(d$rho,sg$rho_original)
  rank <- supp("FigS3F_ranks.csv")
  stopifnot(setequal(rank$gene,deg$gene),!anyDuplicated(rank$gene),all(diff(rank$score)<=0))
  small(rank$score,deg$z_score[match(rank$gene,deg$gene)],2e-7)
  cat("PASS | Main + supplements |",nrow(x)+nrow(y),"files | identical study cohort, scores, core labels, DE ranking and BNIP3L estimates\n")
})()
