# Synthetic quality-control test

(function() {
  base <- normalizePath(".",mustWork=TRUE)
  s <- file.path(base,"code","Figure1_ST_supplementary.R")
  stopifnot(file.exists(s))
  invisible(parse(file=s))
  root <- tempfile("mixed-timepoints-")
  on.exit(unlink(root,recursive=TRUE),add=TRUE)
  dir.create(file.path(root,"tables"),recursive=TRUE)
  out <- file.path(root,"tables","FigS1_spatial_spot_QC_metadata.csv")
  n <- c(4634,2020,3174,1908,4111,2602,1399)
  pre <- rep(c("PR1A","PR4A","PR3A","pCR6A","pCR7A","pCR8A","pCR9A"),n)
  section <- c(pre,sub("A$","B",unique(pre)))
  pos <- seq_along(section)
  q <- data.frame(cell=paste0("unit_test_",pos),TPA_sample=section,
                  TPA_time=ifelse(pos<=length(pre),"pre","post"),
                  patient=c(rep(paste0("P",1:7),n),paste0("P",1:7)),
                  nCount_Spatial=2050+pos%%400,nFeature_Spatial=560+pos%%100)
  q$nCount_Spatial[q$TPA_time=="post"] <- 9000000
  set.seed(61)
  q <- q[sample.int(nrow(q)),]
  write.csv(q,out,row.names=FALSE)
  run <- function() {
    system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(s),
                                                 shQuote(paste0("--root=",root)),"--mode=tables","--scope=s1","--formats=pdf"),
            stdout=TRUE,stderr=TRUE)
  }
  y <- run()
  if(!is.null(attr(y,"status"))) stop(paste(y,collapse="\n"))
  qc <- list.files(root,pattern="^FigS1_spatial_sample_QC_summary[.]csv$",recursive=TRUE,full.names=TRUE)
  stopifnot(length(qc)==1L)
  z <- read.csv(qc)
  stopifnot(identical(z$patient,paste0("P",1:7)),all(z$n_spots==n),sum(z$n_spots)==19848,
            all(z$timepoint=="pre"),max(z$median_UMI)<2500)
  q$TPA_time[which(q$TPA_sample=="PR1A")[1]] <- "post"
  write.csv(q,out,row.names=FALSE)
  bad <- suppressWarnings(run())
  stopifnot(!is.null(attr(bad,"status")),any(grepl("TPA_time field conflicts",bad,fixed=TRUE)))
  manifest <- read.csv(file.path(dirname(dirname(qc)),"logs","manifest_s1.csv"))
  stopifnot(!any(manifest$written))
  cat("PASS | mixed-timepoint selection, P2/P3 mapping, bad time label, stale-output guard\n")
})()