(function() {
  args <- commandArgs(trailingOnly=TRUE)
  mode <- if(length(args)) args[1] else "full"
  if(!mode %in% c("full","archive","tables")) stop("Choose full, archive or tables.")
  cran <- c("ggplot2","scales","dplyr","tidyr")
  if(mode!="tables") cran <- c(cran,"Matrix","Seurat","SeuratObject")
  bioc <- if(mode=="full") c("fgsea","BiocParallel") else character()
  missing_pkgs <- function(x) x[!vapply(x,function(p) length(find.package(p,quiet=TRUE))>0L,logical(1))]
  missing_bioc <- missing_pkgs(bioc)
  missing_cran <- missing_pkgs(c(cran,if(length(missing_bioc)) "BiocManager"))
  if(!"ggplot2" %in% missing_cran && packageVersion("ggplot2")<"3.4.0")
    missing_cran <- unique(c(missing_cran,"ggplot2"))
  if(length(missing_cran)) {
    mirrors <- getOption("repos")
    repo <- unname(mirrors["CRAN"])
    if(!length(repo) || is.na(repo) || !nzchar(repo) || repo=="@CRAN@") repo <- "https://cloud.r-project.org"
    install.packages(missing_cran,repos=repo)
  }
  if(length(missing_bioc)) {
    if(!requireNamespace("BiocManager",quietly=TRUE)) stop("Install BiocManager first.")
    BiocManager::install(missing_bioc,ask=FALSE,update=FALSE)
  }
  pkgs <- c(cran,bioc)
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Packages unavailable or unable to load: ",paste(missing,collapse=", "))
  if(packageVersion("ggplot2")<"3.4.0") stop("Update ggplot2 to at least version 3.4.0.")
  if(!requireNamespace("ragg",quietly=TRUE)) message("Optional: install ragg for consistent PNG export.")
  message("Dependencies available for ",mode," mode.")
})()
