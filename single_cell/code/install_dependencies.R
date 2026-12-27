local({
  argv <- commandArgs(trailingOnly=TRUE)
  arg <- grep('^--profile=',argv,value=TRUE)
  profile <- if(length(arg)) sub('^--profile=','',arg[1]) else Sys.getenv('FIG2_PROFILE','plot')
  if (!profile %in% c('tables','plot','analysis','refit')) stop('Unknown installation profile')
  options(repos=c(CRAN='https://cloud.r-project.org'))
  cran <- c('ggplot2','ggrepel','cowplot','dplyr','tidyr','scales','tibble')
  bioc <- character()
  if (profile %in% c('plot','analysis')) cran <- c(cran,'Matrix','SeuratObject','Seurat')
  if (profile=='refit') cran <- c('Matrix','dplyr')
  if (profile %in% c('analysis','refit')) {
    cran <- c(cran,'statmod','locfit','BiocManager')
    bioc <- c('limma','edgeR','fgsea')
  }
  if (profile=='analysis' && Sys.getenv('FIG2_USE_MSIGDBR')=='1') cran <- c(cran,'msigdbr')
  absent <- function(x) x[!vapply(x,requireNamespace,logical(1),quietly=TRUE)]
  add <- absent(cran)
  if(length(add)) install.packages(add,dependencies=NA)
  add <- absent(bioc)
  if(length(add)) BiocManager::install(add,ask=FALSE,update=FALSE)
  add <- absent(c(cran,bioc))
  if(length(add)) stop('Still missing: ',paste(add,collapse=', '))
  message('Dependencies available for ',profile,'. For a numerical refit check config/reference_versions.tsv.')
})
