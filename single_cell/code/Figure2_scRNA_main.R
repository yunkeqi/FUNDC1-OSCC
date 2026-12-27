# Figure 2 | Single-cell RNA-seq | HRA011848

local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names=FALSE)
  arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
  arg <- gsub('~+~', ' ', sub('^--file=', '', arg), fixed=TRUE)
  candidates <- unique(c(rev(files), arg, 'Figure2_scRNA_main.R', 'code/Figure2_scRNA_main.R'))
  candidates <- candidates[basename(candidates)=='Figure2_scRNA_main.R' & file.exists(candidates)]
  if (!length(candidates)) stop('Source the entire Figure2_scRNA_main.R file or use Rscript.')
  repo <- dirname(dirname(normalizePath(candidates[1], winslash='/')))
  load_code <- function(script, env=parent.frame()) {
    source(file.path(repo,'code',script), local=env, encoding='UTF-8', echo=FALSE)
  }
  load_code('paths.R')
  scope <- 'main'
  load_code('render.R')
})
