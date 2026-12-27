# Single-cell RNA-seq | Figure 2 and Supplementary Figures S4–S6

local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names=FALSE)
  arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
  arg <- gsub('~+~', ' ', sub('^--file=', '', arg), fixed=TRUE)
  candidates <- unique(c(rev(files), arg, 'run_all.R', 'code/run_all.R'))
  candidates <- candidates[basename(candidates)=='run_all.R' & file.exists(candidates)]
  if (!length(candidates)) stop('Source the entire run_all.R file or use Rscript.')
  repo <- dirname(dirname(normalizePath(candidates[1], winslash='/')))
  load_code <- function(script, env=parent.frame()) {
    source(file.path(repo,'code',script), local=env, encoding='UTF-8', echo=FALSE)
  }
  load_code('paths.R')
  scope <- 'all'
  load_code('render.R')
})
