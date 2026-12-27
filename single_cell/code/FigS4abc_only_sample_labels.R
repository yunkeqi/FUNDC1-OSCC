local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names=FALSE)
  arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
  arg <- gsub('~+~', ' ', sub('^--file=', '', arg), fixed=TRUE)
  candidates <- unique(c(rev(files), arg, 'FigS4abc_only_sample_labels.R', 'code/FigS4abc_only_sample_labels.R'))
  candidates <- candidates[basename(candidates)=='FigS4abc_only_sample_labels.R' & file.exists(candidates)]
  if (!length(candidates)) stop('Source the entire FigS4abc_only_sample_labels.R file or use Rscript.')
  repo <- dirname(dirname(normalizePath(candidates[1], winslash='/')))
  load_code <- function(script, env=parent.frame()) {
    source(file.path(repo,'code',script), local=env, encoding='UTF-8', echo=FALSE)
  }
  load_code('paths.R')
  scope <- 'qc'
  load_code('render.R')
})