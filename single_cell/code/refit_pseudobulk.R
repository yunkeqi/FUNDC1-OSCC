local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names=FALSE)
  arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
  arg <- gsub('~+~', ' ', sub('^--file=', '', arg), fixed=TRUE)
  candidates <- unique(c(rev(files), arg, 'refit_pseudobulk.R', 'code/refit_pseudobulk.R'))
  candidates <- candidates[basename(candidates)=='refit_pseudobulk.R' & file.exists(candidates)]
  if (!length(candidates)) stop('Source the entire refit_pseudobulk.R file or use Rscript.')
  repo <- dirname(dirname(normalizePath(candidates[1], winslash='/')))
  load_code <- function(script, env=parent.frame()) {
    source(file.path(repo,'code',script), local=env, encoding='UTF-8', echo=FALSE)
  }
  load_code('paths.R')
  load_code('analysis/refit.R')
})
