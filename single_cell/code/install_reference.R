local({
  args <- commandArgs(trailingOnly=TRUE)
  val <- grep('^--lib=',args,value=TRUE)
  lib <- if (length(val)) sub('^--lib=','',val[1]) else Sys.getenv('FIG2_REF_LIB')
  if (!nzchar(lib)) stop('Pass --lib=PATH to a new project-specific library')
  if (dir.exists(lib) && length(list.files(lib,all.files=TRUE,no..=TRUE))) stop('Select an empty library')
  dir.create(lib,recursive=TRUE,showWarnings=FALSE)
  stopifnot(dir.exists(lib))
  lib <- normalizePath(lib,winslash='/')
  if (lib %in% normalizePath(.libPaths(),winslash='/')) stop('Use a separate, empty library')
  Sys.setenv(R_LIBS=paste(c(lib,.libPaths()),collapse=.Platform$path.sep))
  .libPaths(c(lib,.libPaths()))
  pkgs <- c(statmod='1.4.37',locfit='1.5-9.6',limma='3.52.2',edgeR='4.0.16',fgsea='1.28.0')
  files <- paste0(names(pkgs),'_',pkgs,'.tar.gz')
  md5 <- c('9e233f263d941b3d1270142d49ab651d',
           'bb440670e3f7b4dbe912cb42526a1d83',
           '932962c68fa03be436b672bdef373540',
           '8fb1c6c67e29d299c991d16d0f6c5f5b',
           '53b8ab8a13390a0920bc13eeba3aa1b8')
  sources <- c('https://cran.r-project.org/src/contrib/Archive/statmod/',
               'https://cran.r-project.org/src/contrib/Archive/locfit/',
               'https://bioconductor.org/packages/3.15/bioc/src/contrib/Archive/limma/',
               rep('https://bioconductor.org/packages/3.18/bioc/src/contrib/',2))
  cache <- Sys.getenv('FIG2_PACKAGE_CACHE',tempdir())
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  options(timeout=max(300,getOption('timeout')))
  for (j in seq_along(pkgs)) {
    path <- file.path(cache,files[j])
    if (!file.exists(path)) download.file(paste0(sources[j],files[j]),path,mode='wb')
    if (unname(tools::md5sum(path))!=md5[j]) stop('Source archive checksum differs: ',files[j])
    install.packages(path,repos=NULL,type='source',lib=lib)
    if (packageVersion(names(pkgs)[j],lib.loc=lib)!=package_version(pkgs[j])) stop('Incorrect version installed')
  }
  message('Use --lib=',lib,' --strict=1 in a fresh Rscript refit or rebuild.')
})
