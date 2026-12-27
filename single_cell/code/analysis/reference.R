lib <- opt('lib','FIG2_REF_LIB')
if (nzchar(lib)) {
  check(dir.exists(lib),'Missing FIG2_REF_LIB directory')
  .libPaths(c(canon(lib),.libPaths()))
}
ref <- read.delim(file.path(repo,'config','reference_versions.tsv'),colClasses='character')
ref <- ref[ref$use %in% c('pseudobulk','enrichment'),]
need(ref$package)
ref$installed <- vapply(ref$package,function(k) as.character(packageVersion(k)),character(1))
ref$match <- package_version(ref$installed)==package_version(ref$version)
strict <- opt('strict','FIG2_STRICT','0')
check(strict %in% c('0','1'),'--strict=1 for exact statistical dependency checks, 0 for a diagnostic comparison')
if (!all(ref$match)) {
  changed <- ref[!ref$match,]
  print(changed,row.names=FALSE)
  msg <- 'Statistical packages differ from the reference. Results can change. Check config/reference_versions.tsv.'
  if (strict=='1') stop(msg) else message(msg)
}
