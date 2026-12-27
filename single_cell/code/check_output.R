if (opt('scope','FIG2_SCOPE')=='qc') out <- qc_out
status <- file.path(out,'05_logs','RUN_STATUS.txt')
check(file.exists(status),'No RUN_STATUS.txt for this output root')
s <- readLines(status,warn=FALSE)
check(length(s)==4L && s[1] %in% c('PASS','PARTIAL'), 'Latest run failed, is incomplete or is still running')
scope <- s[3]
expected <- opt('scope','FIG2_SCOPE','all')
check(identical(expected,scope),paste('Expected',expected,'but latest scope is',scope,'. Check with the intended --scope.'))
check(identical(s[1],if(scope=='partial') 'PARTIAL' else 'PASS'),'Invalid run scope/status')
dpi <- as.numeric(s[4])
load_code('validation.R')
plan <- read.delim(file.path(repo,'config','plots.tsv'),stringsAsFactors=FALSE)
plan <- plan[plan[[scope]]==1,]
manifest <- read.csv(file.path(out,'05_logs','export_manifest.csv'),stringsAsFactors=FALSE)
now <- inspect_plots(out,plan,dpi)
check(all(manifest$run_id==s[2]) && all(manifest$scope==scope) &&
        identical(manifest$file,now$file) && all(manifest$ok) && identical(manifest$md5,now$md5) &&
        near(now$bytes,manifest$bytes) && near(now$width_mm,manifest$width_mm) &&
        near(now$height_mm,manifest$height_mm),'Manifest differs from the current files or size plan')
if (scope!='qc') {
  tests <- read.csv(file.path(out,'05_logs','statistical_checks.csv'))
  check(nrow(tests)>0 && all(tests$ok),'Not all statistical checks passed')
  if (scope %in% c('all','supp')) {
    f <- read.csv(file.path(out,'04_source_data','S5a_epithelial_UMAP_RNA.csv'))
    check(nrow(f)==6196 && ncol(f)==16 && !anyDuplicated(f$cell),'Invalid S5a table')
  }
}
message(s[1],' | ',scope,' | ',nrow(now),' figure files | ',dpi,' dpi PNG + vector PDF')
