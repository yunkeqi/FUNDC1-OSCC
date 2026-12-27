if (scope=='all') scope <- opt('scope','FIG2_SCOPE','all')
check(scope %in% c('all','main','supp','partial','qc'),'Unknown scope')
draw_main <- scope %in% c('main','all','partial')
draw_supp <- scope %in% c('supp','all','partial')
draw_features <- draw_supp && scope!='partial'
dpi <- as.numeric(opt('dpi','FIG2_DPI','600'))
check(is.finite(dpi) && dpi>=72 && dpi<=1200 && dpi==as.integer(dpi),'DPI must be 72-1200')
if (scope=='qc') out <- qc_out
check(!any(vapply(inputs,function(x) inside(out,x) || inside(x,out),logical(1))), 'Keep input and output directories separate')
check(!inside(repo,out) && !inside(out,file.path(repo,'code')), 'Choose an output directory distinct from the source code')
if (nzchar(tables)) {
  check(dir.exists(tables),'FIG2_TABLES directory missing')
  check(!inside(out,tables) && !inside(tables,out),'Choose a separate --out for replay. Never overwrite the source tables.')
}
if (scope!='qc' && mode=='tables') check(nzchar(tables),'Provide --tables=/path/to/04_source_data for replay')
if (scope!='qc' && mode=='original') check(all(dir.exists(file.path(inputs,'04_tables'))),
                                           paste('Set FIG2_ROOT to the parent of tumor, patient and paired data. Missing:',paste(inputs[!dir.exists(file.path(inputs,'04_tables'))],collapse=', ')))
need(c('ggplot2','scales','tidyr','dplyr','cowplot','ggrepel'))
suppressPackageStartupMessages({
  library(ggplot2);library(scales);library(tidyr);library(dplyr);library(cowplot);library(ggrepel)
})
set.seed(20260427)
load_code('style.R')
load_code('signed_rank.R')
load_code('validation.R')
load_code('io.R')
execute <- function() {
  init_output()
  on.exit({
    unlink(ROOT,recursive=TRUE)
    if (!isTRUE(state$complete)) writeLines(c('FAILED',run_id,scope),status_file)
  },add=TRUE)
  logmsg('Scope',scope,'mode',mode,'PNG dpi',dpi)
  if (scope=='qc') {
    load_code('qc_only.R')
  } else {
    load_code('plot_data.R')
    if (draw_main) load_code('main_panels.R')
    if (draw_supp) load_code('supp_panels.R')
    load_code('audit.R')
  }
  commit_output()
}
execute()
