args <- commandArgs(trailingOnly=TRUE)
supported <- c('root','tumor','patient','paired','out','tables','mode','features','epithelial','scope',
               'dpi','qc-out','refit-out','lib','strict','input','gene-sets','gmt')
supplied <- args[startsWith(args,'--')]
bad <- supplied[!sub('^--','',sub('=.*$','',supplied)) %in% supported | !grepl('=',supplied,fixed=TRUE)]
if (length(bad)) stop('Unexpected option(s): ',paste(bad,collapse=', '))
has_arg <- function(key) any(startsWith(args,paste0('--',key,'=')))
opt <- function(key,env,default='') {
  k <- paste0('--',key,'=')
  hit <- args[startsWith(args,k)]
  if (length(hit)>1) stop('Duplicate argument --',key)
  ans <- if (length(hit)) substring(hit,nchar(k)+1L) else Sys.getenv(env)
  if (!nzchar(ans)) default else ans
}
check <- function(ok,msg) if (!isTRUE(ok)) stop(msg,call.=FALSE)
near <- function(a,b,tol=1e-7) length(a)>0 && length(a)==length(b) &&
  all(is.finite(a)) && all(is.finite(b)) && all(abs(a-b)<tol)
need <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if (length(miss)) stop('Missing R packages: ',paste(miss,collapse=', '),
                         '. See code/install_dependencies.R',call.=FALSE)
}
canon <- function(p) {
  p <- path.expand(p)
  if (file.exists(p)) return(normalizePath(p,winslash='/',mustWork=TRUE))
  if (dirname(p)==p) stop('Cannot resolve path ',p)
  file.path(canon(dirname(p)),basename(p))
}
inside <- function(x,y) startsWith(paste0(canon(x),'/'),paste0(canon(y),'/'))

# Resolve stage directories and input tables by their contents.
file_key <- function(x) {
  x <- sub('^Fig2V[[:digit:]]+_', 'Fig2_',x)
  x <- gsub('(^|_)V[[:digit:]]+_', '\\1',x)
  x <- sub('^[[:upper:]]{2,}_(cohort_counts|QC_concordance|pair_eligibility)[.]csv$', '\\1.csv',x)
  x <- sub('^T_QC_vs_.*[.]csv$', 'T_QC_concordance.csv',x)
  x <- sub('_(scores|processed)_[[:upper:]]{3}([.](rds|csv))$','_\\1\\2',x)
  x
}
input_file <- function(paths) {
  vapply(paths,function(p) {
    if(file.exists(p) || !dir.exists(dirname(p))) return(p)
    candidates <- list.files(dirname(p))
    hit <- candidates[file_key(candidates)==file_key(basename(p))]
    if(length(hit)>1L) stop('Ambiguous input for ',p,'. Select one input directory.')
    if(length(hit)==1L) file.path(dirname(p),hit) else p
  },character(1),USE.NAMES=FALSE)
}
signatures <- c(tumor='Fig2_global_metadata_with_program_scores.csv',
                patient='Fig2_patient_lineage_scores.csv',paired='QC_and_epithelial_counts.csv')
stage_folders <- function(parent) {
  if(!dir.exists(parent)) return(character())
  d <- list.dirs(parent,recursive=FALSE,full.names=TRUE)
  d[dir.exists(file.path(d,'04_tables'))]
}
base <- opt('root','FIG2_ROOT')
if (!nzchar(base)) {
  candidates <- unique(c(getwd(),dirname(getwd()),repo,dirname(repo)))
  found <- candidates[vapply(candidates,function(z)
    dir.exists(file.path(z,'tumor','04_tables')) ||
      any(file.exists(input_file(file.path(stage_folders(z),'04_tables',signatures[['tumor']])))),
    logical(1))]
  base <- if(length(found)) found[1L] else repo
}
base <- canon(base)
locate_stage <- function(stage) {
  explicit <- opt(stage,paste0('FIG2_',toupper(stage)))
  if(nzchar(explicit)) return(canon(explicit))
  standard <- file.path(base,stage)
  if(dir.exists(standard)) return(canon(standard))
  dirs <- stage_folders(base)
  found <- dirs[file.exists(input_file(file.path(dirs,'04_tables',signatures[[stage]])))]
  if(length(found)>1L) stop('Multiple matching folders. Specify --',stage,'=PATH.')
  if(length(found)==1L) canon(found[1L]) else canon(standard)
}
inputs <- vapply(names(signatures),locate_stage,character(1))
TUMOR <- inputs[['tumor']]
PATIENT <- inputs[['patient']]
PAIRED <- inputs[['paired']]
out <- canon(opt('out','FIG2_OUT',file.path(base,'Figure2_scRNA_results')))
tables <- opt('tables','FIG2_TABLES')
if(nzchar(tables)) tables <- canon(tables)
mode <- opt('mode','FIG2_MODE',if(nzchar(tables)) 'tables' else 'original')
check(mode %in% c('original','tables'),'Use --mode=original or --mode=tables')
qc_out <- canon(opt('qc-out','FIG2_QC_OUT',file.path(base,'Supplementary_Fig4_QC')))
