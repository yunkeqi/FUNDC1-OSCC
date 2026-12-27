map <- read.delim(file.path(repo,'config','table_map.tsv'),stringsAsFactors=FALSE)
plan <- read.delim(file.path(repo,'config','plots.tsv'),stringsAsFactors=FALSE)
plan <- plan[plan[[scope]]==1,]
state <- new.env(parent=emptyenv())
state$files <- state$plots <- character()
state$cache <- new.env(parent=emptyenv())
run_id <- paste(format(Sys.time(),'%Y%m%d-%H%M%S'),Sys.getpid(),sep='-')
ROOT <- file.path(out,paste0('.stage-',run_id))
status_file <- file.path(out,'05_logs','RUN_STATUS.txt')
logfile <- file.path(ROOT,'05_logs','run_log.txt')
init_output <- function() {
  dir.create(dirname(status_file),recursive=TRUE,showWarnings=FALSE)
  check(dir.exists(dirname(status_file)) && !dir.exists(ROOT),'Cannot create output or duplicate run ID')
  for (d in unique(c('05_logs','04_source_data','07_input_archive',dirname(plan$stem))))
    dir.create(file.path(ROOT,d),recursive=TRUE,showWarnings=FALSE)
  writeLines(c('RUNNING',run_id,scope),status_file)
  writeLines(c(run_id,format(Sys.time(),tz='UTC')),logfile)
}
logmsg <- function(...) {
  s <- paste(...,collapse=' ')
  message(s)
  cat(s,'\n',file=logfile,append=TRUE)
}
remember <- function(path) {
  check(file.exists(path) && !dir.exists(path) && file.size(path)>0,paste('Missing input:',path))
  path <- canon(path)
  check(!inside(path,out),paste('Move input away from the output tree:',path))
  state$files <- unique(c(state$files,path))
  path
}
get_csv <- function(path,cols=NULL) {
  path <- remember(input_file(path))
  if (!exists(path,envir=state$cache,inherits=FALSE)) {
    z <- read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
    if("match_QC" %in% names(z)) {
      for(stem in c("pre_QC","post_QC")) {
        idx <- grep(paste0("^",stem,"_V[[:digit:]]+$"),names(z))
        if(length(idx)==2L) {
          order_id <- order(as.integer(sub("^.*_V","",names(z)[idx])))
          names(z)[idx[order_id]] <- paste0(stem,c("_tumor","_paired"))
        }
      }
    }
    check(nrow(z)>0 && !anyDuplicated(names(z)),paste('Empty input or duplicate columns',path))
    state$cache[[path]] <- z
  }
  z <- state$cache[[path]]
  if (!all(cols %in% names(z))) stop(basename(path),' missing columns ',paste(setdiff(cols,names(z)),collapse=', '))
  z
}
read_tab <- function(ver,f,cols=NULL) {
  if (mode=='original') path <- file.path(inputs[[ver]],'04_tables',f) else {
    dst <- map$export[map$stage==ver & map$input==f]
    check(length(dst)==1,paste('Unmapped source table',f))
    path <- file.path(tables,dst)
  }
  get_csv(path,cols)
}
write_tab <- function(x,f) write.csv(x,file.path(ROOT,'04_source_data',f),row.names=FALSE,na='')
save_plot <- function(p,name,w,h,folder='02_panels') {
  stem <- if (nzchar(folder)) file.path(folder,name) else name
  ix <- which(plan$stem==stem)
  check(length(ix)==1 && !stem %in% state$plots && w==plan$width_mm[ix] && h==plan$height_mm[ix],
        paste('Unexpected or duplicate export / wrong size:',stem))
  dst <- file.path(ROOT,stem)
  ggsave(paste0(dst,'.png'),p,width=w,height=h,units='mm',dpi=dpi,bg='white',limitsize=FALSE)
  dev <- if(capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf
  ggsave(paste0(dst,'.pdf'),p,width=w,height=h,units='mm',device=dev,bg='white',limitsize=FALSE)
  state$plots <- c(state$plots,stem)
}
commit_output <- function() {
  check(setequal(state$plots,plan$stem),'Current export set is incomplete')
  manifest <- inspect_plots(ROOT,plan,dpi)
  logs <- file.path(ROOT,'05_logs')
  manifest$run_id <- run_id
  manifest$scope <- scope
  write.csv(manifest,file.path(logs,'export_manifest.csv'),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(logs,'sessionInfo.txt'))
  files <- state$files
  input <- data.frame(file=basename(files),bytes=file.size(files),md5=unname(tools::md5sum(files)))
  check(!anyNA(input$md5),'Cannot checksum inputs')
  write.csv(input,file.path(logs,'input_manifest_md5.csv'),row.names=FALSE)
  for (f0 in files[grepl('[.]csv$',files,ignore.case=TRUE)]) {
    bucket <- names(inputs)[vapply(inputs,function(x) inside(f0,x),logical(1))]
    dd <- file.path(ROOT,'07_input_archive',if (length(bucket)) bucket[1] else 'tables','04_tables')
    dir.create(dd,recursive=TRUE,showWarnings=FALSE)
    check(file.copy(f0,dd),paste('Cannot archive',basename(f0)))
  }
  if (scope=='partial') logmsg('PARTIAL run excludes S5a, the 13 feature panels and the S5 composite.')
  logmsg('Verified',length(state$plots),'plot stems in PDF and PNG. Output',out)
  rel <- list.files(ROOT,recursive=TRUE,all.files=TRUE,no..=TRUE)
  for (d in unique(dirname(rel))) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
  for (f0 in rel) {
    from <- file.path(ROOT,f0); to <- file.path(out,f0)
    if (!suppressWarnings(file.rename(from,to))) check(file.copy(from,to,overwrite=TRUE),paste('Cannot publish',f0))
  }
  writeLines(c(if (scope=='partial') 'PARTIAL' else 'PASS',run_id,scope,as.character(dpi)),status_file)
  state$complete <- TRUE
}
