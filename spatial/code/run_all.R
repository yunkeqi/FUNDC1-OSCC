# Spatial transcriptomics | Figure 1 and Supplementary Figures S1–S3

(function() {
  argv <- commandArgs(trailingOnly=TRUE)
  stopf <- function(...) stop(paste0(...),call.=FALSE)
  item <- function(k, def="") {
    key <- paste0("--",k,"=")
    x <- argv[startsWith(argv,key)]
    if (length(x)>1L) stopf("Repeated parameter: ",k)
    if (length(x)) substring(x,nchar(key)+1L) else Sys.getenv(paste0("FIG1_",toupper(k)),unset=def)
  }
  valid <- c("root","mode","formats","dpi","analysis","rds","background","bscale","boot","block")
  bad <- argv[!sub("^--([^=]+)=.*$","\\1",argv) %in% valid | !grepl("^--[^=]+=",argv)]
  if(length(bad)) stopf("Unsupported options for run_all.R: ",paste(bad,collapse=" "),". See the repository README.")
  frames <- rev(unlist(lapply(sys.frames(),function(f) f$ofile),use.names=FALSE))
  cli <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
  paths <- gsub("~+~"," ",c(frames,cli),fixed=TRUE)
  paths <- paths[!is.na(paths) & basename(paths)=="run_all.R" & file.exists(paths)]
  bases <- unique(c(dirname(dirname(normalizePath(paths,mustWork=FALSE))),getwd(),dirname(getwd()),item("root")))
  bases <- bases[nzchar(bases)]
  good <- file.exists(file.path(bases,"code","run_all.R"))
  if (!any(good)) stopf("Start from the extracted repository or source its code/run_all.R file.")
  repo <- normalizePath(bases[good][1],winslash="/",mustWork=TRUE)
  main <- file.path(repo,"code","Figure1_ST_main.R")
  supp <- file.path(repo,"code","Figure1_ST_supplementary.R")
  qa <- file.path(repo,"tests","check_project.R")
  required <- c(main,supp,qa,file.path(repo,"tests","check_run.R"),file.path(repo,"config","ST15_features.txt"))
  if (!all(file.exists(required))) stopf("Extract the code, config and tests folders together. Missing: ",
                                         paste(basename(required[!file.exists(required)]),collapse=", "))
  mode <- match.arg(item("mode","full"),c("full","tables"))
  f <- strsplit(tolower(item("formats","pdf,png")),",",fixed=TRUE)[[1]]
  if (!length(f) || !all(f %in% c("pdf","png")) || anyDuplicated(f)) stopf("Use --formats=pdf,png, pdf or png.")
  dpi <- as.numeric(item("dpi","600"))
  boot <- as.numeric(item("boot","2000"))
  block <- as.numeric(item("block","5"))
  if(!is.finite(dpi) || dpi<72 || dpi>1200 || dpi!=floor(dpi)) stopf("DPI must be an integer from 72 to 1200.")
  if(!is.finite(boot) || boot<200 || boot>100000 || boot!=floor(boot)) stopf("Use 200 to 100000 bootstrap draws.")
  if(!is.finite(block) || block<=0) stopf("Specify a positive block side.")
  bg <- match.arg(item("background","auto"),c("auto","none"))
  bs <- match.arg(item("bscale","shared"),c("shared","section"))
  choices <- c("FigS3_spatial_object_with_scores.rds","ST_obj_Fig1_ready_with_hypoxia.rds",
               "ST_obj_Fig1_ready.rds","step_3_SCT_anchor.rds")
  rds <- item("rds")
  if (nzchar(rds)) {
    if (basename(rds)!=rds || !grepl("[.]rds$",rds,ignore.case=TRUE)) stopf("--rds needs a filename in objects/.")
    choices <- rds
  }
  arg <- trimws(item("root"))
  roots <- if (nzchar(arg)) arg else unique(c(repo,getwd(),dirname(repo)))
  roots <- path.expand(roots)
  ok <- vapply(roots,function(p) if (mode=="full") any(file.exists(file.path(p,"objects",choices)))
               else file.exists(file.path(p,"tables","Figure1E_DE_group_assignment.csv")),logical(1))
  if (!any(ok)) stopf("Set FIG1_ROOT or --root to the original Figure1_ST directory containing ",
                      if(mode=="full") "objects/FigS3_spatial_object_with_scores.rds." else "the private input tables.")
  root <- normalizePath(roots[ok][1],winslash="/",mustWork=TRUE)
  if (mode=="full") rds <- choices[file.exists(file.path(root,"objects",choices))][1]
  exists_t <- function(file) file.exists(file.path(root,"tables",file))
  deg <- "Figure1E_hypoxic_core_vs_noncore_DEG.csv"
  gs <- "Figure1F_GSEA_results.csv"
  analysis <- match.arg(item("analysis","auto"),c("auto","fgsea","archive","recompute"))
  if (analysis=="auto") analysis <- if (exists_t(deg)) "fgsea" else "recompute"
  if (analysis=="recompute" && mode=="tables") stopf("Recomputing DE requires --mode=full and a Spatial RDS.")
  if (analysis!="recompute" && !exists_t(deg)) stopf("Missing tables/",deg,". Try --analysis=recompute.")
  if (analysis=="archive" && !exists_t(gs)) stopf("Missing tables/",gs,". Try --analysis=fgsea.")
  if (mode=="tables") {
    inputs <- c("FigS2_expression_by_spot.csv","FigS3_scores_by_spot.csv","BNIP3L_by_spot.csv")
    missing <- inputs[!vapply(inputs,exists_t,logical(1))]
    if(length(missing)) stopf("Complete table replay requires: ",paste(missing,collapse=", "),
                              ". Use the full Spatial RDS for the first run.")
  }
  pkgs <- c("ggplot2","scales","dplyr","tidyr",if(mode=="full") c("Matrix","Seurat","SeuratObject"),
            if(analysis!="archive") c("fgsea","BiocParallel"))
  miss <- pkgs[!vapply(pkgs,function(x) length(find.package(x,quiet=TRUE))>0L,logical(1))]
  if (length(miss)) stopf("Missing packages: ",paste(miss,collapse=", "),
                          ". Install with Rscript --vanilla code/install_dependencies.R full")
  old <- Sys.getenv("R_LIBS",unset=NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS=old),add=TRUE)
  Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
  run <- function(path,params) {
    exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
    status <- system2(exe,c("--vanilla",shQuote(path),vapply(params,shQuote,character(1),USE.NAMES=FALSE)))
    if (status!=0L) stopf(basename(path)," failed. Check the messages immediately above. No completion recorded.")
  }
  first <- if(analysis=="recompute") "recompute" else "archive"
  output <- file.path(root,"results","ST15","forest")
  main_out <- file.path(output,"main",paste(mode,first,"sensitivity",sep="_"))
  supp_out <- file.path(output,"supplementary",paste(mode,analysis,"sensitivity",sep="_"))
  fmts <- paste(f,collapse=",")
  common <- c(paste0("--root=",root),paste0("--mode=",mode),"--scope=all",
              paste0("--formats=",fmts),paste0("--dpi=",dpi),paste0("--background=",bg),
              paste0("--rds=",if (mode=="full") rds else ""))
  marker <- file.path(main_out,"logs","run_project.txt")
  dir.create(dirname(marker),recursive=TRUE,showWarnings=FALSE)
  writeLines(c("Status STARTED",paste("Started",format(Sys.time(),tz="UTC",usetz=TRUE)),
               paste("Main",main_out),paste("Supplementary",supp_out)),marker)
  message("1/3 | Figure 1B-F | ",first)
  run(main,c(common,paste0("--analysis=",first),"--ci=block",paste0("--boot=",boot),
             paste0("--block=",block),paste0("--bscale=",bs)))
  message("2/3 | Supplementary Figures S1-S3 | ",analysis)
  run(supp,c(common,paste0("--analysis=",analysis),"--ora=no"))
  message("3/3 | Verifying outputs and cross-panel data")
  run(qa,c(main_out,supp_out,fmts,as.character(dpi),as.character(boot),as.character(block)))
  summary <- c("Status OK",paste("Completed",format(Sys.time(),tz="UTC",usetz=TRUE)),
               paste("Main",main_out),paste("Supplementary",supp_out),paste("Analysis",analysis),
               paste("Formats",fmts),paste("PNG dpi",dpi),paste("Bootstrap draws",boot),paste("Block side",block),
               paste("Verified files",24L*length(f)))
  writeLines(summary,marker)
  message("OK | ",24L*length(f),"/",24L*length(f)," files | Figure 1B-F and S1-S3",
          "\nMain: ",main_out,"\nSupplementary: ",supp_out)
  invisible(list(main=main_out,supplementary=supp_out))
})()
