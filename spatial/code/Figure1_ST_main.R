# Figure 1B–F | Spatial transcriptomics | HRA007551

(function() {
  argv <- commandArgs(trailingOnly = TRUE)
  option_value <- function(key, default = "") {
    prefix <- paste0("--", key, "=")
    hit <- argv[startsWith(argv, prefix)]
    if (length(hit) > 1L) stop("Repeated argument ", key)
    if (length(hit)) substring(hit, nchar(prefix) + 1L) else
      Sys.getenv(paste0("FIG1_", toupper(key)), unset = default)
  }
  abort <- function(...) stop(paste0(...), call. = FALSE)
  check <- function(ok, ...) if (!isTRUE(ok)) abort(...)
  needs <- function(pkgs) {
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) abort("Install the following packages first: ", paste(missing, collapse = ", "))
  }
  mode <- match.arg(option_value("mode", "auto"), c("auto", "full", "tables"))
  scope <- tolower(option_value("scope","all"))
  check(scope %in% c("all","bc","changed"),"Use --scope=all, bc (B and C), or changed (D to F).")
  assignment <- "Figure1E_DE_group_assignment.csv"
  script_paths <- function() {
    frames <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names=FALSE)
    cli <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
    cli <- gsub("~+~"," ",cli,fixed=TRUE)
    x <- c(rev(frames),cli)
    normalizePath(x[!is.na(x) & nzchar(x) & file.exists(x)],winslash="/",mustWork=FALSE)
  }
  scripts <- script_paths()
  message("Figure1_ST_main.R | B-F | pretreatment P1-P7")
  filenames <- c("FigS3_spatial_object_with_scores.rds","ST_obj_Fig1_ready_with_hypoxia.rds",
                 "ST_obj_Fig1_ready.rds","step_3_SCT_anchor.rds")
  rds_name <- option_value("rds")
  if (nzchar(rds_name)) {
    check(identical(basename(rds_name), rds_name) && grepl("\\.rds$", rds_name, ignore.case = TRUE),
          "Set --rds to a file name in objects/.")
    filenames <- rds_name
  }
  
  resolve_root <- function() {
    has_inputs <- function(dir) {
      in_objects <- file.exists(file.path(dir, "objects", filenames))
      in_tables <- any(file.exists(file.path(dir, "tables",
                                             assignment)))
      switch(mode, tables = in_tables, full = any(in_objects), auto = in_tables || any(in_objects))
    }
    locate <- function(path, automatic = TRUE) {
      if (length(path) != 1L || is.na(path) || !nzchar(path)) return(NULL)
      path <- path.expand(path)
      if (!file.exists(path)) return(NULL)
      if (!dir.exists(path)) path <- dirname(path)
      path <- normalizePath(path, winslash = "/", mustWork = TRUE)
      candidates <- c(path, file.path(path, "Figure1_ST"))
      if (automatic) {
        parent <- path
        for (i in 1:4) {
          if (identical(dirname(parent), parent)) break
          parent <- dirname(parent)
          candidates <- c(candidates, parent)
        }
      } else if (tolower(basename(path)) %in% c("tables","objects","code","scripts","r","config")) {
        candidates <- c(candidates, dirname(path))
      }
      for (dir in unique(candidates)) if (has_inputs(dir)) return(dir)
      NULL
    }
    wanted <- switch(mode, tables = "tables/Figure1E_DE_group_assignment.csv",
                     full = "a matching Seurat RDS in objects/",
                     auto = "tables/Figure1E_DE_group_assignment.csv or a matching Seurat RDS in objects/")
    arg <- trimws(option_value("root"))
    if (nzchar(arg)) {
      root <- locate(arg, automatic = FALSE)
      if (is.null(root)) abort("The selected project does not contain ", wanted, ".\n",
                               "Selected path: ", arg, "\nCheck --root or FIG1_ROOT, or run Sys.unsetenv('FIG1_ROOT').")
      return(root)
    }
    files <- scripts
    current <- getwd()
    for (path in unique(c(files, current))) {
      root <- locate(path)
      if (!is.null(root)) return(root)
    }
    in_ide <- interactive() && requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))
    if (in_ide) {
      editor <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL)
      project <- tryCatch(rstudioapi::getActiveProject(), error = function(e) NULL)
      for (path in unique(c(editor, project))) {
        root <- locate(path)
        if (!is.null(root)) return(root)
      }
    }
    
    if (interactive()) {
      message("No matching inputs in the current project. Working directory: ", current,
              "\nChoose the Figure1_ST folder containing ", wanted, ".")
      selected <- if (in_ide) {
        tryCatch(rstudioapi::selectDirectory(caption = "Choose Figure1_ST (contains tables or objects)",
                                             path = current), error = function(e) NA_character_)
      } else NA_character_
      if (length(selected) == 1L && is.na(selected)) {
        selected <- trimws(readline("Figure1_ST directory (paste a path without quotes): "))
      }
      root <- locate(selected, automatic = FALSE)
      if (!is.null(root)) return(root)
    }
    abort("No matching Figure 1 inputs. Working directory: ", current, "\n",
          "Expected ", wanted, ".\n",
          "Set FIG1_ROOT to the data project in the R console, then run the entire file again.\n",
          "The code-only ZIP does not contain the expression data.")
  }
  root <- resolve_root()
  message("Figure 1 project: ",root)
  tables <- file.path(root, "tables")
  infile <- function(name) file.path(tables, name)
  inputs_used <- character()
  record_input <- function(path) {
    inputs_used <<- unique(c(inputs_used, normalizePath(path,winslash="/",mustWork=TRUE)))
  }
  read_table <- function(name, fields = character()) {
    f <- infile(name)
    check(file.exists(f), "Missing input: ", f)
    record_input(f)
    x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
    bad <- setdiff(fields, names(x))
    if (length(bad)) abort("Missing columns in ", name, ": ", paste(bad, collapse = ", "))
    x
  }
  choices <- file.path(root, "objects", filenames)
  rds_path <- choices[file.exists(choices)][1]
  if (mode == "auto") mode <- if (is.na(rds_path) && !nzchar(rds_name)) "tables" else "full"
  full <- identical(mode, "full")
  if (full && is.na(rds_path)) abort("Missing Seurat RDS in objects/. See README for accepted names.")
  dpi <- as.integer(option_value("dpi", "600"))
  check(is.finite(dpi) && dpi >= 72 && dpi <= 1200, "Invalid DPI (72-1200).")
  formats <- strsplit(tolower(option_value("formats","pdf,png")), ",", fixed = TRUE)[[1]]
  check(length(formats) && all(formats %in% c("pdf", "png")), "Use pdf, png, or pdf,png.")
  needs(c("ggplot2", "scales", "dplyr", "tidyr"))
  check(packageVersion("ggplot2") >= "3.4.0", "ggplot2 >= 3.4.0 is required.")
  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
  })
  if (full) {
    needs(c("Seurat", "SeuratObject", "Matrix"))
    loadNamespace("Seurat")
  }
  seed_exists <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (seed_exists) seed_old <- get(".Random.seed", envir=.GlobalEnv)
  rng_old <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(rng_old))
    if (seed_exists) assign(".Random.seed", seed_old, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv)
  }, add=TRUE)
  set.seed(123)
  pre_n <- c(PR1A = 4634L, PR3A = 3174L, PR4A = 2020L, pCR6A = 1908L,
             pCR7A = 4111L, pCR8A = 2602L, pCR9A = 1399L)
  
  pre <- names(pre_n)
  pt_levels <- paste0("P",1:7)
  pre_order <- c("PR1A","PR4A","PR3A","pCR6A","pCR7A","pCR8A","pCR9A")
  pt_key <- data.frame(section=pre_order,patient=pt_levels,timepoint="pre",
                       n_spots=unname(pre_n[pre_order]),display=pt_levels,
                       analysis="Analysis and QC",stringsAsFactors=FALSE)
  check(setequal(pre,pre_order) && !anyDuplicated(pt_key$section) &&
          !anyDuplicated(pt_key$display) && !anyNA(pt_key), "Invalid section key.")
  patient_of <- function(id) {
    id <- as.character(id)
    ans <- pt_key$patient[match(id,pt_key$section)]
    ans[id %in% "Pooled"] <- "Pooled"
    check(!anyNA(ans),"Unknown section in the plot label lookup.")
    ans
  }
  check_patient <- function(md,id,source) {
    j <- match(as.character(id),pt_key$section)
    i <- which(!is.na(j))
    if (!length(i)) return(invisible(NULL))
    for (key in intersect(c("patient","patient_n","TPA_time","treatment"),names(md))) {
      got <- as.character(md[[key]][i])
      want <- switch(key,patient=pt_key$patient[j[i]],
                     patient_n=paste0(pt_key$patient[j[i]],"_",pt_key$timepoint[j[i]]),
                     pt_key$timepoint[j[i]])
      check(!anyNA(got) && all(got==want),
            "The ",key," field conflicts with the verified section key in ",source,".")
    }
    invisible(NULL)
  }
  by_patient <- function(z) {
    z$patient <- patient_of(z$section)
    z[order(match(z$patient,c(pt_levels,"Pooled"))),,drop=FALSE]
  }
  write_key <- function() {
    export_csv(pt_key,"ST15_patient_key.csv")
    message("Display IDs P1-P7 | crosswalk: ",file.path(out,"tables","ST15_patient_key.csv"))
  }
  
  hypoxia <- c("HIF1A","CA9","BNIP3","VEGFA","HK2","LDHA","SLC2A1","PDK1","NDRG1",
               "P4HA1","P4HA2","PGK1","ENO1","ALDOA","BNIP3L","ADM","DDIT4","ERO1A",
               "SLC2A3","PFKFB3","TGFBI","STC1","PLAUR")
  composite <- c("FUNDC1","CALR","VDAC1","PINK1","PRKN","MAP1LC3B","SQSTM1","OPTN",
                 "CALCOCO2","MFN1","MFN2","OPA1","DNM1L","FIS1","MCU","ITPR3",
                 "HSPA9","SIGMAR1","RMDN3","BNIP3L")
  pal <- c("#2F557F","#6D8FB3","#DCE7F3","#F7F4EC","#F2C97E","#E28752","#B23A3A")
  blue <- "#6D8FB3"; red <- "#B23A3A"; sage <- "#4F7D76"; clay <- "#A8654F"
  ink <- "grey15"
  style <- function(size = 12) {
    theme_classic(base_size = size, base_family = "sans") +
      theme(axis.line = element_line(linewidth = 0.38, colour = ink),
            axis.ticks = element_line(linewidth = 0.39, colour = ink),
            axis.ticks.length = grid::unit(1.4,"mm"),
            axis.title = element_text(colour = ink), axis.text = element_text(colour = ink,size=rel(.86)),
            plot.title = element_text(face = "bold", hjust = 0, size = size + 1),
            plot.tag = element_text(face = "bold", size = size + 3),
            plot.margin = margin(7, 8, 6, 7), legend.key = element_blank(),
            strip.background = element_blank(), strip.text = element_text(face = "bold",colour=ink),
            legend.text = element_text(colour=ink), plot.title.position="plot")
  }
  setup_output <- function(label) {
    path <- file.path(root, "results", "ST15", "forest", label)
    for (p in c("figures","tables","logs")) dir.create(file.path(path,p), recursive=TRUE, showWarnings=FALSE)
    check(dir.exists(file.path(path,"figures")), "Cannot create ", path)
    message("ST15 | ", mode, " | ", path)
    if (full) message("Object: ", basename(rds_path))
    message("Requested panels: ",scope)
    path
  }
  export_csv <- function(x, name) {
    key <- intersect(c("section","sample_plot","TPA_sample"),names(x))
    if (length(key) && !identical(name,"ST15_patient_key.csv")) {
      ids <- as.character(x[[key[1]]])
      x$patient <- patient_of(ids)
      x$timepoint <- ifelse(ids=="Pooled","pre",pt_key$timepoint[match(ids,pt_key$section)])
    }
    write.csv(x, file.path(out,"tables",name), row.names=FALSE, na="")
  }
  bc_names <- c("Figure1B_hypoxia_maps","Figure1C_spatial_maps")
  def_names <- c("Figure1D_correlation","Figure1E_volcano","Figure1F_section_forest")
  requested <- switch(scope,all=list(panels=c(bc_names,def_names),composite="Figure1_full"),
                      bc=list(panels=bc_names),changed=list(panels=def_names))
  expected <- do.call(rbind,lapply(names(requested),function(k)
    expand.grid(folder=k,stem=requested[[k]],format=unique(formats),stringsAsFactors=FALSE)))
  expected$file <- with(expected,file.path("figures",folder,paste0(stem,".",format)))
  written <- character()
  write_manifest <- function() {
    z <- expected
    z$written <- z$file %in% written
    z$bytes <- ifelse(z$written,file.size(file.path(out,z$file)),NA_real_)
    z$written <- z$written & !is.na(z$bytes) & z$bytes>0
    write.csv(z,file.path(out,"logs",paste0("manifest_",scope,".csv")),row.names=FALSE,na="")
    invisible(z)
  }
  save_plot <- function(p, name, width, height, folder="") {
    dest <- file.path(out,"figures",folder)
    dir.create(dest,showWarnings=FALSE,recursive=TRUE)
    for (ext in unique(formats)) {
      file <- file.path("figures",folder,paste0(name,".",ext))
      path <- file.path(out,file)
      tmp <- tempfile(pattern=".render-",tmpdir=dest,fileext=paste0(".",ext))
      dev <- if (ext=="pdf") {
        if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
      } else if (requireNamespace("ragg",quietly=TRUE)) ragg::agg_png else "png"
      tryCatch({
        ggsave(tmp,plot=p,device=dev,width=width,height=height,units="in",
               dpi=dpi,bg="white",limitsize=TRUE)
        check(file.exists(tmp) && file.size(tmp)>0,"Empty plot: ",name)
        if (!suppressWarnings(file.rename(tmp,path))) {
          check(file.copy(tmp,path,overwrite=TRUE),"Cannot write ",path)
        }
      },finally=unlink(tmp))
      written <<- c(written,file)
      message("  ",file)
    }
    invisible(p)
  }
  finish <- function(notes) {
    z <- write_manifest()
    missing <- z$file[!z$written]
    status <- if (length(missing)) "INCOMPLETE" else "OK"
    native <- if (full) basename(rds_path) else "none"
    code <- scripts[grepl("main[.]R$",scripts,ignore.case=TRUE)]
    msg <- c(paste("Status",status),paste("Scope",scope),paste("Mode",mode),paste("RDS",native),
             paste("Analysis",analysis),paste("Formats",paste(unique(formats),collapse=",")),
             paste("PNG resolution",dpi),paste("Verified files",sum(z$written),"of",nrow(z)),
             paste("Project",root),paste("Output",out),
             if(length(code)) paste("Code MD5",unname(tools::md5sum(code[1]))),
             if(length(missing)) c("Missing files",missing),
             notes,"",capture.output(sessionInfo()))
    inputs <- data.frame(input=basename(inputs_used),size_bytes=file.size(inputs_used))
    write.csv(inputs,file.path(out,"logs",paste0("inputs_",scope,".csv")),row.names=FALSE)
    writeLines(msg,file.path(out,"logs",paste0("run_",scope,".txt")))
    writeLines(msg,file.path(out,"logs","run.txt"))
    message(status," | ",sum(z$written),"/",nrow(z)," requested files | ",out)
    if (length(missing)) {
      abort(paste(c("One or more required outputs failed.",missing),collapse="\n"))
    }
    invisible(out)
  }
  count_check <- function(sample, n) {
    counts <- as.integer(table(factor(sample, levels=names(n))))
    check(length(sample)==sum(n) && identical(counts,unname(n)), "Section sizes differ from the ST15 cohort.")
  }
  flag_core <- function(score, section, frac=0.15) {
    cut <- ave(score, section, FUN = function(x) quantile(x, 1-frac, names=FALSE, type=7))
    score >= cut
  }
  validate_scores <- function(x) {
    check(!anyNA(x) && !anyDuplicated(x$cell) && all(is.finite(x$hypoxia)) &&
            all(is.finite(x$module)), "Invalid scores or duplicate spot IDs.")
    count_check(x$section, pre_n)
    x$core <- flag_core(x$hypoxia, x$section)
    check(all(tapply(x$core, x$section, function(z) any(z) && any(!z))),
          "Each section must have both core and remaining spots.")
    message("Cohort | ",nrow(x)," spots | pooled Spearman rho = ",
            format(cor(x$hypoxia,x$module,method="spearman"),digits=7))
    x
  }
  archive_scores <- function() {
    dat <- read_table("Figure1E_DE_group_assignment.csv",
                      c("cell","TPA_sample","HypoxiaScore_auto","FUNDC1MQC_manual_score","Fig1_DE_group"))
    dat <- dat[dat$TPA_sample %in% pre,,drop=FALSE]
    check_patient(dat,dat$TPA_sample,"Figure1E_DE_group_assignment.csv")
    x <- validate_scores(data.frame(cell=dat$cell,section=dat$TPA_sample,
                                    hypoxia=dat$HypoxiaScore_auto,module=dat$FUNDC1MQC_manual_score))
    check(all(dat$Fig1_DE_group == ifelse(x$core, "HypoxicCore", "NonHypoxic")),
          "The assignment file does not reproduce the 15% grouping.")
    x
  }
  compare_scores <- function(x, ref) {
    i <- match(x$cell, ref$cell)
    check(!anyNA(i) && all(x$section == ref$section[i]) && all(x$core == ref$core[i]) &&
            max(abs(x$hypoxia - ref$hypoxia[i])) < 1e-6 &&
            max(abs(x$module - ref$module[i])) < 1e-6,
          "Spatial scores or groups differ from the archived scores. Check the local object.")
  }
  load_spatial <- function(path) {
    record_input(path)
    obj <- readRDS(path)
    check(inherits(obj, "Seurat") && "Spatial" %in% names(obj@assays),
          "A Seurat object with a Spatial assay is required.")
    SeuratObject::DefaultAssay(obj) <- "Spatial"
    assay <- obj[["Spatial"]]
    if (inherits(assay,"Assay5")) {
      layers <- SeuratObject::Layers(assay)
      layers <- grep("^counts($|\\.)", layers, value=TRUE)
      if (!length(layers)) layers <- grep("^data($|\\.)",SeuratObject::Layers(assay),value=TRUE)
      check(length(layers)>0L, "No Spatial counts or data layers.")
      layer <- sub("\\..*$", "", layers[1])
      if (length(layers)>1L) {
        assay <- SeuratObject::JoinLayers(assay, layers=layer, new=layer)
        layers <- layer
      }
      mat <- SeuratObject::LayerData(assay, layer=layers[1])
    } else {
      mat <- methods::slot(assay,"counts")
      layer <- "counts"
      if (nrow(mat)==0L || ncol(mat)==0L) {
        mat <- methods::slot(assay,"data")
        layer <- "data"
      }
    }
    check(nrow(mat)==18029L && !is.null(colnames(mat)) && !anyDuplicated(rownames(mat)) &&
            !anyDuplicated(colnames(mat)), "Expected 18,029 distinct Spatial features and unique spot IDs.")
    md <- obj[[]][colnames(mat), ,drop=FALSE]
    check(identical(rownames(md),colnames(mat)), "Spatial barcodes and metadata are misaligned.")
    section <- rep(NA_character_,nrow(md))
    for (field in intersect(c("TPA_sample","orig.ident","sample","sample_id","Sample"),names(md))) {
      v <- as.character(md[[field]])
      if (all(pre %in% v)) { section <- v; break }
    }
    if (!all(pre %in% section) && file.exists(infile(assignment))) {
      ref <- read_table(assignment,c("cell","TPA_sample"))
      check(!anyDuplicated(ref$cell),"Nonunique barcodes in assignment table.")
      section <- as.character(ref$TPA_sample[match(rownames(md),ref$cell)])
    }
    images <- as.character(names(obj@images))
    map <- setNames(images, images)
    if (length(images) && file.exists(infile("step01_image_sample_map.csv"))) {
      tab <- read_table("step01_image_sample_map.csv",c("image_name","TPA_sample"))
      map[as.character(tab$TPA_sample)] <- as.character(tab$image_name)
    }
    for (im in images) {
      spots <- tryCatch(SeuratObject::Cells(obj[[im]]),error=function(e) character())
      idx <- match(spots,rownames(md),nomatch=0L)
      idx <- idx[idx>0L]
      if (!length(idx)) next
      known <- unique(na.omit(section[idx]))
      mapped <- names(map)[map==im & names(map) %in% pre]
      if (!length(mapped) && length(known)==1L) {map[known] <- im; mapped <- known}
      if (length(mapped)==1L) {
        check(!length(known) || identical(known, mapped), "Image/sample mismatch for ", im)
        section[idx] <- mapped
      }
    }
    check_patient(md,section,"Spatial RDS")
    idx <- which(section %in% pre)
    count_check(section[idx], pre_n)
    symbols <- toupper(rownames(mat))
    find_genes <- function(q) {
      hit <- match(toupper(q),symbols)
      if (anyNA(hit)) {
        fm <- tryCatch(assay[[]], error=function(e) NULL)
        for (k in intersect(c("gene","gene_name","gene_symbol","symbol","feature_name","external_gene_name"),names(fm))) {
          symbols2 <- toupper(as.character(fm[rownames(mat),k]))
          hit[is.na(hit)] <- match(toupper(q[is.na(hit)]),symbols2)
        }
      }
      hit
    }
    libsize <- NULL
    if (layer=="counts") {
      libsize <- rep(NA_real_,ncol(mat))
      libsize[idx] <- if (length(idx)==ncol(mat)) Matrix::colSums(mat) else
        Matrix::colSums(mat[,idx,drop=FALSE])
    }
    if (!is.null(libsize)) check(all(is.finite(libsize[idx]) & libsize[idx] > 0), "Zero or invalid library size.")
    expression <- function(genes, columns=idx) {
      rows <- find_genes(genes)
      check(!anyNA(rows) && !anyDuplicated(rows), "Missing or nonunique genes in Spatial: ",paste(genes[is.na(rows)],collapse=", "))
      z <- as.matrix(mat[rows, columns, drop=FALSE])
      if (layer=="counts") z <- log1p(sweep(z, 2, libsize[columns], "/") * 1e4)
      rownames(z) <- genes
      z
    }
    h <- hypoxia[!is.na(find_genes(hypoxia))]
    check(setequal(h, setdiff(hypoxia, c("BNIP3","LDHA","ALDOA"))),
          "Expected the 20 matched hypoxia genes in Table S5A.")
    s <- validate_scores(data.frame(cell=colnames(mat)[idx],section=section[idx],
                                    hypoxia=colMeans(expression(h)),module=colMeans(expression(composite))))
    if (file.exists(infile("Figure1E_DE_group_assignment.csv"))) compare_scores(s, archive_scores())
    export_csv(data.frame(assay="Spatial",matched_genes=h),"HypoxiaScore_auto_feature_mapping.csv")
    export_csv(data.frame(query=composite,assay="Spatial",mapped_feature=rownames(mat)[find_genes(composite)]),
               "Figure1_module_feature_mapping.csv")
    message("Spatial ",layer," | 20 hypoxia genes | 20 composite genes | ",sum(s$core)," core spots")
    if (layer=="data") message("Spatial counts absent. The data layer must be natural log1p normalized to 10,000.")
    list(obj=obj, md=md, section=section, index=idx, map=map, scores=s,
         expression=expression, find_genes=find_genes, layer=layer)
  }
  b_scale <- match.arg(tolower(option_value("bscale","shared")),c("shared","section"))
  map_background <- match.arg(option_value("background","auto"),c("auto","none"))
  native_xy <- function(st,id,ids) {
    if (is.null(st)) return(NULL)
    im <- unname(st$map[id])
    if (length(im)!=1L || is.na(im) || !im %in% names(st$obj@images)) return(NULL)
    z <- tryCatch(SeuratObject::GetTissueCoordinates(st$obj[[im]],scale=NULL),error=function(e) NULL)
    if (is.null(z)) return(NULL)
    nm <- if (all(c("x","y") %in% names(z))) c("x","y") else c("imagecol","imagerow")
    if (!all(nm %in% names(z))) return(NULL)
    bars <- if ("cell" %in% names(z)) as.character(z$cell) else rownames(z)
    check(!anyDuplicated(bars),"Nonunique image barcodes for ",id)
    j <- match(ids,bars)
    if (anyNA(j)) return(NULL)
    data.frame(x=z[[nm[1]]][j],y=z[[nm[2]]][j])
  }
  map_geometry <- function(s,st,xy,id) {
    i <- which(s$section==id)
    raw <- native_xy(st,id,s$cell[i])
    use_native <- !is.null(raw) && all(is.finite(as.matrix(raw)))
    if (!use_native) {
      if (is.null(xy)) return(NULL)
      raw <- xy[i,c("x","y"),drop=FALSE]
    }
    check(nrow(raw)==unname(pre_n[id]) && !anyDuplicated(raw) &&
            all(is.finite(as.matrix(raw))),"Incomplete or duplicate map coordinates for ",id)
    anchors <- unique(round(seq(1,nrow(raw),length.out=128L)))
    pitch <- median(vapply(anchors,function(k) {
      ds <- (raw$x-raw$x[k])^2+(raw$y-raw$y[k])^2
      sqrt(min(ds[-k]))
    },numeric(1)))
    check(is.finite(pitch) && pitch>0,"Invalid spot pitch.")
    field <- max(diff(range(raw$x)),diff(range(raw$y)))/pitch+2.2
    cx <- mean(range(raw$x)); cy <- mean(range(raw$y))
    x <- (raw$x-cx)/pitch; y <- (cy-raw$y)/pitch
    hist <- NULL
    if (use_native && map_background=="auto") {
      im <- st$obj[[unname(st$map[id])]]
      if (all(c("image","scale.factors") %in% methods::slotNames(im))) {
        sf <- methods::slot(im,"scale.factors")[["lowres"]]
        pic <- methods::slot(im,"image")
        if (length(sf)==1L && is.finite(sf) && sf>0 && length(dim(pic))==3L &&
            min(dim(pic)[1:2])>1L && dim(pic)[3]>=3L &&
            max(raw$x)*sf < ncol(pic)*1.08 && max(raw$y)*sf < nrow(pic)*1.08) {
          box <- c(-cx,ncol(pic)/sf-cx,cy-nrow(pic)/sf,cy)/pitch
          hist <- list(img=pic[,,1:3,drop=FALSE],box=box)
        }
      }
    }
    message("Map ",patient_of(id)," | ",length(i)," spots | ",
            if (is.null(hist)) "spot coordinates" else "registered tissue background")
    list(id=id,idx=i,x=x,y=y,field=field,hist=hist)
  }
  GeomSpot <- ggproto("GeomSpot",Geom,
                      required_aes=c("x","y","fill","radius"),default_aes=aes(alpha=1),
                      draw_key=draw_key_blank,
                      draw_panel=function(data,panel_params,coord) {
                        a <- coord$transform(data,panel_params)
                        b <- coord$transform(data.frame(x=data$x+data$radius,y=data$y),panel_params)
                        grid::circleGrob(x=grid::unit(a$x,"npc"),y=grid::unit(a$y,"npc"),
                                         r=grid::unit(abs(b$x-a$x),"npc"),
                                         gp=grid::gpar(col=NA,fill=scales::alpha(a$fill,a$alpha)))
                      })
  spot_limits <- function(v) {
    check(is.numeric(v) && length(v)==sum(pre_n) && all(is.finite(v)),"Invalid map values.")
    lim <- unname(quantile(v,c(.02,.98)))
    if (diff(lim)<=0) lim <- range(v)
    check(diff(lim)>0,"No variation in an expression map.")
    lim
  }
  map_panel <- function(geo,values,label,type="C",lim=spot_limits(values),st=NULL) {
    b <- type=="B"
    pt <- if (b) 1.42 else 1.8
    opacity <- if (b) c(.20,.95) else c(.12,.95)
    image_opacity <- if (map_background=="none") 0 else if (b) .30 else .20
    check(length(lim)==2L && all(is.finite(lim)) && diff(lim)>0,
          "Invalid map colour range for ",label)
    style_map <- function(p) {
      suppressMessages(p +
                         scale_fill_gradientn(colours=pal,limits=lim,oob=scales::squish,guide="none") +
                         scale_alpha_continuous(range=opacity,limits=lim,oob=scales::squish,guide="none") +
                         labs(title=label) + theme_void(base_size=11,base_family="sans") +
                         theme(plot.title=element_text(face="bold",size=if(b) 14 else 12,
                                                       hjust=.5,colour="black",margin=margin(b=2)),
                               legend.position="none",plot.margin=margin(1.5,1.5,1.5,1.5)))
    }
    image_id <- if(!is.null(st)) unname(st$map[geo$id]) else NA_character_
    if (length(image_id)==1L && !is.na(image_id) && image_id %in% names(st$obj@images)) {
      ids <- st$scores$cell
      bars <- SeuratObject::Cells(st$obj[[image_id]])
      check(setequal(bars,ids[geo$idx]) && !anyDuplicated(bars),
            "Image and analysis barcodes differ for ",label)
      v <- setNames(rep(NA_real_,ncol(st$obj)),colnames(st$obj))
      v[ids] <- values
      obj <- st$obj
      obj[["ST15display"]] <- v
      g <- tryCatch({
        q <- Seurat::SpatialFeaturePlot(object=obj,features="ST15display",images=image_id,
                                        crop=TRUE,pt.size.factor=pt,alpha=opacity,image.alpha=image_opacity,
                                        min.cutoff=lim[1],max.cutoff=lim[2],combine=FALSE)[[1L]]
        ggplot2::ggplotGrob(style_map(q))
      },error=function(e) {
        message("Seurat renderer unavailable for ",label," (",conditionMessage(e),
                "). Drawing the same spots from registered coordinates.")
        NULL
      })
      if (!is.null(g)) return(g)
    }
    pts <- data.frame(x=geo$x,y=geo$y,z=values[geo$idx],r=.275*pt)
    p <- ggplot()
    if (!is.null(geo$hist) && image_opacity>0) {
      h <- geo$hist
      bg <- grDevices::as.raster(1-image_opacity*(1-h$img))
      p <- p + annotation_raster(bg,h$box[1],h$box[2],h$box[3],h$box[4],interpolate=TRUE)
    }
    square <- c(-.5,.5)*geo$field
    p <- p + layer(geom=GeomSpot,stat="identity",position="identity",data=pts,
                   mapping=aes(x=x,y=y,fill=z,alpha=z,radius=r),inherit.aes=FALSE,show.legend=FALSE) +
      coord_fixed(xlim=square,ylim=square,expand=FALSE)
    ggplot2::ggplotGrob(style_map(p))
  }
  
  hypoxia_key <- function(pair,lim,step=.5) {
    mm <- function(x) grid::unit(x,"mm")
    ticks <- seq(ceiling(lim[1]/step),floor(lim[2]/step))*step
    at <- grid::unit(.5,"npc")+mm(42*((ticks-lim[1])/diff(lim)-.5))
    key_width <- mm(27)
    x <- grid::unit(.5,"npc")-mm(2.4)
    ramp <- scales::gradient_n_pal(pal)(seq(1,0,length.out=512))
    key <- grid::grobTree(
      grid::textGrob("Hypoxia score",y=grid::unit(.5,"npc")+mm(25.2),
                     gp=grid::gpar(fontsize=10,fontfamily="sans",col="black")),
      grid::rasterGrob(matrix(ramp,ncol=1),x=x,y=.5,width=mm(5.5),height=mm(42),
                       interpolate=FALSE),
      grid::rectGrob(x=x,y=.5,width=mm(5.5),height=mm(42),
                     gp=grid::gpar(fill=NA,col="black",lwd=.48)),
      grid::segmentsGrob(x0=x-mm(2.75),x1=x-mm(1.65),y0=at,y1=at,
                         gp=grid::gpar(col="black",lwd=.56)),
      grid::segmentsGrob(x0=x+mm(1.65),x1=x+mm(2.75),y0=at,y1=at,
                         gp=grid::gpar(col="black",lwd=.56)),
      grid::textGrob(sprintf("%.1f",ticks),x=x+mm(4.1),y=at,just="left",
                     gp=grid::gpar(fontsize=9,fontfamily="sans",col="black")),
      vp=grid::viewport(x=1,width=key_width,just="right"))
    maps <- grid::grobTree(row_grid(pair,ncol=length(pair)),
                           vp=grid::viewport(x=0,width=grid::unit(1,"npc")-key_width,just="left"))
    grid::grobTree(maps,key)
  }
  read_map_genes <- function(genes,s,st) {
    if (!is.null(st)) return(st$expression(genes))
    if (file.exists(infile("FigS2_expression_by_spot.csv"))) {
      z <- align_spots(read_table("FigS2_expression_by_spot.csv",genes),s$cell,"FigS2_expression_by_spot.csv")
      check_patient(z,s$section,"FigS2_expression_by_spot.csv")
      if ("section" %in% names(z)) check(all(z$section==s$section),"Inconsistent expression table IDs.")
      return(t(as.matrix(z[,genes,drop=FALSE])))
    }
    f <- infile("FigS3C_feature_base_z_before_core_join.tsv")
    if (!file.exists(f)) return(NULL)
    record_input(f)
    d <- read.delim(f,stringsAsFactors=FALSE)
    if (!all(genes %in% d$feature_label)) return(NULL)
    result <- lapply(genes,function(g) {
      z <- align_spots(d[d$feature_label==g,],s$cell,basename(f))
      if ("sample_id" %in% names(z)) check(all(z$sample_id==s$section),"Inconsistent map IDs.")
      z$value
    })
    x <- do.call(rbind,result)
    rownames(x) <- genes
    x
  }
  
  deg_file <- "Figure1E_hypoxic_core_vs_noncore_DEG.csv"
  candidates <- file.path(c(root,dirname(dirname(scripts))),"config","ST15_features.txt")
  feature_path <- if (any(file.exists(candidates))) candidates[which(file.exists(candidates))[1]] else candidates[1]
  matched_h <- setdiff(hypoxia, c("BNIP3","LDHA","ALDOA"))
  check(length(matched_h)==20L && length(composite)==20L &&
          identical(intersect(matched_h,composite),"BNIP3L"),"Unexpected overlap between the two scores.")
  h19 <- setdiff(matched_h,"BNIP3L")
  m19 <- setdiff(composite,"BNIP3L")
  check(!length(intersect(h19,m19)),"The reduced scores must have disjoint gene lists.")
  bn_file <- "BNIP3L_by_spot.csv"
  xy_file <- "ST15_coordinates.csv"
  align_spots <- function(tab, ids, name) {
    if (!"cell" %in% names(tab) && "spot_id" %in% names(tab)) tab$cell <- tab$spot_id
    check("cell" %in% names(tab) && !anyNA(tab$cell) && !anyDuplicated(tab$cell) &&
            all(nzchar(tab$cell)), "Missing or duplicate spot IDs in ",name)
    i <- match(ids,tab$cell)
    check(!anyNA(i),name," is missing ",sum(is.na(i))," of ",length(ids)," required spots.")
    tab[i,,drop=FALSE]
  }
  read_bnip <- function(s) {
    if (!file.exists(infile(bn_file))) return(NULL)
    z <- align_spots(read_table(bn_file,"BNIP3L"), s$cell, bn_file)
    check_patient(z,s$section,bn_file)
    for (k in intersect(names(z),c("section","sample_plot","TPA_sample")))
      check(all(as.character(z[[k]])==s$section),"Wrong section for a spot in ",bn_file)
    z
  }
  spearman <- function(x,y) unname(stats::cor(x,y,method="spearman"))
  run_sensitivity <- function(s, st, external) {
    if (is.null(st) && is.null(external)) {
      warning("BNIP3L sensitivity unavailable. Use the Spatial RDS or tables/",bn_file,
              " with cell and log-normalized BNIP3L. No reduced score was imputed.",call.=FALSE)
      return(NULL)
    }
    if (!is.null(st)) {
      b <- as.numeric(st$expression("BNIP3L")[1,])
      h <- colMeans(st$expression(h19))
      m <- colMeans(st$expression(m19))
      check(identical(names(h),s$cell) && identical(names(m),s$cell),"Mismatched RDS spot order.")
      if (!is.null(external)) check(max(abs(b-external$BNIP3L))<1e-5,
                                    "Spatial BNIP3L disagrees with the optional BNIP3L_by_spot.csv. Verify its scale and barcodes.")
    } else {
      b <- external$BNIP3L
      check(is.numeric(b),"BNIP3L must be numeric log1p expression normalized to 10,000 counts.")
      h <- (20*s$hypoxia-b)/19
      m <- (20*s$module-b)/19
    }
    check(length(b)==nrow(s) && all(is.finite(b)) && all(b>=0) && all(b<=log1p(1e4)+1e-6) &&
            sd(b)>0 && min(h,m)>-1e-7 && all(is.finite(h)) && all(is.finite(m)),
          "Invalid BNIP3L expression or reduced score. Provide log1p normalized Spatial values.")
    check(max(abs(19*h+b-20*s$hypoxia),abs(19*m+b-20*s$module))<1e-5,
          "Reduced scores do not reproduce the original means.")
    if (analysis!="recompute" && file.exists(infile(deg_file))) {
      ref <- read_table(deg_file,c("gene","avg_log2FC"))
      ref <- ref[ref$gene=="BNIP3L",,drop=FALSE]
      fc <- log2((1+mean(b[s$core]))/(1+mean(b[!s$core])))
      check(nrow(ref)==1L && is.finite(fc) && abs(fc-ref$avg_log2FC)<1e-5,
            "BNIP3L fold change does not match the ST15 table. Check spot IDs and normalization.")
      if (all(c("pct.1","pct.2") %in% names(ref))) {
        frac <- c(mean(b[s$core]>0),mean(b[!s$core]>0))
        check(all(abs(frac-c(ref$pct.1,ref$pct.2))<0.00051),"BNIP3L detection fractions disagree.")
      }
    }
    h <- pmax(0,round(h,12))
    m <- pmax(0,round(m,12))
    v <- data.frame(cell=s$cell,section=s$section,BNIP3L=b,
                    hypoxia_20=s$hypoxia,module_20=s$module,hypoxia_19=h,module_19=m)
    export_csv(v,"BNIP3L_scores_by_spot.csv")
    res <- bind_rows(lapply(c(pre,"Pooled"),function(id) {
      i <- if (id=="Pooled") seq_len(nrow(s)) else which(s$section==id)
      base <- spearman(s$hypoxia[i],s$module[i])
      both <- spearman(h[i],m[i])
      only_m <- spearman(s$hypoxia[i],m[i])
      data.frame(section=id,n_spots=length(i),rho_original=base,
                 rho_no_BNIP3L_both=both,delta_both=both-base,
                 rho_no_BNIP3L_module=only_m,delta_module=only_m-base)
    }))
    check(nrow(res)==8L && all(is.finite(as.matrix(res[,-1]))) &&
            sum(res$n_spots[1:7])==res$n_spots[8],"Invalid BNIP3L sensitivity results.")
    export_csv(by_patient(res),"FigS3G_BNIP3L_sensitivity.csv")
    export_csv(data.frame(gene=union(matched_h,composite),
                          hypoxia_20=union(matched_h,composite)%in%matched_h,
                          module_20=union(matched_h,composite)%in%composite,
                          hypoxia_19=union(matched_h,composite)%in%h19,
                          module_19=union(matched_h,composite)%in%m19),"FigS3G_score_genes.csv")
    message("BNIP3L sensitivity | Pooled rho: original ",sprintf("%.4f",res$rho_original[8]),
            ", removed from both ",sprintf("%.4f",res$rho_no_BNIP3L_both[8]),
            ", removed from composite only ",sprintf("%.4f",res$rho_no_BNIP3L_module[8]))
    message("  See tables/FigS3G_BNIP3L_sensitivity.csv for all seven sections.")
    list(summary=res, values=v)
  }
  sens_notes <- function(r) {
    if (is.null(r)) return("BNIP3L sensitivity: skipped (no spot-level expression).")
    c("Sensitivity: Spearman rho after removing BNIP3L from both scores or the composite only.",
      "Delta = reduced rho minus original rho on identical spots. Pooled is descriptive.",
      capture.output(print(r, row.names=FALSE, digits=5)))
  }
  
  extract_xy <- function(s, st, external) {
    if (file.exists(infile(xy_file))) {
      t <- align_spots(read_table(xy_file,c("x","y")),s$cell,xy_file)
      check_patient(t,s$section,xy_file)
      if ("section" %in% names(t)) check(all(t$section==s$section),"Unexpected coordinate section.")
      check(is.numeric(t$x) && is.numeric(t$y) && all(is.finite(t$x)) && all(is.finite(t$y)),
            "Invalid numeric coordinates in ",xy_file)
      return(t[,c("x","y")])
    }
    xy <- data.frame(x=rep(NA_real_,nrow(s)),y=NA_real_)
    for (id in pre) {
      idx <- which(s$section==id)
      z <- native_xy(st,id,s$cell[idx])
      if (!is.null(z) && all(is.finite(as.matrix(z)))) {
        xy[idx,] <- z
      } else if (!is.null(external) && is.numeric(external$x) && is.numeric(external$y) &&
                 all(is.finite(external$x[idx])) && all(is.finite(external$y[idx]))) {
        xy[idx,] <- external[idx,c("x","y")]
      }
    }
    if (any(!is.finite(as.matrix(xy)))) return(NULL)
    xy
  }
  
  as_grob <- function(p) {
    if (grid::is.grob(p)) return(p)
    ggplot2::ggplotGrob(p)
  }
  row_grid <- function(items, ncol=1L, heights=NULL, widths=NULL, tags=NULL,
                       title=NULL, tag_size=15, title_size=13.2) {
    nr <- ceiling(length(items)/ncol)
    if (is.null(heights)) heights <- rep(1,nr)
    if (is.null(widths)) widths <- rep(1,ncol)
    check(length(heights)==nr && length(widths)==ncol && all(heights>0) && all(widths>0),
          "Invalid grid dimensions.")
    if (!is.null(tags)) check(length(tags)==length(items),"Mismatched grid tags.")
    w <- widths/sum(widths); h <- heights/sum(heights)
    left <- c(0,cumsum(w)); top <- 1-c(0,cumsum(h))
    space <- grid::unit(if (is.null(title)) 0 else title_size+11,"pt")
    cells <- lapply(seq_along(items),function(i) {
      r <- (i-1L)%/%ncol+1L; c <- (i-1L)%%ncol+1L
      label <- if (!is.null(tags)) tags[[i]] else ""
      pad <- grid::unit(if (nzchar(label)) tag_size+5 else 0,"pt")
      body <- grid::grobTree(as_grob(items[[i]]),vp=grid::viewport(
        x=pad,y=0,width=grid::unit(1,"npc")-pad,height=1,just=c("left","bottom")))
      letter <- if (!nzchar(label)) grid::nullGrob() else grid::textGrob(
        label,x=grid::unit(3,"pt"),y=grid::unit(1,"npc")-grid::unit(4,"pt"),
        just=c("left","top"),gp=grid::gpar(fontfamily="sans",fontface="bold",fontsize=tag_size,col=ink))
      grid::grobTree(body,letter,vp=grid::viewport(x=left[c],y=top[r],width=w[c],height=h[r],
                                                   just=c("left","top")))
    })
    face <- grid::gTree(children=do.call(grid::gList,cells),
                        vp=grid::viewport(y=0,just=c("centre","bottom"),height=grid::unit(1,"npc")-space))
    if (is.null(title)) return(face)
    grid::grobTree(face,grid::textGrob(title,x=.5,y=grid::unit(1,"npc")-space*.5,
                                       gp=grid::gpar(fontfamily="sans",fontface="bold",fontsize=title_size,col=ink)))
  }
  if (grDevices::dev.cur()==1L) {
    grDevices::pdf(NULL)
    scratch_device <- grDevices::dev.cur()
    on.exit(if (scratch_device %in% grDevices::dev.list()) grDevices::dev.off(scratch_device),add=TRUE)
  }
  
  draw_bc <- function(s,st,map_xy,required=FALSE) {
    geos <- lapply(pre_order[1:3],function(id) map_geometry(s,st,map_xy,id))
    x <- read_map_genes(c("FUNDC1","CA9"),s,st)
    can_b <- !is.null(geos[[2]]) && !is.null(geos[[3]])
    can_c <- !is.null(geos[[1]]) && !is.null(x)
    if (required && !(can_b && can_c)) abort(
      "B and C require tissue coordinates and FUNDC1/CA9 expression. Use --mode=full with the original Spatial RDS.")
    b <- c_map <- NULL
    if (can_b) {
      lim_b <- lapply(geos[2:3],function(z) range(s$hypoxia[z$idx]))
      if (b_scale=="shared") lim_b <- rep(list(range(unlist(lim_b))),2L)
      step <- vapply(lim_b,function(v) if(diff(v)>1.5) .5 else .3,numeric(1))
      pair <- lapply(1:2,function(i) {
        z <- geos[[i+1L]]
        map_panel(z,s$hypoxia,patient_of(z$id),"B",lim=lim_b[[i]],st=st)
      })
      b <- if (b_scale=="shared") hypoxia_key(pair,lim_b[[1]],step[1]) else
        row_grid(lapply(1:2,function(i) hypoxia_key(pair[i],lim_b[[i]],step[i])),ncol=2)
      message("B | ",b_scale," scale | upper endpoints: ",
              paste(format(round(vapply(lim_b,max,numeric(1)),4)),collapse=", "))
      save_plot(b,"Figure1B_hypoxia_maps",9.4,4.8,"panels")
      export_csv(data.frame(section=pre_order[2:3],feature="Hypoxia score",scale=b_scale,
                            lower=vapply(lim_b,min,numeric(1)),upper=vapply(lim_b,max,numeric(1)),
                            tick_step=step),"Figure1B_scale_limits.csv")
    } else message("B requires image coordinates. Use the Spatial RDS or the full spot coordinate table.")
    if (can_c) {
      vals <- list("FUNDC1"=x["FUNDC1",],"CA9"=x["CA9",],
                   "Hypoxia score"=s$hypoxia,"FUNDC1–MAMs/MQC score"=s$module)
      pg <- lapply(names(vals),function(nm) map_panel(geos[[1]],vals[[nm]],nm,"C",st=st))
      c_map <- row_grid(pg,ncol=2,title=patient_of(geos[[1]]$id),title_size=14)
      save_plot(c_map,"Figure1C_spatial_maps",8.8,8.4,"panels")
      export_csv(data.frame(section=pre_order[1],feature=names(vals),
                            lower=vapply(vals,function(z) spot_limits(z)[1],numeric(1)),
                            upper=vapply(vals,function(z) spot_limits(z)[2],numeric(1))),"Figure1C_scale_limits.csv")
    } else message("C requires P1 coordinates and genuine FUNDC1 and CA9 values.")
    export_csv(data.frame(panel=c("B","B","C"),section=pre_order[c(2,3,1)]),
               "Figure1_map_sections.csv")
    list(B=b,C=c_map)
  }
  
  analysis <- match.arg(option_value("analysis","auto"),c("auto","archive","recompute","fgsea"))
  if (analysis=="fgsea") {
    message("GSEA is now S3F. The main script uses the archived DEG table for this option.")
    analysis <- "archive"
  }
  if (analysis=="auto") analysis <- if (scope=="bc" || file.exists(infile(deg_file))) "archive" else "recompute"
  check(analysis!="recompute" || full, "For a new differential analysis, put the Spatial RDS in objects/ and use full mode.")
  if (scope!="bc") {
    if (analysis=="archive") check(file.exists(infile(deg_file)),
                                   "Missing tables/",deg_file,". Use --analysis=recompute with the RDS and study feature list.")
    if (analysis=="recompute") check(file.exists(feature_path) || file.exists(infile(deg_file)),
                                     "A full recomputation needs config/ST15_features.txt or the tested symbols in tables/",deg_file)
  }
  st <- NULL
  has_bn <- full || file.exists(infile(bn_file))
  variant <- paste(mode,analysis,if (has_bn) "sensitivity" else "scores_only",sep="_")
  out <- setup_output(file.path("main",variant))
  write_manifest()
  writeLines(c("Status STARTED",paste("Scope",scope),paste("Output",out)),file.path(out,"logs","run.txt"))
  write_key()
  threshold_fc <- .15
  threshold_p <- .05
  if (full) {
    st <- load_spatial(rds_path)
    scores <- st$scores
  } else {
    scores <- archive_scores()
  }
  external <- read_bnip(scores)
  ci <- match.arg(option_value("ci","block"),c("block","auto","spot"))
  if (ci=="auto") ci <- "block"
  map_xy <- if (scope=="changed" && ci=="spot") NULL else extract_xy(scores,st,external)
  if (scope!="bc" && ci=="block" && is.null(map_xy)) {
    abort("Figure 1F requires registered coordinates. Supply the Spatial RDS with images, ",
          "tables/BNIP3L_by_spot.csv with x,y or tables/ST15_coordinates.csv. ",
          "An explicit --ci=spot is available only for a nominal sensitivity check.")
  }
  if (scope %in% c("all","bc")) {
    if (!full) {
      check(!is.null(map_xy),"Map coordinates missing. Supply the original object or a matched coordinate table.")
      check(!is.null(read_map_genes(c("FUNDC1","CA9"),scores,st)),
            "Panel C needs observed FUNDC1 and CA9 per spot. Supply the Spatial object, ",
            "FigS3C_feature_base_z_before_core_join.tsv or FigS2_expression_by_spot.csv.")
    }
  }
  if (scope=="bc") {
    draw_bc(scores,st,map_xy,required=TRUE)
    finish(c("Panels B and C only.",paste("B scale",b_scale),paste("Background",map_background)))
    return(invisible(NULL))
  }
  sensitivity <- run_sensitivity(scores,st,external)
  sens <- sensitivity$summary
  display_data <- scores
  if (full && file.exists(infile(assignment))) {
    archive_order <- archive_scores()$cell
    display_data <- scores[match(archive_order,scores$cell),,drop=FALSE]
  }
  if (file.exists(infile("FigS3_hypoxic_core_definition_by_threshold.csv"))) {
    s3 <- read_table("FigS3_hypoxic_core_definition_by_threshold.csv",
                     c("spot_id","sample_plot","threshold_label","hypoxia_score","hypoxic_core"))
    s3 <- s3[s3$threshold_label=="Top15%" & s3$sample_plot %in% pre, ]
    ix <- match(scores$cell,s3$spot_id)
    check(nrow(s3)==nrow(scores) && !anyNA(ix) && all(scores$section==s3$sample_plot[ix]) &&
            all(scores$core==s3$hypoxic_core[ix]) && max(abs(scores$hypoxia-s3$hypoxia_score[ix]))<1e-6,
          "S3 and Figure 1 do not use the same spots, scores and groups.")
  }
  export_csv(data.frame(cell=scores$cell,TPA_sample=scores$section,HypoxiaScore_auto=scores$hypoxia,
                        FUNDC1MQC_manual_score=scores$module,Fig1_DE_group=ifelse(scores$core,"HypoxicCore","NonHypoxic")),
             assignment)
  
  reference_genes <- function() {
    if (file.exists(feature_path)) record_input(feature_path)
    g <- if (file.exists(feature_path)) readLines(feature_path, warn=FALSE) else
      read_table(deg_file,"gene")$gene
    check(length(g)==15144L && !anyNA(g) && !anyDuplicated(g) && all(nzchar(g)),
          "Expected 15,144 unique feature names. See config/ST15_features.txt.")
    g
  }
  wilcox_row <- function(x, core) {
    a <- x[core]; b <- x[!core]
    w <- stats::wilcox.test(a, b, alternative="two.sided", exact=FALSE, correct=TRUE)
    c(p_val=w$p.value, avg_log2FC=log2((1+mean(a))/(1+mean(b))),
      pct.1=round(mean(a>0),3), pct.2=round(mean(b>0),3))
  }
  run_de <- function(st,genes) {
    check(!anyNA(st$find_genes(genes)) && !anyDuplicated(st$find_genes(genes)),
          "The tested feature list does not match the Spatial assay.")
    chunks <- split(seq_along(genes),ceiling(seq_along(genes)/64L))
    ans <- lapply(seq_along(chunks),function(i) {
      if (i==1L || i%%20L==0L || i==length(chunks)) message("Wilcoxon block ",i,"/",length(chunks))
      x <- st$expression(genes[chunks[[i]]])
      t(apply(x,1,wilcox_row,core=st$scores$core))
    })
    dat <- data.frame(gene=genes,do.call(rbind,ans),row.names=NULL,check.names=FALSE)
    check(all(is.finite(dat$p_val)), "Non-finite Wilcoxon P values. Check constant genes.")
    dat$p_val_adj <- p.adjust(dat$p_val,method="bonferroni",n=18029L)
    dat$assay <- "Spatial"
    dat
  }
  prepare_de <- function(dat) {
    check(nrow(dat)==15144L && all(dat$assay=="Spatial") && !anyDuplicated(dat$gene) &&
            !anyNA(dat$gene) && all(nzchar(dat$gene)) && all(is.finite(dat$avg_log2FC)),
          "Unexpected differential-expression table or test universe.")
    if (file.exists(feature_path)) check(setequal(dat$gene,reference_genes()),"Unexpected ST15 gene list.")
    check(all(dat$p_val>=0 & dat$p_val<=1 & dat$p_val_adj>=0 & dat$p_val_adj<=1),
          "Invalid P values in the differential table.")
    keep <- dat$p_val > 1e-300
    expected <- pmin(1,dat$p_val[keep]*18029)
    check(all(abs(dat$p_val_adj[keep]/expected-1)<1e-8),
          "Adjusted P values do not match the 18,029-feature Bonferroni correction.")
    dat$log2FC_plot <- dat$avg_log2FC
    dat$padj <- pmax(dat$p_val_adj,.Machine$double.xmin)
    dat$neglog10padj <- -log10(dat$padj)
    dat$z_score <- sign(dat$log2FC_plot)*(-log10(pmax(dat$p_val,1e-300)))
    status <- ifelse(dat$p_val_adj < threshold_p & abs(dat$log2FC_plot)>=threshold_fc,
                     ifelse(dat$log2FC_plot>0,"Up","Down"),"NS")
    if ("status" %in% names(dat)) check(all(dat$status==status),"Archived DEG classifications disagree.")
    dat$status <- status
    dat
  }
  if (analysis=="recompute") {
    deg <- prepare_de(run_de(st, reference_genes()))
  } else {
    deg <- prepare_de(read_table(deg_file,c("gene","p_val","avg_log2FC","p_val_adj","assay")))
  }
  if (analysis=="recompute" && file.exists(infile(deg_file))) {
    orig <- prepare_de(read_table(deg_file,c("gene","avg_log2FC","p_val_adj","p_val","assay")))
    j <- match(deg$gene,orig$gene)
    check(!anyNA(j),"Different archived and recalculated gene lists.")
    export_csv(data.frame(gene=deg$gene,delta_log2FC=deg$avg_log2FC-orig$avg_log2FC[j],
                          same_status=deg$status==orig$status[j],new_adjusted_P=deg$p_val_adj,
                          archived_adjusted_P=orig$p_val_adj[j]),"Figure1E_recalculation_check.csv")
  }
  export_csv(deg,deg_file)
  message("Figure 1E | ", nrow(deg)," genes | ",sum(deg$status=="Up")," higher | ",
          sum(deg$status=="Down")," lower")
  spot_file <- "FigS3C_feature_base_z_before_core_join.tsv"
  if (file.exists(infile(spot_file))) {
    record_input(infile(spot_file))
    raw <- read.delim(infile(spot_file),stringsAsFactors=FALSE)
    probe <- c("CA9","CALR","FUNDC1","PINK1","SQSTM1","VDAC1")
    audit <- bind_rows(lapply(probe,function(g) {
      z <- raw[raw$feature_label==g,]
      x <- z$value[match(scores$cell,z$cell)]
      check(!anyNA(x) && !anyDuplicated(z$cell), "Incomplete archived expression for ",g)
      est <- wilcox_row(x,scores$core)
      target <- deg[match(g,deg$gene),]
      data.frame(gene=g, P_test=unname(est[1]), P_table=target$p_val,
                 log2FC_test=unname(est[2]), log2FC_table=target$avg_log2FC)
    }))
    export_csv(audit, "Figure1E_six_gene_check.csv")
    check(all(abs(audit$P_test-audit$P_table)<=pmax(1e-298,1e-5*audit$P_table)) &&
            max(abs(audit$log2FC_test-audit$log2FC_table))<1e-6, "Six-gene comparison failed.")
  }
  
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(123)
  display_idx <- sample(seq_len(nrow(display_data)),4000L,replace=FALSE)
  d <- display_data
  test <- cor.test(d$hypoxia,d$module,method="spearman",exact=FALSE)
  rho <- unname(test$estimate)
  sect <- bind_rows(lapply(pre, function(s) {
    q <- d[d$section==s,]
    z <- cor.test(q$hypoxia,q$module,method="spearman",exact=FALSE)
    data.frame(section=s,n=nrow(q),rho=unname(z$estimate),P=z$p.value)
  }))
  export_csv(by_patient(rbind(data.frame(section="Pooled",n=nrow(d),rho=rho,P=test$p.value),sect)),
             "Figure1D_spearman.csv")
  export_csv(d[display_idx,c("cell","section","hypoxia","module")],"Figure1D_displayed_spots.csv")
  model <- loess(module ~ hypoxia, data=d, span=.9, degree=2, control=loess.control(statistics="none"))
  trend <- data.frame(hypoxia=seq(min(d$hypoxia),max(d$hypoxia),length.out=400))
  trend$module <- as.numeric(predict(model, newdata=trend))
  check(all(is.finite(trend$module)), "Non-finite LOESS predictions.")
  export_csv(trend,"Figure1D_loess.csv")
  p_text <- if(test$p.value<1e-4) "P < 0.0001" else sprintf("P = %.3g",test$p.value)
  d_lim <- range(0,1.14,trend$module,d$module[display_idx])
  d_breaks <- if (d_lim[1]<0 || d_lim[2]>1.14) pretty(d_lim,n=5) else seq(0,1,.25)
  pD_left <- ggplot(d[display_idx,],aes(hypoxia,module)) +
    geom_point(shape=16,colour=blue,size=1.03,alpha=.29,stroke=0) +
    geom_line(data=trend,colour=red,linewidth=1.03,lineend="round") +
    annotate("text", x=.025,y=1.113,hjust=0,vjust=1,parse=TRUE,
             label=sprintf("plain(Spearman)~rho==%.2f",rho),size=4.35,colour=ink) +
    annotate("text",x=.025,y=1.043,hjust=0,vjust=1,
             label=paste(p_text,"  · ",format(nrow(d),big.mark=","),"spots"),size=3.65,colour="grey30") +
    scale_x_continuous(breaks=seq(0,2.5,.5),expand=expansion(mult=c(.012,.04))) +
    scale_y_continuous(breaks=d_breaks,limits=d_lim,expand=expansion(mult=c(.008,.02))) +
    labs(x="Hypoxia score",y="FUNDC1–MAMs/MQC score",title="All sections") +
    style(12.2) + theme(plot.margin=margin(8,5,6,5),plot.title=element_text(margin=margin(b=9)),
                        axis.title.y=element_text(margin=margin(r=6)))
  
  p1d <- pD_left + labs(title=NULL) +
    theme(plot.margin=margin(8,11,7,6),axis.title.x=element_text(margin=margin(t=6)))
  save_plot(p1d,"Figure1D_correlation",6.4,5.2,"panels")
  v <- deg[order(deg$status!="NS",deg$neglog10padj),]
  scale_p <- function(y) ifelse(y<=30,y,30+(y-30)*.087)
  v$x <- v$log2FC_plot
  v$y <- scale_p(v$neglog10padj)
  cols <- c(Down=sage,NS="grey83",Up=clay)
  labels_xy <- data.frame(
    gene=c("SLC2A1","NDRG1","CA9","ITPR3","HIF1A","CALR","VDAC1","PINK1",
           "AQP1","MYH2","MYL1","FUNDC1","PRKN"),
    tx=c(.383,.565,.454,.420,.372,-.041,-.051,-.040,
         -.278,-.303,-.129,.192,-.072),
    ty=c(54.6,50.6,46.1,40.6,35.2,32.8,36.8,27.1,
         25.1,12.6,7.1,8.1,3.5))
  lab <- left_join(labels_xy,v[,c("gene","x","y","status")],by="gene")
  check(!anyNA(lab), "Missing highlighted genes.")
  lab$h <- ifelse(lab$tx>lab$x,0,1)
  lab$end <- lab$tx + ifelse(lab$h==0,-.005,.005)
  legend_e <- data.frame(x=-.347,y=c(54,50.6,47.2),s=c("Up","Down","NS"),
                         text=paste0(c("Higher in core","Lower in core","Other genes"),"  (",
                                     format(c(sum(v$status=="Up"),sum(v$status=="Down"),sum(v$status=="NS")),
                                            trim=TRUE,big.mark=","),")"))
  yt <- c(0,10,20,30,100,200,300)
  xl <- c(min(-.372,min(v$x)-.02),max(.695,max(v$x)+.02))
  p1e <- ggplot(v,aes(x,y)) +
    geom_hline(yintercept=scale_p(c(10,20,100)),linewidth=.24,colour="grey93") +
    geom_hline(yintercept=30,colour="grey75",linewidth=.37,linetype="13") +
    annotate("text",x=xl[2]-.008,y=30.9,label="Scale change",colour="grey45",hjust=1,size=3.1) +
    geom_point(data=v[v$status=="NS",],colour=cols["NS"],alpha=.68,size=.82,stroke=0) +
    geom_point(data=v[v$status!="NS",],aes(colour=status),size=1.28,alpha=.84,stroke=0) +
    annotate("segment",x=c(-threshold_fc,threshold_fc),xend=c(-threshold_fc,threshold_fc),
             y=-.85,yend=c(45.45,56),linetype="32",linewidth=.38,colour="grey42") +
    geom_hline(yintercept=-log10(threshold_p),linetype="32",linewidth=.38,colour="grey42") +
    geom_segment(data=lab,aes(xend=end,yend=ty),linewidth=.34,colour="grey40") +
    geom_point(data=lab,shape=21,colour=ink,fill="#C8A76A",size=2.5,stroke=.4) +
    geom_text(data=lab,aes(x=tx,y=ty,label=gene,hjust=h),fontface="italic",size=3.76,colour=ink) +
    geom_point(data=legend_e,aes(colour=s),shape=16,size=3.3) +
    geom_text(data=legend_e,aes(x=x+.025,label=text),hjust=0,size=3.70,colour=ink) +
    scale_colour_manual(values=cols,guide="none") +
    scale_x_continuous(breaks=c(-.30,-.15,0,.15,.30,.45,.60),labels=scales::label_number(accuracy=.01)) +
    scale_y_continuous(breaks=scale_p(yt),labels=as.character(yt)) +
    coord_cartesian(xlim=xl,ylim=c(-.85,56),expand=FALSE,clip="off") +
    labs(x=expression(log[2]*" fold change (core / remaining spots)"),
         y=expression(-log[10]*"(Bonferroni-adjusted "*italic(P)*")")) +
    style(13.2) + theme(axis.title.y=element_text(margin=margin(r=8)),
                        axis.title.x=element_text(margin=margin(t=8)),
                        plot.margin=margin(10,12,6,6))
  save_plot(p1e,"Figure1E_volcano",7.4,7.2,"panels")
  export_csv(lab,"Figure1E_label_positions.csv")
  
  make_blocks <- function(xy,side) {
    check(!anyDuplicated(xy),"Repeated physical coordinates within a section.")
    anchor <- unique(round(seq(1,nrow(xy),length.out=min(256L,nrow(xy)))))
    d <- vapply(anchor,function(i) {
      d2 <- (xy$x-xy$x[i])^2+(xy$y-xy$y[i])^2
      sqrt(min(d2[-i]))
    },numeric(1))
    pitch <- median(d)
    check(is.finite(pitch) && pitch>0,"Invalid spot spacing.")
    w <- pitch*side
    bx <- floor((xy$x-min(xy$x))/w)
    by <- floor((xy$y-min(xy$y))/w)
    group <- split(seq_len(nrow(xy)),paste(bx,by,sep="_"))
    check(length(group)>=10L,"Fewer than 10 spatial blocks. Check coordinates or reduce --block.")
    list(group=unname(group),pitch=pitch)
  }
  B <- suppressWarnings(as.numeric(option_value("boot","2000")))
  side <- suppressWarnings(as.numeric(option_value("block","5")))
  check(is.finite(B) && B>=200 && B<=100000 && B==floor(B),"Use an integer --boot from 200 to 100000.")
  check(is.finite(side) && side>0,"--block must be a positive multiple of the median spot spacing.")
  xy <- if (ci=="spot") NULL else map_xy
  if (ci=="block" && is.null(xy)) abort("Block bootstrap requires complete per-section x,y coordinates ",
                                        "in the Spatial RDS, BNIP3L_by_spot.csv or ST15_coordinates.csv.")
  by_block <- !is.null(xy)
  if (!by_block) warning("Figure 1F uses nominal paired-spot intervals. They do not account for ",
                         "spatial dependence. Supply image coordinates and use --ci=block for spatial block intervals.",call.=FALSE)
  if (by_block) export_csv(data.frame(cell=scores$cell,section=scores$section,xy),xy_file)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  boot_section <- function(k) {
    id <- pre[k]
    idx <- which(scores$section==id)
    idx <- idx[order(scores$cell[idx],method="radix")]
    x <- scores$hypoxia[idx]
    y <- scores$module[idx]
    n <- length(idx)
    if (!is.null(sens)) {
      x19 <- sensitivity$values$hypoxia_19[idx]
      y19 <- sensitivity$values$module_19[idx]
    }
    blocks <- if (by_block) make_blocks(xy[idx,,drop=FALSE],side) else NULL
    K <- if (by_block) length(blocks$group) else n
    seed <- 12300L+k
    set.seed(seed)
    message("Figure 1F | ",patient_of(id)," | ",n," spots | ",if(by_block) paste(K,"blocks") else "nominal spot bootstrap")
    draws <- vapply(seq_len(B),function(b) {
      j <- sample.int(K,K,replace=TRUE)
      if (by_block) j <- unlist(blocks$group[j],use.names=FALSE)
      base <- spearman(x[j],y[j])
      if (is.null(sens)) return(base)
      both <- spearman(x19[j],y19[j])
      module <- spearman(x[j],y19[j])
      c(base,both,module,both-base,module-base)
    },numeric(if (is.null(sens)) 1L else 5L))
    check(all(is.finite(draws)),"Undefined bootstrap correlation in ",id)
    draws <- as.matrix(if (is.null(sens)) matrix(draws,nrow=1L) else draws)
    bounds <- apply(draws,1L,quantile,probs=c(.025,.975),names=FALSE,type=7)
    result <- data.frame(section=id,n_spots=n,rho=spearman(x,y),lower95=bounds[1,1],upper95=bounds[2,1],
                         resampling=if (by_block) "spatial_block" else "paired_spot_nominal",
                         replicates=B,seed=seed,n_blocks=if(by_block) K else NA_integer_,
                         block_side_in_spacings=if(by_block) side else NA_real_,
                         spot_spacing=if(by_block) blocks$pitch else NA_real_)
    if (!is.null(sens)) {
      metrics <- c("rho_no_BNIP3L_both","rho_no_BNIP3L_module","delta_both","delta_module")
      for (i in seq_along(metrics)) {
        nm <- metrics[i]
        result[[nm]] <- sens[[nm]][k]
        result[[paste0(nm,"_lower95")]] <- bounds[1,i+1]
        result[[paste0(nm,"_upper95")]] <- bounds[2,i+1]
      }
    }
    result
  }
  forest <- bind_rows(lapply(seq_along(pre),boot_section))
  check(identical(forest$section,pre) && max(abs(forest$rho-sect$rho))<1e-6 &&
          all(forest$n_spots==unname(pre_n)),"Figure 1F estimates disagree with Figure 1D.")
  if (!is.null(sens)) check(max(abs(forest$rho-sens$rho_original[1:7]))<1e-9,
                            "Figure 1F and S3G use different original scores.")
  if (file.exists(infile("FigS3_per_sample_spearman_correlation.csv"))) {
    ref <- read_table("FigS3_per_sample_spearman_correlation.csv",c("sample_plot","feature_label","rho"))
    ref <- ref[ref$feature_label=="FUNDC1-MAMs-MQC score" & ref$sample_plot %in% pre,]
    check(nrow(ref)==7L && max(abs(forest$rho-ref$rho[match(pre,ref$sample_plot)]))<1e-5,
          "Figure 1F and archived S3E disagree. Check matched spots.")
  }
  forest <- by_patient(forest)
  if (!is.null(sens)) export_csv(forest,"FigS3G_paired_section_intervals.csv")
  export_csv(forest[seq_len(11L)],"Figure1F_section_forest.csv")
  forest$y <- 7:1
  forest$spots <- format(forest$n_spots,big.mark=",",trim=TRUE)
  forest$est <- sprintf("%.2f  [%.2f, %.2f]",forest$rho,forest$lower95,forest$upper95)
  ci_string <- if (by_block) "95% spatial block bootstrap CI" else "Nominal 95% spot bootstrap CI"
  low <- min(0,floor(min(forest$lower95)*5)/5)
  top <- max(1,ceiling(max(forest$upper95)*5)/5)
  ticks <- seq(low,top,by=.2)
  fcol <- "#7B8F6A"
  p1f <- ggplot(forest,aes(y=y)) +
    annotate("segment",x=low-.47,xend=top+.55,y=c(.5,7.51),yend=c(.5,7.51),
             colour="grey65",linewidth=.38) +
    annotate("segment",x=low-.47,xend=top+.55,y=seq(1.5,6.5),yend=seq(1.5,6.5),
             colour="grey92",linewidth=.27) +
    annotate("segment",x=ticks,xend=ticks,y=.5,yend=7.51,colour="grey91",linewidth=.28) +
    annotate("segment",x=0,xend=0,y=.5,yend=7.51,colour="grey62",linewidth=.33) +
    annotate("segment",x=rho,xend=rho,y=.5,yend=7.51,colour=red,linetype="42",linewidth=.52) +
    geom_segment(aes(x=lower95,xend=upper95,yend=y),linewidth=.84,colour=ink,lineend="round") +
    geom_segment(aes(x=lower95,xend=lower95,y=y-.086,yend=y+.086),linewidth=.44,colour=ink) +
    geom_segment(aes(x=upper95,xend=upper95,y=y-.086,yend=y+.086),linewidth=.44,colour=ink) +
    geom_point(aes(x=rho),shape=22,size=3.65,stroke=.50,fill=fcol,colour=ink) +
    geom_text(aes(x=low-.445,label=patient),hjust=0,fontface="bold",size=4.64,colour=ink) +
    geom_text(aes(x=low-.066,label=spots),hjust=1,size=4.40,colour=ink) +
    geom_text(aes(x=top+.302,label=est),size=4.25,colour=ink) +
    annotate("text",x=low-.445,y=8.02,label="Patient",hjust=0,fontface="bold",size=4.35,colour=ink) +
    annotate("text",x=low-.066,y=8.02,label="Spots",hjust=1,fontface="bold",size=4.35,colour=ink) +
    annotate("text",x=(low+top)/2,y=8.02,label="Spearman ρ",fontface="bold",size=4.58,colour=ink) +
    annotate("text",x=top+.302,y=8.02,label="ρ  [95% CI]",fontface="bold",size=4.45,colour=ink) +
    annotate("segment",x=low,xend=top,y=.50,yend=.50,colour=ink,linewidth=.4) +
    annotate("segment",x=ticks,xend=ticks,y=.5,yend=.40,colour=ink,linewidth=.37) +
    annotate("text",x=ticks,y=.084,label=ifelse(ticks==0,"0",sprintf("%.1f",ticks)),size=4.12,colour=ink) +
    annotate("segment",x=low-.432,xend=low-.302,y=-.73,yend=-.73,linewidth=.8,colour=ink) +
    annotate("point",x=low-.367,y=-.73,shape=22,size=3.24,stroke=.43,fill=fcol,colour=ink) +
    annotate("text",x=low-.256,y=-.73,label=ci_string,hjust=0,size=3.93,colour=ink) +
    annotate("segment",x=top-.12,xend=top+.015,y=-.73,yend=-.73,linetype="42",linewidth=.57,colour=red) +
    annotate("text",x=top+.065,y=-.73,hjust=0,label=sprintf("Pooled ρ = %.2f",rho),size=3.93,colour=ink) +
    coord_cartesian(xlim=c(low-.48,top+.56),ylim=c(-1.17,8.44),expand=FALSE,clip="off") +
    theme_void(base_family="sans") + theme(plot.margin=margin(5,8,5,8))
  save_plot(p1f,"Figure1F_section_forest",8.6,7.0,"panels")
  
  p1b <- p1c <- NULL
  if (scope=="all") {
    maps <- draw_bc(scores,st,map_xy,required=TRUE)
    p1b <- maps$B
    p1c <- maps$C
    if (!is.null(p1b) && !is.null(p1c)) {
      top_row <- row_grid(list(p1b),tags="B",tag_size=17)
      mid_row <- row_grid(list(p1c,p1d),ncol=2,widths=c(1,1.06),tags=c("C","D"),tag_size=17)
      end_row <- row_grid(list(p1e,p1f),ncol=2,widths=c(1,1.06),tags=c("E","F"),tag_size=17)
      whole <- row_grid(list(top_row,mid_row,end_row),heights=c(5.5,6.32,6.18))
      save_plot(whole,"Figure1_full",14,18,"composite")
    }
  }
  
  finish(c("Panels B-F. A intentionally omitted.",paste("B scale",b_scale),paste("Background",map_background),paste("B generated",!is.null(p1b)),paste("C generated",!is.null(p1c)),paste("Analysis",analysis),"D: seed 123, 4,000 spots displayed. LOESS uses all spots.",
           paste("Spots",nrow(scores),"core",sum(scores$core),"remaining",sum(!scores$core)),
           sprintf("Spearman rho %.10f",rho),paste("Tested",nrow(deg),"Bonferroni n = 18029"),
           paste("Higher",sum(deg$status=="Up"),"lower",sum(deg$status=="Down")),
           paste("F:",ci_string,B,"draws per section. Percentiles 2.5% and 97.5%."),
           if (by_block) paste("Square side in median nearest-neighbor spacings:",side) else
             "Nominal intervals do not model spatial dependence. Use coordinates for block resampling.",
           "Pooled estimate is descriptive. No meta-analysis or pooled interval.",
           if (!is.null(sens)) "S3G intervals use the same within-section draws for all estimates and differences.",
           sens_notes(sens)))
})()