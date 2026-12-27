# Supplementary Figures S1–S3 | Spatial transcriptomics | HRA007551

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
  check(scope %in% c("all","s1","s2","s3","changed","available"),
        "Use --scope=all, s1, s2, s3, changed or available.")
  run_s1 <- scope %in% c("all","s1","available")
  run_s2 <- scope %in% c("all","s2","available")
  run_s3 <- scope %in% c("all","s3","changed","available")
  partial_ok <- scope=="available"
  qc_inputs <- c("FigS1_untreated_spatial_spot_QC_metadata.csv",
                 "FigS1_spatial_spot_QC_metadata.csv","Figure1E_DE_group_assignment.csv")
  qc_nm <- c("nCount_Spatial","nFeature_Spatial")
  assignment <- "Figure1E_DE_group_assignment.csv"
  script_paths <- function() {
    frames <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names=FALSE)
    cli <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
    cli <- gsub("~+~"," ",cli,fixed=TRUE)
    x <- c(rev(frames),cli)
    normalizePath(x[!is.na(x) & nzchar(x) & file.exists(x)],winslash="/",mustWork=FALSE)
  }
  scripts <- script_paths()
  message("Figure1_ST_supplementary.R | S1-S3 | pretreatment P1-P7")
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
                                             if(scope=="s1") qc_inputs else assignment)))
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
    wanted <- switch(mode, tables = if(scope=="s1") "a spot QC CSV under tables/" else "tables/Figure1E_DE_group_assignment.csv",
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
    if (partial_ok) path <- paste0(path,"_available")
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
  targets <- list(
    FigS1=c("FigS1A_spatial_spots_per_sample","FigS1B_detected_genes","FigS1C_UMI_counts",
            "FigS1D_detected_genes_vs_UMI_counts","FigS1_ST_QC_overview"),
    FigS2=c("FigS2A_hypoxia_gene_maps","FigS2B_MAMs_gene_maps","FigS2C_MQC_mitophagy_gene_maps",
            "FigS2D_mito_dynamics_gene_maps","FigS2_extended_spatial_gene_maps_combined"),
    FigS3=c("FigS3A_core_threshold_definition","FigS3B_core_vs_noncore_boxplot_Top15",
            "FigS3C_robustness_deltaZ_summary","FigS3D_sample_level_deltaZ_dotplot",
            "FigS3E_per_sample_correlation","FigS3F_enrichment","FigS3G_BNIP3L_sensitivity",
            "FigS3_hypoxic_core_robustness_combined"))
  requested <- targets[c(run_s1,run_s2,run_s3)]
  if (scope=="changed") requested$FigS3 <- targets$FigS3[6:7]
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
    status <- if (length(missing) || length(layout_errors)) "INCOMPLETE" else "OK"
    native <- if (full) basename(rds_path) else "none"
    code <- scripts[grepl("supplementary[.]R$",scripts,ignore.case=TRUE)]
    msg <- c(paste("Status",status),paste("Scope",scope),paste("Mode",mode),paste("RDS",native),
             paste("Analysis",analysis),paste("Formats",paste(unique(formats),collapse=",")),
             paste("PNG resolution",dpi),paste("Verified files",sum(z$written),"of",nrow(z)),
             paste("Project",root),paste("Output",out),
             if(length(code)) paste("Code MD5",unname(tools::md5sum(code[1]))),
             if(length(missing)) c("Missing files",missing),
             notes,unique(layout_errors),"",capture.output(sessionInfo()))
    inputs <- data.frame(input=basename(inputs_used),size_bytes=file.size(inputs_used))
    write.csv(inputs,file.path(out,"logs",paste0("inputs_",scope,".csv")),row.names=FALSE)
    writeLines(msg,file.path(out,"logs",paste0("run_",scope,".txt")))
    writeLines(msg,file.path(out,"logs","run.txt"))
    message(status," | ",sum(z$written),"/",nrow(z)," requested files | ",out)
    if (length(layout_errors) || (length(missing) && !partial_ok)) {
      abort(paste(c("One or more required outputs failed.",missing,layout_errors),collapse="\n"))
    }
    if (length(missing)) warning("Partial output. See logs/manifest_available.csv. Missing: ",
                                 paste(unique(z$stem[!z$written]),collapse=", "),call.=FALSE)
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
    if (run_s1 && layer=="counts") {
      if (!"nCount_Spatial" %in% names(md) || any(!is.finite(md$nCount_Spatial[idx]))) {
        md$nCount_Spatial <- libsize
      }
      if (!"nFeature_Spatial" %in% names(md) || any(!is.finite(md$nFeature_Spatial[idx]))) {
        md$nFeature_Spatial <- NA_real_
        for (ii in split(idx,ceiling(seq_along(idx)/256))) {
          md$nFeature_Spatial[ii] <- Matrix::colSums(mat[,ii,drop=FALSE]>0)
        }
      }
    }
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
  map_panel <- function(geo,values,label,type="C",field=geo$field) {
    lim <- spot_limits(values)
    is_b <- type=="B"; is_s <- type=="S2"
    z <- values[geo$idx]
    val <- pmin(1,pmax(0,(z-lim[1])/diff(lim)))
    opacity <- if (is_b) .40+.55*val else .32+.63*val
    pts <- data.frame(x=geo$x,y=geo$y,z=z,a=opacity,r=switch(type,B=.397,C=.492,S2=.481))
    p <- ggplot()
    if (!is.null(geo$hist)) {
      h <- geo$hist
      image_alpha <- if (is_b) .30 else .20
      bg <- grDevices::as.raster(1-image_alpha*(1-h$img))
      p <- p + annotation_raster(bg,h$box[1],h$box[2],h$box[3],h$box[4],interpolate=TRUE)
    }
    square <- c(-.5,.5)*field
    p <- p + layer(geom=GeomSpot,stat="identity",position="identity",data=pts,
                   mapping=aes(x=x,y=y,fill=z,alpha=a,radius=r),inherit.aes=FALSE,show.legend=FALSE) +
      scale_fill_gradientn(colours=pal,limits=lim,oob=scales::squish,guide="none") +
      scale_alpha_identity() + coord_fixed(xlim=square,ylim=square,expand=FALSE) +
      theme_void(base_family="sans") +
      labs(title=label) +
      theme(plot.title=element_text(size=if(is_s)11 else if(is_b)15 else 12.2,
                                    face=if(is_s || label %in% c("FUNDC1","CA9")) "bold.italic" else "bold",
                                    hjust=.5,colour=ink,margin=margin(b=2)), plot.margin=margin(1,3,1,3))
    p
  }
  map_scale <- function(lim,kind="B",heading="",small=FALSE) {
    v <- seq(0,1,length.out=256)
    lo <- if(kind=="B") .40 else .32
    f <- data.frame(x=v,y=0,z=v,a=lo+(.95-lo)*v)
    label <- if (is.null(lim)) c("Low","High") else sprintf("%.2f",lim)
    
    ggplot(f,aes(x,y)) + geom_raster(aes(fill=z,alpha=a)) +
      scale_fill_gradientn(colours=pal,limits=c(0,1),guide="none") + scale_alpha_identity() +
      annotate("text",x=c(-.062,1.062),y=0,label=label,hjust=c(1,0),
               size=if(small) 3.05 else 3.5,colour=ink) +
      annotate("text",x=-.29,y=0,label=heading,hjust=1,
               size=if(small) 3.25 else 3.65,colour=ink) +
      coord_cartesian(xlim=if(nzchar(heading)) c(-1.10,1.56) else c(-.55,1.55),
                      ylim=c(-1.45,1.45),expand=FALSE,clip="off") +
      theme_void() + theme(plot.margin=margin(1,2,2,2))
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
  
  gsea_file <- "Figure1F_GSEA_results.csv"
  analysis <- match.arg(option_value("analysis","auto"),c("auto","archive","fgsea","recompute"))
  if (analysis=="auto") {
    analysis <- if (!file.exists(infile(deg_file))) "recompute" else
      if (file.exists(infile(gsea_file))) "archive" else "fgsea"
  }
  if (run_s3) {
    if (analysis=="recompute") {
      check(full, "Recomputing DE requires the original Spatial object. Use --mode=full.")
      check(file.exists(feature_path) || file.exists(infile(deg_file)),
            "Need config/ST15_features.txt (in the ZIP) or tables/",deg_file," to define the test universe.")
    } else {
      check(file.exists(infile(deg_file)),"Missing tables/",deg_file,
            ". For an RDS-only run use --analysis=recompute and config/ST15_features.txt.")
    }
    if (analysis=="archive") check(file.exists(infile(gsea_file)),
                                   "Missing tables/",gsea_file,". Use --analysis=fgsea to recompute GSEA.")
    if (analysis!="archive") needs(c("fgsea","BiocParallel"))
  }
  st <- NULL
  has_bn <- full || file.exists(infile(bn_file))
  variant <- paste(mode,analysis,if (has_bn) "sensitivity" else "scores_only",sep="_")
  out <- setup_output(file.path("supplementary",variant))
  write_manifest()
  writeLines(c("Status STARTED",paste("Scope",scope),paste("Output",out)),file.path(out,"logs","run.txt"))
  write_key()
  threshold_fc <- .15
  threshold_p <- .05
  if (full) {
    st <- load_spatial(rds_path)
    scores <- st$scores
  } else if (scope=="s1" && !file.exists(infile(assignment))) {
    qf <- qc_inputs[file.exists(infile(qc_inputs))][1]
    old_qc <- read_table(qf,c("cell","TPA_sample",qc_nm))
    old_qc <- old_qc[old_qc$TPA_sample %in% pre,,drop=FALSE]
    check_patient(old_qc,old_qc$TPA_sample,qf)
    count_check(old_qc$TPA_sample,pre_n)
    scores <- data.frame(cell=old_qc$cell,section=old_qc$TPA_sample)
    rm(old_qc)
  } else scores <- archive_scores()
  external <- if (run_s2||run_s3) read_bnip(scores) else NULL
  message("Inputs | ",mode," | ",analysis," | ",nrow(scores)," pretreatment spots")
  if (run_s3 && !full && !partial_ok) {
    if (run_s2) check(file.exists(infile("FigS2_expression_by_spot.csv")) ||
                        file.exists(infile("FigS3C_feature_base_z_before_core_join.tsv")),
                      "S2 requires the original Spatial RDS or a 20-gene table. Use --mode=full.")
    if (scope!="changed") check(file.exists(infile("FigS3_scores_by_spot.csv")),
                                "FigS3B requires the original Spatial RDS or tables/FigS3_scores_by_spot.csv. ",
                                "Use --mode=full with objects/FigS3_spatial_object_with_scores.rds. ",
                                "For a subset of inputs use --mode=tables --scope=available.")
    check(has_bn,"FigS3G requires tables/BNIP3L_by_spot.csv or the Spatial object.")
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
  layout_errors <- character()
  save_composite <- function(plot,name,width,height,folder) {
    tryCatch({
      save_plot(plot,name,width,height,folder)
      TRUE
    }, error=function(e) {
      msg <- paste0(name,": ",conditionMessage(e))
      layout_errors <<- c(layout_errors,msg)
      message("Composite could not be saved. ",msg)
      FALSE
    })
  }
  if (grDevices::dev.cur()==1L) {
    grDevices::pdf(NULL)
    scratch_device <- grDevices::dev.cur()
    on.exit(if (scratch_device %in% grDevices::dev.list()) grDevices::dev.off(scratch_device),add=TRUE)
  }
  
  has_maps <- s1_ok <- FALSE
  if (run_s1) {
    read_qc <- function() {
      if (full && all(qc_nm %in% names(st$md))) {
        idx <- st$index
        meta <- st$md[idx,,drop=FALSE]
        if (all(is.finite(meta$nCount_Spatial)) && all(is.finite(meta$nFeature_Spatial))) {
          meta$cell <- rownames(meta)
          meta$TPA_sample <- st$section[idx]
          return(list(tab=meta,origin="Spatial metadata"))
        }
      }
      for (nm in qc_inputs) {
        if (!file.exists(infile(nm))) next
        meta <- read_table(nm)
        if (!all(c("cell","TPA_sample",qc_nm) %in% names(meta))) next
        meta <- meta[as.character(meta$TPA_sample) %in% pre,,drop=FALSE]
        return(list(tab=meta,origin=nm))
      }
      NULL
    }
    qc_input <- read_qc()
    s1_ok <- !is.null(qc_input)
    if (s1_ok) {
      qc <- qc_input$tab
      count_check(qc$TPA_sample,pre_n)
      qc <- align_spots(qc,scores$cell,qc_input$origin)
      check(nrow(qc)==19848L && identical(as.character(qc$cell),as.character(scores$cell)) &&
              all(as.character(qc$TPA_sample)==scores$section),
            "S1 and Figure 1 have different spot identifiers or section assignments.")
      check_patient(qc,qc$TPA_sample,"S1 QC metadata")
      check(all(is.finite(qc$nCount_Spatial)) && all(is.finite(qc$nFeature_Spatial)) &&
              all(qc$nCount_Spatial>=0) && all(qc$nFeature_Spatial>=0),"Invalid QC measurements.")
      message("S1 | 7 pretreatment sections | ",format(nrow(qc),big.mark=",")," matched spots | ",qc_input$origin)
      qc <- data.frame(section=as.character(qc$TPA_sample),genes=qc$nFeature_Spatial,umi=qc$nCount_Spatial)
      tab <- qc %>% group_by(section) %>% summarise(n_spots=n(),median_genes=median(genes),
                                                    median_UMI=median(umi),.groups="drop")
      tab <- tab[match(pre_order,tab$section),]
      check(sum(tab$n_spots)==19848L && all(tab$n_spots==unname(pre_n[pre_order])),
            "Unexpected S1 patient counts.")
      export_csv(tab,"FigS1_spatial_sample_QC_summary.csv")
      tab$patient <- factor(patient_of(tab$section),levels=rev(pt_levels))
      qc$patient <- factor(patient_of(qc$section),levels=rev(pt_levels))
      qc_theme <- style(11.5) + theme(
        axis.line.y=element_blank(),axis.ticks.y=element_blank(),
        axis.text.y=element_text(colour=ink,size=10),axis.text.x=element_text(size=9.4),
        panel.grid.major.y=element_line(linewidth=.25,colour="grey92"),
        axis.title.x=element_text(margin=margin(t=4)),plot.margin=margin(5,9,5,5))
      p1a <- ggplot(tab,aes(n_spots,patient)) +
        geom_col(fill=blue,width=.58,orientation="y") +
        geom_text(aes(label=scales::comma(n_spots,accuracy=1)),nudge_x=75,hjust=0,size=3.16,colour=ink) +
        scale_x_continuous(limits=c(0,5340),breaks=seq(0,5000,1000),labels=scales::label_comma(),
                           expand=expansion(mult=c(0,.01))) +
        labs(x="Number of spots",y=NULL)+qc_theme + theme(panel.grid.major.y=element_blank())
      umi_coord <- function() {
        fn <- if ("coord_transform" %in% getNamespaceExports("ggplot2"))
          getExportedValue("ggplot2","coord_transform") else ggplot2::coord_trans
        fn(x="sqrt",xlim=c(0,max(qc$umi)*1.02))
      }
      umi_ticks <- function() scale_x_continuous(breaks=c(0,25000,100000,225000,360000),
                                                 labels=c("0","25k","100k","225k","360k"),expand=expansion(mult=c(0,.012)))
      qc_box <- function(field,label) {
        bx <- ggplot(qc,aes(x=.data[[field]],y=patient)) +
          geom_boxplot(orientation="y",width=.55,outlier.size=.35,outlier.alpha=.43,linewidth=.37,
                       fill="#F7F4EC",colour="grey28") +
          labs(x=label,y=NULL)+qc_theme
        if (field=="umi") return(bx+umi_ticks()+umi_coord())
        bx + scale_x_continuous(labels=scales::label_comma(),breaks=scales::breaks_pretty(n=3),
                                expand=expansion(mult=c(.02,.05)))
      }
      p1b <- qc_box("genes","Detected genes per spot")
      p1c <- qc_box("umi","UMI counts per spot (square-root scale)")
      p1d <- ggplot(qc,aes(umi,genes)) +
        geom_point(size=.55,alpha=.40,colour=blue,stroke=0) +
        umi_ticks() + umi_coord() +
        scale_y_continuous(labels=scales::label_comma(),breaks=scales::breaks_pretty(n=4)) +
        labs(x="UMI counts per spot (square-root scale)",y="Detected genes per spot")+qc_theme+
        theme(axis.line.y=element_line(linewidth=.38,colour=ink),
              axis.ticks.y=element_line(linewidth=.38,colour=ink),panel.grid.major.y=element_blank())
      s1 <- list(p1a,p1b,p1c,p1d)
      names1 <- c("FigS1A_spatial_spots_per_sample","FigS1B_detected_genes",
                  "FigS1C_UMI_counts","FigS1D_detected_genes_vs_UMI_counts")
      for (i in seq_along(s1)) save_plot(s1[[i]],names1[i],5.6,3.8,"FigS1")
      save_composite(row_grid(s1,ncol=2,tags=LETTERS[1:4]),"FigS1_ST_QC_overview",10.8,8.2,"FigS1")
    } else {
      message("S1 skipped: supply Spatial nCount and nFeature fields or a matching QC table.")
      if (!partial_ok) abort("S1 requires Spatial nCount/nFeature metadata or matching QC tables.")
    }
  }
  if (run_s2) {
    groups <- list(
      "Hypoxia-related genes"=c("HIF1A","CA9","VEGFA","NDRG1"),
      "MAMs-related genes"=c("FUNDC1","CALR","VDAC1","ITPR3","MCU"),
      "MQC and mitophagy-related genes"=c("PINK1","PRKN","MAP1LC3B","SQSTM1","OPTN","CALCOCO2"),
      "Mitochondrial dynamics-related genes"=c("DNM1L","FIS1","MFN1","MFN2","OPA1")
    )
    genes2 <- unlist(groups,use.names=FALSE)
    expression2 <- read_map_genes(genes2,scores,st)
    xy2 <- if (!is.null(external) && all(c("x","y") %in% names(external))) external[,c("x","y")] else NULL
    if (file.exists(infile(xy_file))) {
      coord_source <- align_spots(read_table(xy_file,c("x","y")),scores$cell,xy_file)
      check_patient(coord_source,scores$section,xy_file)
      if ("section" %in% names(coord_source)) check(all(coord_source$section==scores$section),"Wrong coordinate section.")
      xy2 <- coord_source[,c("x","y")]
    }
    if (is.null(xy2) && file.exists(infile("FigS2_P1_coordinates.csv"))) {
      ii <- which(scores$section==pre_order[1])
      co <- align_spots(read_table("FigS2_P1_coordinates.csv",c("x","y")),scores$cell[ii],"FigS2_P1_coordinates.csv")
      check_patient(co,scores$section[ii],"FigS2_P1_coordinates.csv")
      if ("section" %in% names(co)) check(all(co$section==pre_order[1]),"Expected P1 coordinates.")
      xy2 <- data.frame(x=rep(NA_real_,nrow(scores)),y=NA_real_)
      xy2[ii,] <- co[,c("x","y")]
    }
    geo2 <- if (!is.null(expression2)) map_geometry(scores,st,xy2,pre_order[1]) else NULL
    has_maps <- !is.null(geo2) && !is.null(expression2)
    names2 <- c("FigS2A_hypoxia_gene_maps","FigS2B_MAMs_gene_maps",
                "FigS2C_MQC_mitophagy_gene_maps","FigS2D_mito_dynamics_gene_maps")
    s2_layout <- function(tiles,i) {
      head2 <- paste0(patient_of(pre_order[1]),"   ·   ",names(groups)[i])
      row2 <- row_grid(tiles,ncol=c(4,5,3,5)[i])
      row_grid(list(row2,map_scale(NULL,"S2","Expression",TRUE)),
               heights=c(1,if(i==3) .044 else .094),title=head2)
    }
    combine2 <- function(s2) row_grid(s2,heights=c(1,1,1.8,1),tags=LETTERS[1:4])
    if (has_maps) {
      message("S2 | P1 | ",length(geo2$idx)," spots | 20 genes | ",file.path(out,"figures","FigS2"))
      s2 <- vector("list",length(groups))
      for (i in seq_along(groups)) {
        p <- lapply(groups[[i]],function(g) map_panel(geo2,expression2[g,],g,"S2"))
        s2[[i]] <- s2_layout(p,i)
        save_plot(s2[[i]],names2[i],c(10.8,12.8,10,12.8)[i],c(3.4,3.4,6.2,3.4)[i],"FigS2")
      }
      save_composite(combine2(s2),"FigS2_extended_spatial_gene_maps_combined",13.5,17,"FigS2")
      export_csv(data.frame(group=rep(names(groups),lengths(groups)),gene=genes2,
                            section=geo2$id,assay="Spatial",lower=apply(expression2,1,function(v) spot_limits(v)[1]),
                            upper=apply(expression2,1,function(v) spot_limits(v)[2])),"FigS2_genes_displayed.csv")
      p_xy <- native_xy(st,geo2$id,scores$cell[geo2$idx])
      if (is.null(p_xy) || !all(is.finite(as.matrix(p_xy)))) p_xy <- xy2[geo2$idx,c("x","y"),drop=FALSE]
      export_csv(data.frame(cell=scores$cell[geo2$idx],section=geo2$id,p_xy),
                 "FigS2_P1_coordinates.csv")
      export_csv(data.frame(cell=scores$cell,section=scores$section,t(expression2),check.names=FALSE),
                 "FigS2_expression_by_spot.csv")
      rm(s2,expression2,geo2)
    } else {
      detail <- if (is.null(expression2)) "20-gene Spatial expression matrix not found" else
        "P1 spot coordinates not found in the object or input tables"
      message("S2 skipped: ",detail,". Provide the scored RDS or matching expression and x,y tables.")
      if (!partial_ok) abort("S2: ",detail,". Use --mode=full with objects/FigS3_spatial_object_with_scores.rds ",
                             "or supply tables/FigS2_expression_by_spot.csv plus coordinates. No map was imputed.")
    }
  }
  if (scope %in% c("s1","s2")) {
    message(toupper(scope)," output: ",file.path(out,"figures",paste0("Fig",toupper(scope))))
    finish(c("Pretreatment QC or map export",if (run_s1) "S1: P1-P7, 19848 spots",
             if (run_s2) "S2: P1, 4634 plotted spots, 20 genes. Colour limits based on P1-P7."))
    return(invisible(NULL))
  }
  sensitivity <- run_sensitivity(scores,st,external)
  sens <- sensitivity$summary
  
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
  message("DE | ",nrow(deg)," genes | higher ",sum(deg$status=="Up")," | lower ",sum(deg$status=="Down"))
  if (analysis=="recompute") export_csv(deg,"FigS3F_recomputed_DE.csv")
  sets <- list(
    Hypoxia=hypoxia[1:15],
    "FUNDC1-MAMs-MQC"=setdiff(composite,"BNIP3L"),
    Mitophagy=c("FUNDC1","BNIP3","BNIP3L","PINK1","PRKN","MAP1LC3B","SQSTM1","OPTN","CALCOCO2"),
    OXPHOS=c("NDUFA1","NDUFA9","NDUFS1","NDUFV1","SDHB","UQCRC1","COX4I1","COX5A","ATP5F1A","ATP5F1B"),
    "ER stress"=c("CALR","HSPA5","DDIT3","XBP1","ATF4","ATF6","EIF2AK3","DNAJB9")
  )
  pathways <- names(sets)
  key <- pathways[1:3]
  ord <- order(-deg$z_score, -abs(deg$log2FC_plot), deg$gene, method="radix")
  ranks <- setNames(deg$z_score[ord],deg$gene[ord])
  ranks <- ranks + sign(ranks+1e-12)*seq_along(ranks)*1e-12
  ranks <- sort(ranks,decreasing=TRUE,method="radix")
  export_csv(data.frame(gene=names(ranks),score=unname(ranks)), "FigS3F_ranks.csv")
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(123)
  display_idx <- sample(seq_len(nrow(scores)), 4000L, replace=FALSE)
  if (analysis=="archive") {
    gs <- read_table(gsea_file,c("pathway","ES","NES","pval","padj","size","leadingEdge_n","leadingEdge_genes"))
  } else {
    gs <- as.data.frame(fgsea::fgseaMultilevel(pathways=sets,stats=ranks,
                                               minSize=2L, maxSize=500L, BPPARAM=BiocParallel::SerialParam()))
    gs$leadingEdge_n <- lengths(gs$leadingEdge)
    gs$leadingEdge_genes <- vapply(gs$leadingEdge,paste,collapse=";",FUN.VALUE=character(1))
    gs$leadingEdge <- NULL
  }
  check(nrow(gs)==5L && setequal(gs$pathway,pathways) && all(is.finite(gs$NES)) &&
          all(gs$pval>=0 & gs$pval<=1) && all(gs$padj>=0 & gs$padj<=1), "Invalid GSEA input.")
  gs <- gs[match(pathways,gs$pathway),]
  check(all(abs(p.adjust(gs$pval,"BH")-gs$padj) <= pmax(1e-15,1e-8*gs$padj)),
        "GSEA adjusted P values are inconsistent with BH across five sets.")
  
  running <- function(nm) {
    hit <- names(ranks) %in% sets[[nm]]
    w <- abs(ranks)
    y <- cumsum(ifelse(hit,w/sum(w[hit]),-1/sum(!hit)))
    peak <- which.max(abs(y))
    idx <- seq_along(y)
    le <- if (y[peak]>0) names(ranks)[hit & idx<=peak] else rev(names(ranks)[hit & idx>peak])
    ref <- gs[match(nm,gs$pathway),]
    check(ref$size==sum(hit) && abs(ref$ES-y[peak])<1e-5 &&
            ref$leadingEdge_n==length(le) && setequal(strsplit(ref$leadingEdge_genes,";",fixed=TRUE)[[1]],le),
          "Gene ranks, ES or leading edge differ from the supplied results for ",nm)
    data.frame(pathway=nm,rank=idx,runningES=unname(y),hit=hit)
  }
  curves <- bind_rows(lapply(pathways,running))
  gs$stars <- ifelse(gs$padj<.001,"***",ifelse(gs$padj<.01,"**",ifelse(gs$padj<.05,"*","")))
  if (analysis!="archive" && file.exists(infile(gsea_file))) {
    old <- read_table(gsea_file,c("pathway","NES","padj","pval"))
    i <- match(gs$pathway,old$pathway)
    cmp <- data.frame(pathway=gs$pathway, NES=gs$NES, archived_NES=old$NES[i],
                      P=gs$pval, archived_P=old$pval[i], adjusted_P=gs$padj, archived_adjusted_P=old$padj[i])
    export_csv(cmp,"FigS3F_recalculation_check.csv")
    same <- all(abs(gs$NES-old$NES[i])<1e-7 & abs(gs$padj-old$padj[i])<1e-12 &
                  abs(gs$pval-old$pval[i])<1e-12)
    if (isTRUE(same)) message("Seeded GSEA reproduces archived NES, P and adjusted P for all five sets.")
    else warning("GSEA estimates differ from the archive. Review FigS3F_recalculation_check.csv.")
  }
  export_csv(gs,"FigS3F_GSEA_results.csv")
  export_csv(data.frame(pathway=rep(pathways,lengths(sets)),gene=unlist(sets,use.names=FALSE),
                        in_ranked_list=unlist(sets,use.names=FALSE)%in%names(ranks)), "FigS3F_sets.csv")
  message("Fig. S3F | ",analysis," | all five running ES and leading edges verified")
  
  curve_cols <- setNames(c("#B56A4A","#7B8F6A","#5C8D89"),key)
  path_labels <- c("Hypoxia","FUNDC1–MAMs/MQC","Mitophagy","OXPHOS","ER stress")
  path_name <- setNames(path_labels,pathways)
  nrank <- length(ranks)
  profile <- curves[curves$pathway %in% key,]
  profile <- bind_rows(data.frame(pathway=key,rank=0,runningES=0,hit=FALSE),profile)
  profile$pathway <- factor(profile$pathway,levels=key)
  prof_lab <- data.frame(pathway=factor(key,levels=key),label=path_labels[1:3])
  es_min <- if (min(profile$runningES) < -.06) floor(2*min(profile$runningES))/2 else 0
  es_ticks <- seq(es_min,1,.5)
  es_axis <- if (es_min<0) es_min-.31 else -.23
  rug_bottom <- es_axis+.027
  rug_top <- es_min-.070
  profile_plot <- ggplot(profile,aes(rank,runningES,colour=pathway)) +
    geom_hline(yintercept=0,linewidth=.34,colour="grey65") +
    geom_line(linewidth=.89,lineend="round") +
    geom_segment(data=profile[profile$hit,],aes(x=rank,xend=rank,y=rug_bottom,yend=rug_top),
                 linewidth=.47,show.legend=FALSE) +
    geom_text(data=prof_lab,aes(x=nrank,y=.835,label=label),hjust=1,size=4.25,fontface="bold") +
    facet_grid(rows=vars(pathway)) +
    scale_colour_manual(values=curve_cols,guide="none") +
    scale_x_continuous(breaks=c(.067,.50,.934)*nrank,labels=c("Higher in core","Gene rank","Lower in core"),
                       expand=expansion(mult=c(.006,.006))) +
    scale_y_continuous(limits=c(es_axis,1.05),breaks=es_ticks,labels=as.character(es_ticks),expand=c(0,0)) +
    labs(y="Running enrichment score",x=NULL) +
    style(12.5) + theme(strip.text=element_blank(),axis.line.x=element_blank(),axis.ticks.x=element_blank(),
                        axis.text.x=element_text(hjust=.5,size=11.0,margin=margin(t=4)),
                        axis.title.y=element_text(margin=margin(r=6)),panel.spacing.y=grid::unit(5,"pt"),
                        plot.margin=margin(6,13,2,6))
  gs$y <- rev(seq_len(nrow(gs)))
  gs$name <- paste0(path_labels, "  (",gs$size,")")
  gs$prob <- ifelse(gs$padj<.001,"<0.001",sprintf("%.3f",gs$padj))
  gs$effect <- sprintf("%.2f",gs$NES)
  gs$shade <- -log10(pmax(gs$padj,1e-300))
  if (min(gs$NES)>=0 && max(gs$NES)<=2) {
    nes_ticks <- seq(0,2,.5)
  } else {
    nes_ticks <- pretty(range(c(0,gs$NES)),n=4)
    if (length(nes_ticks)>6L) nes_ticks <- pretty(range(c(0,gs$NES)),n=3)
  }
  nes_pos <- function(v) 2*(v-min(nes_ticks))/diff(range(nes_ticks))
  nes_zero <- nes_pos(0)
  nes_grid <- nes_pos(nes_ticks[nes_ticks!=0])
  gs$nes_x <- nes_pos(gs$NES)
  summary_plot <- ggplot(gs,aes(y=y)) +
    annotate("segment",x=nes_zero,xend=nes_zero,y=.60,yend=5.44,colour="grey54",linewidth=.38) +
    annotate("segment",x=nes_grid,xend=nes_grid,y=.60,yend=5.44,colour="grey91",linewidth=.28) +
    geom_segment(aes(x=nes_zero,xend=nes_x,yend=y),colour="grey78",linewidth=1.50,lineend="round") +
    geom_point(aes(x=nes_x,size=leadingEdge_n,fill=shade),shape=21,colour="grey30",stroke=.56) +
    geom_text(aes(x=nes_x,label=leadingEdge_n),size=3.64,colour=ink,fontface="bold") +
    geom_text(aes(x=-.085,label=name),hjust=1,size=4.05,colour=ink) +
    geom_text(aes(x=2.36,label=effect),size=4.00,colour=ink) +
    geom_text(aes(x=2.95,label=prob,fontface=ifelse(padj<.05,"bold","plain")),size=4.00,colour=ink) +
    annotate("text",x=-.085,y=5.99,label="Gene set (n)",hjust=1,size=3.96,fontface="bold",colour=ink) +
    annotate("text",x=2.36,y=5.99,label="NES",size=3.96,fontface="bold",colour=ink) +
    annotate("text",x=2.95,y=5.99,label="Adj. P",size=3.96,fontface="bold",colour=ink) +
    annotate("segment",x=-1.70,xend=3.22,y=5.54,yend=5.54,colour="grey78",linewidth=.38) +
    annotate("segment",x=0,xend=2.04,y=.49,yend=.49,linewidth=.4,colour=ink) +
    annotate("text",x=nes_pos(nes_ticks),y=.16,label=as.character(nes_ticks),size=3.7,colour=ink) +
    annotate("text",x=1.0,y=-.42,label="Normalized enrichment score",size=4.28,colour=ink) +
    scale_size_area(max_size=11.8,limits=c(0,max(gs$leadingEdge_n)),guide="none") +
    scale_fill_gradient(low="#F4F1EB",high="#B9835A",limits=c(0,max(gs$shade)),guide="none") +
    coord_cartesian(xlim=c(-1.75,3.27),ylim=c(-.77,6.37),expand=FALSE,clip="off") +
    theme_void() + theme(plot.margin=margin(1,6,3,4))
  p3f <- row_grid(list(profile_plot,summary_plot),heights=c(1.14,1.0))
  save_plot(p3f,"FigS3F_enrichment",8.6,7.0,"FigS3")
  
  if (identical(tolower(option_value("ora","no")),"yes")) {
    bg <- deg$gene
    ora <- bind_rows(lapply(c("Up","Down"), function(dir) {
      b <- deg$gene[deg$status==dir]
      hits <- sapply(sets,function(s) length(intersect(s,b)))
      k <- sapply(sets,function(s) length(intersect(s,bg)))
      p <- phyper(hits-1,k,length(bg)-k,length(b),lower.tail=FALSE)
      data.frame(pathway=pathways,side=dir,overlap=hits,P=p,BH=p.adjust(p,"BH"))
    }))
    export_csv(ora,"FigS3F_curated_ORA_results.csv")
    ora$pathway <- factor(ora$pathway,levels=rev(pathways))
    ora_plot <- ggplot(ora,aes(-log10(pmax(BH,1e-300)),pathway)) +
      geom_segment(aes(x=0,xend=-log10(pmax(BH,1e-300)),yend=pathway),colour="grey78",linewidth=1.25) +
      geom_point(aes(size=overlap,fill=-log10(pmax(BH,1e-300))),shape=21,colour="grey30") +
      scale_fill_gradient(low="#F4F1EB",high="#B9835A",guide="none") +
      scale_size_continuous(range=c(3,10),name="Overlap") +
      facet_wrap(~side,nrow=1) + labs(x=expression(-log[10]*"(FDR)"),y=NULL) +
      style(11) + theme(legend.position="bottom")
    save_plot(ora_plot,"FigS3F_curated_ORA_supp",7.2,4.8,"exploratory")
  }
  if (!is.null(sens)) {
    g <- by_patient(sens)
    g$y <- c(8:2,.73)
    g$face <- ifelse(g$patient=="Pooled","bold","plain")
    g$spot_text <- format(g$n_spots,big.mark=",",trim=TRUE)
    metrics <- c("rho_original","rho_no_BNIP3L_both","rho_no_BNIP3L_module")
    marks <- c(22,21,24)
    hues <- c("#7B8F6A","#B56A4A","#5C8D89")
    offsets <- c(.265,0,-.265)
    names_g <- c("Original\nscores","Both\nreduced","Composite\nreduced")
    labels_g <- c("Original scores","Both scores reduced","Composite only reduced")
    left <- min(0,floor(min(as.matrix(g[metrics]))*5)/5)
    right <- min(1,max(.8,ceiling(max(as.matrix(g[metrics]))*5)/5))
    tick <- seq(left,right,.2)
    xpos <- right+c(.14,.38,.63)
    note_x <- c(left-.39,left+.145,left+.745)
    p3g <- ggplot(g,aes(y=y)) +
      annotate("segment",x=left-.45,xend=right+.78,y=c(1.39,8.6),yend=c(1.39,8.6),
               colour="grey68",linewidth=.40) +
      annotate("segment",x=left-.45,xend=right+.78,y=seq(2.5,7.5),yend=seq(2.5,7.5),
               colour="grey92",linewidth=.28) +
      annotate("segment",x=tick,xend=tick,y=.16,yend=8.60,colour="grey90",linewidth=.30) +
      annotate("segment",x=0,xend=0,y=.16,yend=8.60,colour="grey58",linewidth=.39) +
      geom_text(aes(x=left-.445,label=patient,fontface=face),hjust=0,size=4.40,colour=ink) +
      geom_text(aes(x=left-.060,label=spot_text,fontface=face),hjust=1,size=4.20,colour=ink) +
      annotate("text",x=left-.445,y=9.12,label="Patient",hjust=0,size=4.4,fontface="bold",colour=ink) +
      annotate("text",x=left-.060,y=9.12,label="Spots",hjust=1,size=4.4,fontface="bold",colour=ink) +
      annotate("text",x=(left+right)/2,y=9.12,label="Spearman correlation",size=4.4,fontface="bold",colour=ink) +
      annotate("segment",x=left,xend=right,y=.16,yend=.16,colour=ink,linewidth=.42) +
      annotate("segment",x=tick,xend=tick,y=.16,yend=.065,colour=ink,linewidth=.40) +
      annotate("text",x=tick,y=-.23,label=ifelse(tick==0,"0",sprintf("%.1f",tick)),size=4.0,colour=ink) +
      annotate("text",x=(left+right)/2,y=-.74,label="Spearman ρ",size=4.5,colour=ink) +
      annotate("text",x=(left+right)/2+.15,y=9.95,label="bold(Sensitivity~to)~bolditalic(BNIP3L)~bold(exclusion)",parse=TRUE,
               fontface="bold",size=5.05,colour=ink) +
      coord_cartesian(xlim=c(left-.485,right+.815),ylim=c(-1.96,10.45),expand=FALSE,clip="off") +
      theme_void(base_family="sans") + theme(plot.margin=margin(4,5,3,5))
    for (i in seq_along(metrics)) {
      u <- data.frame(x=g[[metrics[i]]], yy=g$y+offsets[i], y=g$y, face=g$face, tx=xpos[i])
      p3g <- p3g +
        geom_point(data=u,aes(x=x,y=yy),shape=marks[i],size=2.96,stroke=.32,colour="grey23",fill=hues[i]) +
        geom_text(data=u,aes(x=tx,label=sprintf("%.3f",x),fontface=face),size=3.85,colour=ink) +
        annotate("text",x=xpos[i],y=9.12,label=names_g[i],lineheight=.94,fontface="bold",size=3.94,colour=ink) +
        annotate("point",x=note_x[i],y=-1.51,shape=marks[i],size=3.03,stroke=.32,colour="grey23",fill=hues[i]) +
        annotate("text",x=note_x[i]+.043,y=-1.51,label=labels_g[i],hjust=0,size=3.72,colour=ink)
    }
    save_plot(p3g,"FigS3G_BNIP3L_sensitivity",8.6,7.0,"FigS3")
  }
  
  notes <- c(paste("Analysis",analysis),"GSEA: seed 123, original 4,000-spot draw before fgsea.",
             "S3F: BH across five gene sets. The underlying gene sets are unchanged.",
             capture.output(print(gs[c("pathway","size","NES","padj","leadingEdge_n")],row.names=FALSE)),
             sens_notes(sens))
  if (scope=="changed") {
    finish(notes)
    return(invisible(NULL))
  }
  modules <- list(
    "MAMs score"=c("FUNDC1","CALR","VDAC1","ITPR3","HSPA9","MCU","MFN2","SIGMAR1","RMDN3"),
    "MQC score"=c("PINK1","PRKN","MAP1LC3B","SQSTM1","OPTN","CALCOCO2","BNIP3L"),
    "Mitophagy score"=c("FUNDC1","PINK1","PRKN","MAP1LC3B","SQSTM1","OPTN","CALCOCO2","BNIP3L"),
    "Mito dynamics score"=c("DNM1L","FIS1","MFN1","MFN2","OPA1"),
    "OXPHOS score"=c("NDUFA1","NDUFB8","SDHB","UQCRC2","COX4I1","COX5A","ATP5F1A","ATP5MC1"),
    "ER stress score"=c("CALR","HSPA5","DDIT3","ATF4","XBP1","ERN1","EDEM1")
  )
  features <- c("Hypoxia score","FUNDC1","FUNDC1-MAMs-MQC score",names(modules))
  cuts <- c("Top10%"=.10,"Top15%"=.15,"Top20%"=.20)
  stars <- function(x) ifelse(x<.001,"***",ifelse(x<.01,"**",ifelse(x<.05,"*","ns")))
  core <- bind_rows(lapply(names(cuts),function(t) {
    b <- ave(scores$hypoxia,scores$section,FUN=function(x) quantile(x,1-cuts[[t]],type=7,names=FALSE))
    data.frame(spot_id=scores$cell,sample_plot=scores$section,threshold_label=t,
               hypoxia_score=scores$hypoxia,hypoxia_cutoff=b,hypoxic_core=scores$hypoxia>=b)
  }))
  check(identical(core$hypoxic_core[core$threshold_label=="Top15%"], scores$core),
        "15% threshold disagrees with Figure 1.")
  for (k in names(cuts)) {
    part <- core[core$threshold_label==k,]
    check(nrow(part)==nrow(scores) && all(tapply(part$hypoxic_core,part$sample_plot,function(x) any(x) && any(!x))),
          "Invalid core groups at ",k)
  }
  cutfile <- "FigS3_hypoxic_core_definition_by_threshold.csv"
  if (file.exists(infile(cutfile))) {
    ref <- read_table(cutfile,c("spot_id","sample_plot","threshold_label","hypoxic_core","hypoxia_score"))
    key_id <- function(x) paste(x$spot_id,x$threshold_label)
    ix <- match(key_id(core),key_id(ref))
    check(nrow(ref)==nrow(core) && !anyNA(ix) && !anyDuplicated(key_id(ref)) &&
            all(core$sample_plot==ref$sample_plot[ix]) &&
            all(core$hypoxic_core==ref$hypoxic_core[ix]) &&
            max(abs(core$hypoxia_score-ref$hypoxia_score[ix]))<1e-6,
          "Stored S3 core assignments do not match the recomputed quantiles.")
  }
  export_csv(core,cutfile)
  counts <- core %>% group_by(threshold_label,sample_plot,hypoxic_core) %>% summarise(n=n(),.groups="drop") %>%
    group_by(threshold_label,sample_plot) %>% mutate(fraction=n/sum(n)) %>% ungroup()
  pool_file <- "FigS3_pooled_core_vs_noncore_stats.csv"
  delta_file <- "FigS3_sample_level_delta_z.csv"
  cor_file <- "FigS3_per_sample_spearman_correlation.csv"
  value_file <- "FigS3_scores_by_spot.csv"
  have_values <- full || file.exists(infile(value_file))
  if (have_values) {
    if (full) {
      vals <- data.frame(spot_id=scores$cell,sample_plot=scores$section,check.names=FALSE)
      vals[[features[1]]] <- scores$hypoxia
      vals[[features[2]]] <- st$expression("FUNDC1")[1,]
      vals[[features[3]]] <- scores$module
      mappings <- list()
      for (nm in names(modules)) {
        q <- modules[[nm]]
        ids <- st$find_genes(q)
        found <- q[!is.na(ids)]
        wanted <- if(nm=="OXPHOS score") setdiff(q,"COX5A") else q
        check(setequal(found,wanted),"Gene matching differs from S5A for ",nm)
        vals[[nm]] <- colMeans(st$expression(found))
        mappings[[nm]] <- data.frame(module=nm,query=q,matched=!is.na(ids),assay="Spatial")
      }
      export_csv(bind_rows(mappings),"FigS3_gene_mapping.csv")
    } else {
      vals <- read_table(value_file,c("spot_id","sample_plot",features))
      check(nrow(vals)==nrow(scores) && !anyDuplicated(vals$spot_id),"Expected one score row per spot.")
      vals <- vals[match(scores$cell,vals$spot_id),]
      check_patient(vals,scores$section,value_file)
      check(all(scores$section==vals$sample_plot) &&
              max(abs(vals[[features[1]]]-scores$hypoxia))<1e-6 &&
              max(abs(vals[[features[3]]]-scores$module))<1e-6,"Spot scores do not match Figure 1.")
    }
    check(all(is.finite(as.matrix(vals[,features]))),"Invalid raw spot scores.")
    export_csv(vals,value_file)
    long <- vals %>% pivot_longer(cols=all_of(features),names_to="feature_label",values_to="value") %>%
      group_by(sample_plot,feature_label) %>% mutate(value_z=as.numeric(scale(value))) %>% ungroup()
    check(all(is.finite(long$value_z)),"A feature has zero variance within a section.")
    expanded <- bind_rows(lapply(names(cuts),function(t) {
      v <- core[core$threshold_label==t,]
      w <- long
      w$threshold_label <- t
      w$hypoxic_core <- v$hypoxic_core[match(w$spot_id,v$spot_id)]
      w
    }))
    pooled <- expanded %>% group_by(threshold_label,feature_label) %>% summarise(
      n_core=sum(hypoxic_core),n_noncore=sum(!hypoxic_core),
      mean_core_z=mean(value_z[hypoxic_core]),mean_noncore_z=mean(value_z[!hypoxic_core]),
      delta_z=mean_core_z-mean_noncore_z,
      p_value=wilcox.test(value_z[hypoxic_core],value_z[!hypoxic_core],
                          alternative="two.sided",exact=FALSE,correct=TRUE)$p.value,.groups="drop") %>%
      mutate(p_adj=p.adjust(p_value,"BH"),sig_label=stars(p_adj))
    delta <- expanded %>% group_by(threshold_label,sample_plot,feature_label) %>% summarise(
      mean_core_z=mean(value_z[hypoxic_core]),mean_noncore_z=mean(value_z[!hypoxic_core]),
      delta_z=mean_core_z-mean_noncore_z,n_core=sum(hypoxic_core),n_noncore=sum(!hypoxic_core),.groups="drop")
    corr <- bind_rows(lapply(pre,function(id) {
      sub <- vals[vals$sample_plot==id,]
      bind_rows(lapply(features[-1],function(q) {
        fit <- cor.test(sub[[features[1]]],sub[[q]],method="spearman",exact=FALSE,alternative="two.sided")
        data.frame(sample_plot=id,feature_label=q,n_spots=nrow(sub),rho=unname(fit$estimate),p_value=fit$p.value)
      }))
    })) %>% mutate(p_adj=p.adjust(p_value,"BH"),sig_label=stars(p_adj))
  } else {
    pooled <- read_table(pool_file,c("threshold_label","feature_label","delta_z","n_core","n_noncore","p_value","p_adj"))
    delta <- read_table(delta_file,c("threshold_label","sample_plot","feature_label","delta_z","n_core","n_noncore"))
    corr <- read_table(cor_file,c("sample_plot","feature_label","rho","p_value","p_adj"))
  }
  check(nrow(pooled)==27L && nrow(delta)==189L && nrow(corr)==56L &&
          setequal(features,pooled$feature_label) && setequal(features,delta$feature_label) &&
          setequal(features[-1],corr$feature_label) && setequal(corr$sample_plot,pre) &&
          setequal(delta$sample_plot,pre) && setequal(pooled$threshold_label,names(cuts)) &&
          setequal(delta$threshold_label,names(cuts)) &&
          !anyDuplicated(pooled[,c("feature_label","threshold_label")]) &&
          !anyDuplicated(delta[,c("sample_plot","feature_label","threshold_label")]) &&
          !anyDuplicated(corr[,c("sample_plot","feature_label")]),"Unexpected S3 feature or section keys.")
  for (q in list(pooled,corr)) check(max(abs(p.adjust(q$p_value,"BH")-q$p_adj))<1e-9,
                                     "Unexpected BH correction family in S3.")
  check(identical(as.integer(corr$n_spots),as.integer(pre_n[as.character(corr$sample_plot)])),
        "S3E section counts do not match the 7 pretreatment sections.")
  check(all(is.finite(delta$delta_z)) && all(is.finite(pooled$delta_z)) &&
          all(is.finite(corr$rho)), "Nonfinite S3 summaries.")
  sizes <- table(core$threshold_label[core$hypoxic_core])
  check(all(pooled$n_core == as.numeric(sizes[pooled$threshold_label])) &&
          all(pooled$n_core+pooled$n_noncore==nrow(scores)),"Incorrect pooled spot counts.")
  dcounts <- counts[counts$hypoxic_core,]
  m <- match(paste(delta$threshold_label,delta$sample_plot),paste(dcounts$threshold_label,dcounts$sample_plot))
  check(all(dcounts$n[m]==delta$n_core) && all(delta$n_core+delta$n_noncore==pre_n[delta$sample_plot]),
        "Incorrect section-level spot counts.")
  pooled$sig_label <- stars(pooled$p_adj)
  corr$sig_label <- stars(corr$p_adj)
  export_csv(pooled,pool_file)
  export_csv(delta,delta_file)
  export_csv(corr,cor_file)
  if (have_values && file.exists(infile(pool_file)) && file.exists(infile(cor_file))) {
    compare <- function(current,file,fields,metric) {
      original <- read_table(file,c(fields,metric,"p_adj"))
      key <- function(x) do.call(paste,x[fields])
      j <- match(key(current),key(original))
      check(!anyNA(j),"Different archived S3 keys in ",file)
      z <- current[fields]
      z$estimate <- current[[metric]]
      z$archived_estimate <- original[[metric]][j]
      z$BH <- current$p_adj
      z$archived_BH <- original$p_adj[j]
      export_csv(z,paste0("check_",file))
      if (max(abs(z$estimate-z$archived_estimate))>1e-5 || any(stars(z$BH)!=stars(z$archived_BH)))
        warning("S3 values differ from ",file,". Review the comparison table.")
    }
    compare(pooled,pool_file,c("feature_label","threshold_label"),"delta_z")
    compare(corr,cor_file,c("feature_label","sample_plot"),"rho")
  }
  
  top_lab <- setNames(c("Top 10%","Top 15%","Top 20%"),names(cuts))
  short_top <- setNames(c("10%","15%","20%"),names(cuts))
  feat_lab <- setNames(c("Hypoxia","FUNDC1","FUNDC1–MAMs/MQC","MAMs","MQC","Mitophagy",
                         "Mitochondrial dynamics","OXPHOS","ER stress"),features)
  counts$patient <- factor(patient_of(counts$sample_plot),levels=pt_levels)
  p3a <- ggplot(counts,aes(patient,fraction,fill=hypoxic_core)) +
    geom_col(width=.68,colour=NA) +
    facet_wrap(~threshold_label,nrow=1,labeller=labeller(threshold_label=top_lab)) +
    scale_fill_manual(values=c("FALSE"="grey82","TRUE"=red),breaks=c(FALSE,TRUE),
                      labels=c("Remaining spots","Hypoxic core"),name=NULL) +
    scale_y_continuous(labels=scales::label_percent(accuracy=1),breaks=seq(0,1,.25),
                       expand=expansion(mult=c(0,.02))) +
    labs(x=NULL,y="Fraction of spots") +
    style(11.7)+theme(panel.spacing.x=grid::unit(15,"pt"),legend.position="top",
                      axis.ticks.x=element_blank(),legend.key.size=grid::unit(10,"pt"),
                      legend.margin=margin(0,0,4,0),strip.text=element_text(margin=margin(b=6)))
  save_plot(p3a,"FigS3A_core_threshold_definition",10.8,4.0,"FigS3")
  if (have_values) {
    vals15 <- expanded %>% filter(threshold_label=="Top15%") %>% mutate(
      region=factor(ifelse(hypoxic_core,"Hypoxic core","Remaining spots"),
                    levels=c("Remaining spots","Hypoxic core")),
      feature_label=factor(feature_label,levels=features))
    p3b <- ggplot(vals15,aes(region,value_z,fill=region)) +
      geom_hline(yintercept=0,linewidth=.29,linetype="32",colour="grey72") +
      geom_boxplot(width=.54,outlier.size=.32,outlier.alpha=.46,linewidth=.36,colour="grey23") +
      facet_wrap(~feature_label,scales="free_y",ncol=3,labeller=labeller(feature_label=feat_lab)) +
      scale_fill_manual(values=c("Remaining spots"="grey82","Hypoxic core"=red),name=NULL) +
      labs(title="Hypoxic core versus remaining spots (top 15%)",x=NULL,y="Within-section z score") +
      style(11.6)+theme(legend.position="top",axis.text.x=element_blank(),axis.ticks.x=element_blank(),
                        panel.spacing=grid::unit(12,"pt"),plot.title=element_text(hjust=.5,face="bold"))
    save_plot(p3b,"FigS3B_core_vs_noncore_boxplot_Top15",10.8,8.8,"FigS3")
  }
  pooled$feature_label <- factor(pooled$feature_label,levels=rev(features))
  delta$feature_label <- factor(delta$feature_label,levels=features)
  delta$patient <- factor(patient_of(delta$sample_plot),levels=rev(pt_levels))
  corr$feature_label <- factor(corr$feature_label,levels=features[-1])
  corr$patient <- factor(patient_of(corr$sample_plot),levels=rev(pt_levels))
  delta_palette <- function() scale_colour_gradient2(low=sage,mid="grey92",high=red,midpoint=0,name="ΔZ")
  pooled$display <- paste0(ifelse(pooled$delta_z>0 & pooled$delta_z<.001,sprintf("%.4f",pooled$delta_z),
                                  sprintf("%.3f",pooled$delta_z)),"  ",pooled$sig_label)
  p3c <- ggplot(pooled,aes(threshold_label,feature_label)) +
    geom_point(aes(size=abs(delta_z),colour=delta_z),alpha=.97,position=position_nudge(x=-.235)) +
    geom_text(aes(label=display),colour=ink,size=3.14,hjust=0,nudge_x=-.062) +
    delta_palette()+scale_size_continuous(range=c(2.3,8.0),name="|ΔZ|",breaks=c(.5,1,1.5)) +
    scale_x_discrete(labels=top_lab)+scale_y_discrete(labels=feat_lab) +
    labs(title="Pooled differences (ΔZ) across thresholds",x="Hypoxic-core definition",y=NULL) +
    style(11.7)+theme(legend.position="right",panel.grid.major.x=element_blank(),
                      axis.line.y=element_blank(),axis.ticks.y=element_blank(),
                      plot.title=element_text(hjust=.5,face="bold"),legend.box="vertical",legend.spacing.y=grid::unit(.08,"cm"),
                      legend.key.height=grid::unit(10,"pt"))
  save_plot(p3c,"FigS3C_robustness_deltaZ_summary",8.6,6.4,"FigS3")
  p3d <- ggplot(delta,aes(threshold_label,patient,size=abs(delta_z),colour=delta_z)) +
    geom_point(alpha=.97) +
    facet_wrap(~feature_label,ncol=3,labeller=labeller(feature_label=feat_lab)) + delta_palette() +
    scale_x_discrete(labels=short_top)+scale_size_continuous(range=c(1.6,5.55),name="|ΔZ|") +
    labs(title="Core versus remaining spots by patient",x="Top fraction of spots ranked by hypoxia score",y="Patient") +
    style(11.4)+theme(axis.ticks=element_blank(),axis.line=element_blank(),
                      panel.grid.major.y=element_line(linewidth=.25,colour="grey93"),
                      panel.grid.major.x=element_line(linewidth=.22,colour="grey94"),
                      panel.spacing=grid::unit(13,"pt"),plot.title=element_text(hjust=.5,face="bold"))
  save_plot(p3d,"FigS3D_sample_level_deltaZ_dotplot",11.5,8.6,"FigS3")
  corr$printed <- sprintf("%.2f",corr$rho)
  corr$printed[corr$printed=="-0.00"] <- "0.00"
  corr$contrast <- ifelse(abs(corr$rho)>.70,"white",ink)
  tile_lab <- setNames(c("FUNDC1","FUNDC1–\nMAMs/MQC","MAMs","MQC","Mitophagy",
                         "Mitochondrial\ndynamics","OXPHOS","ER stress"),features[-1])
  p3e <- ggplot(corr,aes(feature_label,patient,fill=rho)) +
    geom_tile(colour="white",linewidth=.64) +
    geom_text(aes(label=printed,colour=contrast),size=3.60,nudge_y=.075) +
    geom_text(aes(label=sig_label,colour=contrast),size=2.85,nudge_y=-.223) +
    scale_x_discrete(labels=tile_lab,expand=c(0,0),position="top") +
    scale_y_discrete(expand=c(0,0)) + scale_colour_identity() +
    scale_fill_gradient2(low=sage,mid="grey96",high=red,midpoint=0,limits=c(-1,1),
                         name="Spearman ρ",breaks=c(-1,-.5,0,.5,1),guide=guide_colourbar(
                           barheight=grid::unit(38,"mm"),barwidth=grid::unit(3.2,"mm"))) +
    labs(title="Within-section correlations with hypoxia score",x=NULL,y="Patient") +
    style(11.6)+theme(axis.text.x=element_text(size=9.6,lineheight=.98,margin=margin(b=6)),
                      axis.line=element_blank(),axis.ticks=element_blank(),
                      legend.title=element_text(size=9.8),legend.position="right",
                      plot.title=element_text(hjust=.5,face="bold",margin=margin(b=12)))
  save_plot(p3e,"FigS3E_per_sample_correlation",10.6,5.8,"FigS3")
  
  combine3 <- function(b) {
    has_g <- !is.null(sens)
    fg <- if (has_g) row_grid(list(p3f,p3g),ncol=2,tags=c("F","G")) else p3f
    row_grid(list(p3a,b,p3c,p3d,p3e,fg),heights=c(3.6,6.80,4.80,7.55,5.25,6.00),
             tags=c(LETTERS[1:5],if (has_g) "" else "F"))
  }
  if (have_values)
    save_composite(combine3(p3b),"FigS3_hypoxic_core_robustness_combined",13.5,34,"FigS3")
  if (!have_values) message("S3B and the combined S3 require all nine spot-level features. Use the RDS or ",value_file,".")
  finish(c(notes,"Analysis and QC restricted to 7 pretreatment sections (19,848 spots).",
           paste("S1 generated",s1_ok),layout_errors,
           paste("S2 generated",has_maps),paste("S3B generated",have_values),
           paste("S3 statistics",if(have_values) "recomputed" else "archived summaries with BH checks"),
           "BH families: 27 pooled comparisons and 56 within-section correlations.",
           paste("Core counts",paste(names(sizes),as.vector(sizes),collapse=", "))))
  
})()
