# Figure 6B–H | Bulk RNA-seq
# Rscript Fig6_main.R --root=/path/to/project --mode=saved

local({
  project_hint <- ""
  
  # Panel and pathway definitions
  scope <- "main"
  figure_dir <- "Fig6"
  panel_ids <- c("6B", "6C", "6D", "6E", "6F", "6G", "6H")
  panel_plan <- data.frame(
    panel=panel_ids, scope=scope, stem=paste0("Fig",panel_ids),
    width=c(1650, 1600, 1980, 2000, 2280, 2000, 2280),
    height=c(1350, 1400, 1560, 1700, 1440, 1400, 1440),
    dpi=c(300, 200, 300, 220, 300, 220, 300),
    stringsAsFactors=FALSE
  )
  pathways <- data.frame(
    pathway=c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
              "HALLMARK_HYPOXIA",
              "HALLMARK_INFLAMMATORY_RESPONSE",
              "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
              "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
    label=c("EMT", "HYPOXIA", "INFLAMMATORY_RESPONSE", "ROS_PATHWAY", "OXIDATIVE_PHOSPHORYLATION"),
    stringsAsFactors=FALSE
  )
  # Options, input tables and file checks
  fail <- function(...) stop(paste0(...), call. = FALSE)
  assert <- function(x, ...) if (!isTRUE(x)) fail(...)
  need <- function(pkgs) {
    missing <- pkgs[!vapply(pkgs, function(p) nzchar(system.file(package = p)), logical(1))]
    if (length(missing)) fail("Missing packages: ", paste(missing, collapse = ", "),
                              ". Check the R package dependencies.")
  }
  tab <- function(file) read.delim(file, check.names = FALSE, comment.char = "",
                                   quote = "", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  argval <- function(k, default = "") {
    a <- commandArgs(TRUE)
    p <- paste0("--", k, "=")
    hit <- a[startsWith(a, p)]
    if (length(hit) > 1) fail("Repeated --", k)
    if (length(hit)) return(substring(hit, nchar(p) + 1L))
    val <- Sys.getenv(paste0("FIG6_", toupper(gsub("-", "_", k))), unset = default)
    if(nzchar(val)) val else default
  }
  numeric_option <- function(k, def, minimum, maximum) {
    x <- suppressWarnings(as.numeric(argval(k, as.character(def))))
    assert(is.finite(x) && x == floor(x) && x >= minimum && x <= maximum, "Invalid --", k)
    as.integer(x)
  }
  choice <- function(k, def, valid) {
    x <- argval(k, def)
    assert(x %in% valid, "Invalid --", k, ". Choices: ", paste(valid, collapse = ", "))
    x
  }
  real <- function(p) normalizePath(path.expand(p), winslash = "/", mustWork = TRUE)
  read_input <- function(file) {
    sig <- as.integer(readBin(file, "raw", n = 8))
    assert(length(sig) >= 4, "Empty file: ", basename(file))
    if (all(sig[1:4] == c(208,207,17,224)) || all(sig[1:4] == c(80,75,3,4))) {
      need("readxl")
      fn <- if (sig[1] == 208) readxl::read_xls else readxl::read_xlsx
      a <- as.data.frame(fn(file, col_types = "text", .name_repair = "minimal"), check.names = FALSE)
    } else {
      hd <- readLines(file, n = 20, warn = FALSE)
      first <- which(!grepl("^(#|\\s*$)", hd))[1]
      assert(is.finite(first), "No tabular header: ", basename(file))
      sep <- if (grepl("\t", hd[first], fixed = TRUE)) "\t" else ","
      a <- read.table(file, sep = sep, header = TRUE, check.names = FALSE, comment.char = "",
                      colClasses = "character", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM",
                      quote = if(sep=="," || startsWith(hd[first],'"')) '"' else "",
                      skip = first - 1, fill = FALSE, na.strings = c("", "NA"))
    }
    names(a) <- trimws(sub("^\ufeff", "", names(a)))
    assert(!anyDuplicated(names(a)) && nrow(a) > 0, "Duplicate columns or empty table: ", basename(file))
    a
  }
  uint <- function(x) sum(as.double(as.integer(x)) * 256^rev(seq_along(x)-1L))
  png_info <- function(file) {
    x <- readBin(file,"raw",n=65536L)
    assert(length(x)>32L && all(as.integer(x[1:8])==c(137,80,78,71,13,10,26,10)),
           "Invalid PNG: ",basename(file))
    i <- 9L
    dpi <- NA_real_
    while (i+11L<=length(x)) {
      len <- uint(x[i+0:3])
      tag <- rawToChar(x[i+4:7])
      if (tag=="IDAT" || i+len+11>length(x)) break
      if (tag=="pHYs" && len==9L && as.integer(x[i+16L])==1L) {
        dpi <- round(uint(x[i+8:11])*.0254,2)
        break
      }
      i <- i+len+12L
    }
    c(w=uint(x[17:20]),h=uint(x[21:24]),dpi=dpi)
  }
  pdf_info <- function(file) {
    x <- readBin(file,"raw",n=as.integer(min(4000000,file.size(file))))
    x[x<as.raw(32) | x>as.raw(126)] <- charToRaw(" ")
    y <- rawToChar(x)
    z <- regmatches(y,regexpr("/MediaBox\\s*\\[[^]]+\\]",y,perl=TRUE))
    if (!length(z)) return(c(w=NA_real_,h=NA_real_))
    a <- as.numeric(strsplit(trimws(gsub("/MediaBox|\\[|\\]"," ",z)),"\\s+")[[1]])
    if (length(a)!=4 || any(!is.finite(a))) return(c(w=NA_real_,h=NA_real_))
    c(w=a[3]-a[1],h=a[4]-a[2])
  }
  pdf_pages <- function(file) {
    con <- file(file,open="rb")
    on.exit(close(con))
    seek(con,max(0,file.size(file)-262144),origin="start")
    raw <- readBin(con,"raw",n=262144L)
    raw[raw<as.raw(32) | raw>as.raw(126)] <- charToRaw(" ")
    txt <- rawToChar(raw)
    m <- regmatches(txt,regexec("/Type */Pages[^>]*?/Count +([0-9]+)",txt,perl=TRUE))[[1]]
    if (length(m)!=2L) return(NA_integer_)
    as.integer(m[2])
  }
  
  # Project layout and packages
  study <- data.frame(sample=c(paste0("H_shRNA",1:3),paste0("H_shF",1:3)),
                      group=rep(c("Hypoxia_shRNA","Hypoxia_shFUNDC1"),each=3))
  groups <- unique(study$group)
  first_file <- function(dir, paths, label, optional=FALSE) {
    x <- file.path(dir,paths)
    found <- x[file.exists(x) & !dir.exists(x)]
    if (!length(found)) {
      if (optional) return("")
      fail("Missing ",label,". Check ",x[1])
    }
    found[1]
  }
  script_dir <- function() {
    sources <- vapply(sys.frames(),function(envir) {
      f <- envir$ofile
      if(is.character(f) && length(f)==1L) f else ""
    },character(1))
    cli <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
    candidates <- c(rev(sources[nzchar(sources)]),cli)
    ok <- candidates[file.exists(candidates)]
    if(length(ok)) dirname(real(ok[1])) else getwd()
  }
  input_layout <- list(
    de=c("05_deseq2/DEG_all.tsv","DEG_all.tsv"),
    v=c("05_deseq2/vst_matrix.tsv","vst_matrix.tsv","05_deseq2/vsd.rds","05_deseq2/dds.rds"),
    up="06_enrichment/ego_up.rds",dn="06_enrichment/ego_dn.rds",
    hall="06_enrichment/gsea_hallmark.rds",
    input=c("03_data/counts_raw.rds","03_data/counts_raw.tsv",
            file.path("02_input",c("vendor_unzip","vendor_key_tables"),"3.Quant/1.Count/gene_count.xls"))
  )
  default_mode <- function() choice("mode","auto",c("auto","saved","enrich","refit"))
  project_path <- function(p) {
    p <- path.expand(trimws(p))
    if(!nzchar(p)) return("")
    if(file.exists(p) && !dir.exists(p)) p <- dirname(p)
    if(!dir.exists(p)) return("")
    p <- real(p)
    if(basename(p) %in% c("05_deseq2","06_enrichment","03_data","07_figures","99_logs","code","Code") &&
       !(file.exists(file.path(p,"DEG_all.tsv")) && dir.exists(file.path(p,"06_enrichment")))) {
      if(basename(p)=="06_enrichment" && basename(dirname(p))=="06_enrichment")
        p <- dirname(p)
      p <- dirname(p)
    }
    p
  }
  project_files <- function(root) {
    paths <- input_layout
    en <- c("up","dn","hall")
    if(!any(file.exists(file.path(root,unlist(paths[en])))) &&
       dir.exists(file.path(root,"06_enrichment","06_enrichment")))
      for(k in en) paths[[k]] <- file.path("06_enrichment",paths[[k]])
    out <- vapply(paths,function(z) first_file(root,z,"input",TRUE),character(1))
    if(nzchar(argval("counts")) && file.exists(path.expand(argval("counts"))) &&
       !dir.exists(path.expand(argval("counts")))) out["input"] <- real(argval("counts"))
    out
  }
  inspect_project <- function(root,requested) {
    files <- project_files(root)
    saved <- c("de","v","up","dn","hall")
    mode <- if(requested!="auto") requested else if(any(nzchar(files[saved]))) "saved" else "refit"
    required <- switch(mode,saved=saved,enrich=c("de","v"),refit="input")
    missing <- required[!nzchar(files[required])]
    present <- sum(nzchar(files[required]))
    list(root=root,files=files,mode=mode,missing=missing,present=present)
  }
  project_description <- function(p) {
    if(is.null(p)) return("")
    missing <- vapply(input_layout[p$missing],function(x) paste(x,collapse=" OR "),character(1))
    paste0("\nClosest folder: ",p$root,"\nMissing input(s):\n  ",paste(missing,collapse="\n  "))
  }
  find_project <- function() {
    requested <- default_mode()
    explicit <- trimws(argval("root"))
    if(explicit %in% c("/path/to/Project_FUNDC1_Hypoxia","/path/to/project")) explicit <- ""
    prior <- get0("proj_root",envir=.GlobalEnv,inherits=FALSE,ifnotfound="")
    if(!is.character(prior) || length(prior)!=1L || is.na(prior)) prior <- ""
    if(nzchar(explicit)) {
      bases <- explicit
    } else {
      here <- unique(c(script_dir(),getwd()))
      if(interactive() && requireNamespace("rstudioapi",quietly=TRUE)) {
        editor <- tryCatch(rstudioapi::getSourceEditorContext()$path,error=function(e) "")
        if(isTRUE(nzchar(editor,keepNA=TRUE)) && length(editor)==1L) here <- c(here,dirname(editor))
      }
      bases <- c(project_hint,prior,here)
      for(i in seq_len(4L)) {
        here <- dirname(here)
        bases <- c(bases,here)
      }
    }
    bases <- unique(bases[!is.na(bases) & nzchar(bases)])
    candidates <- unique(vapply(bases,project_path,character(1),USE.NAMES=FALSE))
    candidates <- candidates[nzchar(candidates)]
    best <- NULL
    raw <- NULL
    seen <- character()
    for(base in candidates) {
      for(q in c(base,file.path(base,"Project_FUNDC1_Hypoxia"),
                 file.path(base,"RNA-seq","Project_FUNDC1_Hypoxia"))) {
        if(!dir.exists(q) || q %in% seen) next
        seen <- c(seen,q)
        x <- inspect_project(real(q),requested)
        if(!length(x$missing)) {
          if(requested!="auto" || x$mode=="saved") return(x)
          if(is.null(raw)) raw <- x
        } else if(x$present>0L && (is.null(best) || x$present>best$present)) best <- x
      }
    }
    if(!is.null(raw) && is.null(best)) return(raw)
    msg <- paste0("No complete RNA-seq project for mode ",requested,".",
                  if(nzchar(explicit)) paste0("\nRequested folder: ",explicit) else "",
                  "\nWorking directory: ",getwd(),project_description(best),
                  "\nSet FIG6_ROOT to the parent of 05_deseq2 and 06_enrichment.",
                  "\nIf needed, extract 06_enrichment.zip there first.")
    if(!interactive() || requested=="refit" || any(startsWith(commandArgs(TRUE),"--root="))) fail(msg)
    message(msg,"\nSelect 05_deseq2/DEG_all.tsv in the project folder.")
    selected <- tryCatch(file.choose(),error=function(e) "")
    if(!length(selected) || !nzchar(selected) || !file.exists(selected)) fail(msg)
    assert(basename(selected)=="DEG_all.tsv","Please select the DEG_all.tsv file.")
    root <- project_path(selected)
    picked <- inspect_project(root,requested)
    assert(!length(picked$missing),"Incomplete selected project.",project_description(picked))
    assert(nzchar(picked$files["de"]) && identical(real(selected),real(picked$files["de"])),
           "Selected file differs from 05_deseq2/DEG_all.tsv. Select the project copy.")
    Sys.setenv(FIG6_ROOT=root)
    message("Using the selected FIG6_ROOT for this R session.")
    picked
  }
  paths <- function(project) {
    root <- project$root
    mode <- project$mode
    f <- project$files
    de <- f[["de"]]
    v <- f[["v"]]
    up <- f[["up"]]
    dn <- f[["dn"]]
    hall <- f[["hall"]]
    inp <- f[["input"]]
    if(mode=="refit" && nzchar(argval("counts"))) {
      inp <- real(argval("counts"))
      assert(!dir.exists(inp),"--counts must be a matrix file.")
    }
    metadata <- first_file(root,c("03_data/meta.rds","03_data/meta.tsv","01_meta/sample_sheet.tsv",
                                  "01_meta/meta.rds"),"metadata",TRUE)
    out <- path.expand(argval("out",if(mode=="saved") root else file.path(root,paste0("Fig6_",mode))))
    assert(nzchar(out),"Empty FIG6_OUT.")
    if(mode!="saved" && dir.exists(out) && identical(real(out),root))
      fail("For a new analysis use a separate FIG6_OUT, or omit --out to use Fig6_",mode,"/.")
    files <- c(if(nzchar(metadata)) c(metadata=metadata),
               if(mode=="refit") c(counts=inp) else c(DEG_all=de,VST=v),
               if(nzchar(argval("symbols"))) c(symbols=real(argval("symbols"))),
               if(mode!="saved" && nzchar(argval("hallmark"))) c(hallmark=real(argval("hallmark"))),
               if(mode=="saved") c(ego_up=up,ego_dn=dn,gsea_hallmark=hall))
    list(root=root,out=out,mode=mode,meta=metadata,input=inp,de=de,v=v,up=up,dn=dn,hall=hall,files=files)
  }
  requirements <- function(p) {
    pkgs <- c("data.table","pheatmap","ggplot2","DOSE","matrixStats","ggrepel","RColorBrewer")
    if(!nzchar(argval("symbols")) || p$mode!="saved") pkgs <- c(pkgs,"org.Hs.eg.db","AnnotationDbi")
    if(p$mode=="refit" || (p$mode!="refit" && endsWith(p$v,".rds")))
      pkgs <- c(pkgs,"DESeq2","SummarizedExperiment")
    if(p$mode!="saved") pkgs <- c(pkgs,"GO.db","fgsea","clusterProfiler","BiocParallel",
                                  if(!nzchar(argval("hallmark"))) "msigdbr")
    need(unique(pkgs))
    suppressPackageStartupMessages({
      library(data.table)
      library(ggplot2)
      loadNamespace("DOSE")
    })
    if(!nzchar(argval("symbols")) && as.character(utils::packageVersion("org.Hs.eg.db"))!="3.20.0")
      message("Reference annotation: org.Hs.eg.db 3.20.0. Current version: ",as.character(utils::packageVersion("org.Hs.eg.db")),".")
  }
  
  # Study design, DESeq2 and VST
  read_meta <- function(p) {
    if(!nzchar(p$meta)) {
      message("Using the six-library sample design.")
      meta <- study
    } else if(endsWith(p$meta,".rds")) meta <- as.data.frame(readRDS(p$meta)) else meta <- tab(p$meta)
    assert(all(c("sample","group") %in% names(meta)) && nrow(meta)==6L &&
             setequal(meta$sample,study$sample) && !anyDuplicated(meta$sample),"Wrong sample sheet.")
    assert(all(as.character(meta$group)==study$group[match(meta$sample,study$sample)]),
           "Unexpected sample-to-group assignment.")
    meta <- data.frame(sample=as.character(meta$sample),group=factor(meta$group,levels=groups))
    rownames(meta) <- meta$sample
    meta
  }
  count_input <- function(p) {
    if(endsWith(p$input,".rds")) {
      x <- as.matrix(readRDS(p$input))
    } else {
      d <- read_input(p$input)
      sam <- grep("^H_sh(F|RNA)[0-9]+$",names(d),value=TRUE)
      assert(setequal(sam,study$sample),"Expected H_shRNA1-3 and H_shF1-3.")
      id <- intersect(c("Geneid","GeneID","gene_id","gene","Gene","ID"),names(d))
      assert(length(id)>0L,"Missing gene ID column.")
      x <- as.matrix(d[,sam,drop=FALSE])
      rownames(x) <- d[[id[1]]]
    }
    assert(nrow(x)>0 && ncol(x)==6 && setequal(colnames(x),study$sample) && !is.null(rownames(x)) &&
             !anyNA(rownames(x)) && all(nzchar(rownames(x))) && !anyDuplicated(rownames(x)),
           "Empty, duplicated or invalid gene or sample identifier.")
    suppressWarnings(storage.mode(x) <- "double")
    assert(all(is.finite(x)) && all(x>=0 & x==round(x) & x<=.Machine$integer.max) &&
             all(colSums(x)>0),"Use raw nonnegative integer counts. No rounding or imputation.")
    storage.mode(x) <- "integer"
    x
  }
  write_dt <- function(x,file) {
    dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
    data.table::fwrite(x,file,sep="\t",quote=FALSE,na="NA")
  }
  write_mat <- function(mat,file) write_dt(data.table::as.data.table(mat,keep.rownames="gene"),file)
  make_dirs <- function(root) {
    for (f in c("01_meta","03_data","05_deseq2",
                "06_enrichment",file.path("07_figures",figure_dir),"99_logs")) dir.create(file.path(root,f),recursive=TRUE,showWarnings=FALSE)
  }
  refit <- function(x,meta,out) {
    meta <- meta[colnames(x),,drop=FALSE]
    assert(identical(meta$sample,colnames(x)),"Metadata alignment failed.")
    write_dt(study,file.path(out,"01_meta","sample_sheet.tsv"))
    dir <- file.path(out,"03_data")
    saveRDS(meta,file.path(dir,"meta.rds"))
    write_dt(meta,file.path(dir,"meta.tsv"))
    saveRDS(x,file.path(dir,"counts_raw.rds"))
    write_mat(x,file.path(dir,"counts_raw.tsv"))
    dds <- DESeq2::DESeqDataSetFromMatrix(x,meta,design=~group)
    dds <- dds[rowSums(x)>=10L,]
    dds <- DESeq2::DESeq(dds)
    result <- DESeq2::results(dds,contrast=c("group",groups[2],groups[1]))
    de <- data.table::as.data.table(as.data.frame(result),keep.rownames="gene")
    data.table::setcolorder(de,c(setdiff(names(de),"gene"),"gene"))
    de <- de[order(padj,pvalue,na.last=TRUE)]
    significant <- de[!is.na(padj) & padj<.05 & abs(log2FoldChange)>1]
    vsd <- DESeq2::vst(dds,blind=FALSE)
    v <- SummarizedExperiment::assay(vsd)
    dir <- file.path(out,"05_deseq2")
    saveRDS(dds,file.path(dir,"dds.rds"))
    saveRDS(vsd,file.path(dir,"vsd.rds"))
    write_dt(de,file.path(dir,"DEG_all.tsv"))
    write_dt(significant,file.path(dir,"DEG_sig_padj0.05_LFC1.tsv"))
    write_mat(v,file.path(dir,"vst_matrix.tsv"))
    list(de=de,v=v,vsd=vsd,meta=meta)
  }
  read_model <- function(p,meta) {
    de <- data.table::fread(p$de)
    vsd <- NULL
    if (endsWith(p$v,".rds")) {
      vsd <- readRDS(p$v)
      if(basename(p$v)=="dds.rds") vsd <- DESeq2::vst(vsd,blind=FALSE)
      v <- SummarizedExperiment::assay(vsd)
      md <- as.data.frame(SummarizedExperiment::colData(vsd))
      if("group" %in% names(md)) assert(all(as.character(md$group)==as.character(meta[colnames(v),"group"])),
                                        "VST object group labels disagree with metadata.")
    } else {
      a <- data.table::fread(p$v)
      v <- as.matrix(a[,setdiff(names(a),"gene"),with=FALSE])
      rownames(v) <- a$gene
    }
    assert(!is.null(rownames(v)) && !anyNA(rownames(v)) && all(nzchar(rownames(v))) &&
             setequal(colnames(v),study$sample) && ncol(v)==6 && !anyDuplicated(rownames(v)) &&
             all(is.finite(v)), "Invalid VST input.")
    assert(all(c("gene","padj","log2FoldChange","pvalue","lfcSE") %in% names(de)) &&
             !anyNA(de$gene) && !anyDuplicated(de$gene) && setequal(de$gene,rownames(v)),"DEG and VST row identifiers differ.")
    list(de=de,v=v,vsd=vsd,meta=meta[colnames(v),,drop=FALSE])
  }
  pca_data <- function(m) {
    if(!is.null(m$vsd) && "group" %in% names(SummarizedExperiment::colData(m$vsd))) {
      a <- DESeq2::plotPCA(m$vsd,intgroup="group",ntop=500,returnData=TRUE)
      a$group <- factor(a$group,levels=groups)
      return(a)
    }
    k <- head(order(matrixStats::rowVars(m$v),decreasing=TRUE),500)
    z <- prcomp(t(m$v[k,,drop=FALSE]))
    a <- data.frame(z$x[,1:2,drop=FALSE],group=m$meta$group,name=m$meta$sample)
    attr(a,"percentVar") <- (z$sdev^2/sum(z$sdev^2))[1:2]
    a
  }
  
  # GO biological processes and Hallmark GSEA
  de_sets <- function(de) {
    ok <- is.finite(de$padj) & de$padj<.05 & is.finite(de$log2FoldChange)
    l <- de$log2FoldChange
    cut <- abs(l)>1
    list(up=unique(de$gene[ok & cut & l>0]),dn=unique(de$gene[ok & cut & l<0]),
         boundary=de$gene[ok & abs(l)==1])
  }
  go_id <- function(ids) {
    v <- unique(sub("\\..*$","",ids[!is.na(ids) & nzchar(ids)]))
    assert(length(v)>0,"Empty GO input. Check the fit and sample labels.")
    to <- function(x,k) {
      if (!length(x)) return(character())
      clusterProfiler::bitr(x,fromType=k,toType="ENTREZID",OrgDb=org.Hs.eg.db::org.Hs.eg.db)$ENTREZID
    }
    ens <- grepl("^ENSG",v)
    unique(c(to(v[ens],"ENSEMBL"),to(v[!ens],"SYMBOL")))
  }
  go_bp <- function(ids) {
    clusterProfiler::enrichGO(gene=go_id(ids),OrgDb=org.Hs.eg.db::org.Hs.eg.db,keyType="ENTREZID",
                              ont="BP",pAdjustMethod="BH",qvalueCutoff=.05,readable=TRUE)
  }
  focus_go <- function(ego) {
    kw <- c("extracellular matrix","extracellular structure","collagen","metallopeptidase",
            "matrix disassembly","angiogenesis","vasculature","blood vessel",
            "migration","motility","invasion","cytokine","chemokine","inflammatory")
    d <- as.data.frame(ego)
    hit <- Reduce("|",lapply(kw,function(k) grepl(k,d$Description,ignore.case=TRUE)))
    a <- d[hit,,drop=FALSE]
    a <- head(a[order(a$p.adjust),,drop=FALSE],15)
    a$GeneRatioNum <- as.numeric(sub("/.*","",a$GeneRatio))/as.numeric(sub(".*/","",a$GeneRatio))
    a$Description <- factor(a$Description,levels=rev(a$Description))
    a
  }
  entrez_rank <- function(de) {
    rank_score <- if ("stat" %in% names(de) && !all(is.na(de$stat))) {
      de$stat
    } else {
      sign(de$log2FoldChange) * -log10(pmax(de$pvalue,1e-300))
    }
    names(rank_score) <- sub("\\..*$","",de$gene)
    rank_score <- sort(rank_score[is.finite(rank_score)],decreasing=TRUE)
    m <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,keys=names(rank_score),
                               keytype="ENSEMBL",columns="ENTREZID")
    m <- m[!is.na(m$ENTREZID),,drop=FALSE]
    m <- m[!duplicated(m$ENSEMBL),,drop=FALSE]
    d <- data.table::data.table(ENTREZID=as.character(m$ENTREZID),
                                score=as.numeric(rank_score[m$ENSEMBL]))
    d <- d[order(-abs(score))]
    d <- d[!duplicated(ENTREZID)]
    out <- sort(setNames(d$score,d$ENTREZID),decreasing=TRUE)
    assert(length(out)>10L && !anyDuplicated(names(out)) && all(is.finite(out)),
           "Check Ensembl to Entrez mapping and the DESeq2 statistics.")
    out
  }
  get_hallmark <- function() {
    fp <- argval("hallmark")
    if(nzchar(fp)) {
      t2g <- tab(real(fp))
      assert(all(c("term","gene") %in% names(t2g)),"Provide a tab-delimited term / gene (Entrez) table.")
      t2g <- t2g[,c("term","gene")]
    } else {
      need("msigdbr")
      fn <- msigdbr::msigdbr
      params <- if("collection" %in% names(formals(fn))) list(collection="H") else list(category="H")
      d <- do.call(fn,c(list(species="Homo sapiens"),params))
      id <- intersect(c("ncbi_gene","entrez_gene"),names(d))
      assert(length(id)>0,"Missing NCBI/Entrez column in msigdbr.")
      t2g <- data.frame(term=d$gs_name,gene=d[[id[1]]])
    }
    out <- unique(data.frame(term=as.character(t2g$term),gene=as.character(t2g$gene)))
    out <- out[complete.cases(out),,drop=FALSE]
    assert(length(unique(out$term))==50L && all(startsWith(out$term,"HALLMARK_")) &&
             all(grepl("^[0-9]+$",out$gene)),"Use all 50 human Hallmarks with Entrez IDs.")
    out
  }
  enrich <- function(m,p,out) {
    q <- de_sets(m$de)
    dir <- file.path(out,"06_enrichment")
    if(p$mode=="saved") {
      ans <- list(up=readRDS(p$up),dn=readRDS(p$dn),gsea=readRDS(p$hall))
      if(length(q$boundary) && !all(file.exists(file.path(dirname(p$hall),
                                                          paste0(c("Up","Down"),"_genes_padj0.05_LFC1.txt"))))) {
        need(c("clusterProfiler","org.Hs.eg.db"))
        for (n in c("up","dn"))
          assert(setequal(as.character(ans[[n]]@gene),go_id(q[[n]])),
                 "The saved GO input may use a different |log2FC| boundary. Use enrich with a separate output.")
      }
    } else {
      hh <- get_hallmark()
      ranked <- entrez_rank(m$de)
      message("Computing separate up and down GO BP tests ...")
      up <- go_bp(q$up)
      dn <- go_bp(q$dn)
      seed <- numeric_option("seed",2026L,1L,2147483646L)
      set.seed(seed)
      bp <- BiocParallel::SerialParam(RNGseed=seed)
      message("Testing the full Hallmark collection using signed Entrez scores ...")
      gsea <- clusterProfiler::GSEA(ranked,TERM2GENE=hh,verbose=FALSE,pAdjustMethod="BH",eps=0,
                                    minGSSize=10,maxGSSize=500,pvalueCutoff=.05,exponent=1,BPPARAM=bp)
      ans <- list(up=up,dn=dn,gsea=gsea)
      for(side in c("Up","Down")) {
        ids <- if(side=="Up") q$up else q$dn
        writeLines(ids,file.path(dir,paste0(side,"_genes_padj0.05_LFC1.txt")))
      }
      write_dt(hh,file.path(dir,"Hallmark_term_gene.tsv"))
      saveRDS(up,file.path(dir,"ego_up.rds"))
      saveRDS(dn,file.path(dir,"ego_dn.rds"))
      saveRDS(gsea,file.path(dir,"gsea_hallmark.rds"))
      write_dt(as.data.frame(up),file.path(dir,"GO_BP_Up.tsv"))
      write_dt(as.data.frame(dn),file.path(dir,"GO_BP_Down.tsv"))
      write_dt(gsea@result,file.path(dir,"GSEA_Hallmark.tsv"))
      write_dt(data.frame(entrez=names(ranked),stat=unname(ranked)),file.path(dir,"GSEA_ranking.tsv"))
    }
    assert(inherits(ans$up,"enrichResult") && inherits(ans$dn,"enrichResult") &&
             inherits(ans$gsea,"gseaResult"),"Unexpected GO or GSEA object type.")
    assert(identical(ans$up@ontology,"BP") && identical(ans$dn@ontology,"BP"),"Expected GO BP results.")
    ans$upf <- focus_go(ans$up)
    ans$dnf <- focus_go(ans$dn)
    g <- as.data.frame(ans$gsea@result)
    keys <- pathways
    g <- g[g$ID %in% keys$pathway,,drop=FALSE]
    g <- g[order(g$p.adjust),,drop=FALSE]
    assert(!anyDuplicated(g$ID) && nrow(g)>0L,"No unique study Hallmark pathways in the GSEA result.")
    absent <- setdiff(keys$pathway,g$ID)
    if(length(absent)) message("Pathways absent from this run: ",paste(absent,collapse=", "))
    g$Description <- keys$label[match(g$ID,keys$pathway)]
    ans$key <- g
    ans
  }
  
  # Source consistency
  equal_values <- function(x,y) {
    if(is.numeric(x) && is.numeric(y)) {
      ok <- (is.na(x) & is.na(y)) | (is.finite(x) & is.finite(y) &
                                       abs(x-y)<=1e-9*pmax(abs(x),abs(y),.Machine$double.xmin))
      return(isTRUE(all(ok)))
    }
    identical(as.character(x),as.character(y))
  }
  source_checks <- function(p,m,e,q) {
    info <- data.frame(source=character(),n=integer(),status=character())
    files <- character()
    add <- function(name,n,status="matched") {
      info <<- rbind(info,data.frame(source=name,n=as.integer(n),status=status))
    }
    optional <- function(name) {
      path <- file.path(dirname(p$hall),name)
      if(!file.exists(path)) {
        add(name,NA_integer_,"not supplied")
        return("")
      }
      files <<- c(files,setNames(path,name))
      path
    }
    if(p$mode!="saved") {
      add("New GO / GSEA run",nrow(e$gsea@result),"computed")
      return(list(info=info,files=files,comparison=NULL))
    }
    compare_table <- function(a,name,required) {
      f <- optional(name)
      if(!nzchar(f)) return(invisible(NULL))
      b <- tab(f)
      assert(all(required %in% names(a)) && all(required %in% names(b)) &&
               !anyDuplicated(a$ID) && !anyDuplicated(b$ID) && setequal(a$ID,b$ID),
             "Mismatched rows or columns in ",name," and RDS. Use exports from the same run.")
      b <- b[match(a$ID,b$ID),,drop=FALSE]
      for(k in intersect(names(a),names(b))) {
        assert(equal_values(a[[k]],b[[k]]),"RDS / TSV mismatch in ",name," column ",k,
               ". Restore the matching file pair before plotting.")
      }
      add(name,nrow(a))
    }
    for(side in c("Up","Down")) {
      k <- if(side=="Up") "up" else "dn"
      obj <- e[[k]]
      assert(obj@pAdjustMethod=="BH","Expected BH-adjusted GO results.")
      compare_table(as.data.frame(obj),paste0("GO_BP_",side,".tsv"),
                    c("ID","Description","GeneRatio","Count","pvalue","p.adjust"))
      fn <- paste0(side,"_genes_padj0.05_LFC1.txt")
      f <- optional(fn)
      if(nzchar(f)) {
        ids <- trimws(readLines(f,warn=FALSE))
        ids <- ids[nzchar(ids)]
        assert(setequal(ids,q[[k]]),"DESeq2 selection differs from ",fn,". Check the contrast and thresholds.")
        add(fn,length(unique(ids)))
      }
      fn <- paste0(side,"_ID2ENTREZ.tsv")
      f <- optional(fn)
      if(nzchar(f)) {
        a <- tab(f)
        assert(all(c("ENTREZID","ENSEMBL") %in% names(a)) &&
                 all(a$ENSEMBL %in% sub("\\..*$","",q[[k]])) &&
                 setequal(as.character(a$ENTREZID),as.character(obj@gene)),
               "ID mapping differs from GO input in ",fn)
        add(fn,nrow(a))
      }
    }
    gs <- e$gsea
    if(!is.null(gs@params$pAdjustMethod))
      assert(gs@params$pAdjustMethod=="BH","Expected BH-adjusted Hallmark results.")
    compare_table(gs@result,"GSEA_Hallmark.tsv",
                  c("ID","NES","setSize","pvalue","p.adjust","core_enrichment"))
    ranks <- gs@geneList
    assert(length(ranks)>0 && !anyDuplicated(names(ranks)) && all(is.finite(ranks)) &&
             all(diff(ranks)<=0),"Invalid GSEA ranking.")
    if("stat" %in% names(m$de) && any(is.finite(m$de$stat))) {
      assert(all(round(as.numeric(ranks),9) %in% round(m$de$stat,9)),
             "Archived GSEA scores disagree with the Wald statistics in DEG_all.tsv.")
      add("GSEA ranked values in DESeq2 Wald column",length(ranks))
    }
    cmp <- NULL
    name <- "GSEA_Hallmark_key_coreSymbols.tsv"
    f <- optional(name)
    if(nzchar(f)) {
      old <- tryCatch(tab(f),error=function(err) NULL)
      if(all(c("ID","NES","p.adjust") %in% names(old)) && !anyDuplicated(old$ID) &&
         is.numeric(old$NES) && is.numeric(old$p.adjust)) {
        new <- e$key
        old <- old[match(new$ID,old$ID),,drop=FALSE]
        cmp <- data.frame(ID=new$ID,NES_used=new$NES,BH_used=new$p.adjust,
                          NES_summary=old$NES,BH_summary=old$p.adjust,
                          same_core=if("core_enrichment" %in% names(old))
                            new$core_enrichment==old$core_enrichment else NA)
        cmp$statistics_match <- vapply(seq_len(nrow(new)),function(i)
          equal_values(c(new$NES[i],new$p.adjust[i]),c(old$NES[i],old$p.adjust[i])),logical(1))
        differ <- any(!cmp$statistics_match)
        add(name,nrow(new),if(differ) "different statistics, reference only" else "matched, reference only")
        if(differ) message("Using gsea_hallmark.rds. A summary table differs. See GSEA_summary_check.tsv.")
      } else add(name,NA_integer_,"unrecognized summary, ignored")
    }
    list(info=info,files=files,comparison=cmp)
  }
  
  # Gene annotation and selection
  focus_genes <- c("FUNDC1","PINK1","PRKN","BNIP3","BNIP3L","MAP1LC3B","SQSTM1","OPTN","CALCOCO2",
                   "DNM1L","FIS1","MFF","MFN1","MFN2","OPA1","ITPR3","HSPA9","VDAC1","MCU","MICU1","MICU2",
                   "CALR","SIGMAR1","VAPB","RMDN3")
  rank_symbols <- function(de,map,available) {
    a <- data.table::copy(de)
    a[,ENSEMBL:=sub("\\..*$","",gene)]
    a <- merge(a,map,by="ENSEMBL",all.x=TRUE,sort=TRUE)
    a <- a[is.finite(padj) & padj<.05 & is.finite(log2FoldChange) &
             abs(log2FoldChange)>1 & SYMBOL %in% available]
    a <- a[order(padj,-abs(log2FoldChange),ENSEMBL,gene)]
    a <- a[!duplicated(SYMBOL)]
    a[,direction:=ifelse(log2FoldChange>0,"Up in shFUNDC1","Down in shFUNDC1")]
    a
  }
  symbol_map <- function(ids) {
    ens <- unique(sub("\\..*$","",ids))
    if(nzchar(argval("symbols"))) {
      map <- data.table::fread(real(argval("symbols")))
      assert(all(c("ENSEMBL","SYMBOL") %in% names(map)) && !anyDuplicated(map$ENSEMBL),
             "Use the ENSEMBL and SYMBOL columns from symbol_map.tsv.")
      map <- map[ENSEMBL %in% ens,.(ENSEMBL,SYMBOL)]
    } else {
      mm <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,keys=ens,
                                                   keytype="ENSEMBL",columns="SYMBOL"))
      map <- data.table::as.data.table(mm)
    }
    map <- map[!is.na(SYMBOL) & nzchar(SYMBOL)]
    map[!duplicated(ENSEMBL)]
  }
  symbol_vst <- function(m) {
    ens <- sub("\\..*$","",rownames(m$v))
    map <- symbol_map(ens)
    ids <- setNames(map$SYMBOL,map$ENSEMBL)[ens]
    ok <- !is.na(ids)
    assert(any(ok),"No mapped gene symbols. Expected Ensembl gene IDs.")
    a <- data.table::data.table(SYMBOL=ids[ok],m$v[ok,,drop=FALSE])
    a <- a[,lapply(.SD,mean),by=SYMBOL]
    mat <- as.matrix(a[,study$sample,with=FALSE])
    rownames(mat) <- a$SYMBOL
    list(mat=mat, map=map)
  }
  row_z <- function(mat,symbols) {
    z <- t(scale(t(mat[symbols,,drop=FALSE])))
    assert(all(is.finite(z)),"Zero-variance heatmap rows. Check the selected genes.")
    z
  }
  volcano_data <- function(de) {
    d <- data.table::copy(de)
    d[,neglog10padj:=-log10(padj)]
    finite <- d$neglog10padj[is.finite(d$neglog10padj)]
    assert(length(finite)>0,"No finite DESeq2 adjusted P values.")
    d[is.infinite(neglog10padj),neglog10padj:=max(finite)+1]
    q <- de_sets(d)
    d[,status:="NS"]
    d[gene %in% q$up,status:="Up"]
    d[gene %in% q$dn,status:="Down"]
    targets <- c("FUNDC1","COL1A1","COL1A2","COL3A1","FN1","POSTN","SPP1","ITGA5","MMP2","MMP9",
                 "MMP14","SERPINE1","VIM","CXCL8","IL6","VEGFA","ANGPTL4","PINK1","PRKN","BNIP3","BNIP3L",
                 "MAP1LC3B","SQSTM1","OPTN","CALCOCO2","DNM1L","MFN1","MFN2","OPA1","VDAC1","MCU","ITPR3",
                 "HSPA9","CALR","SIGMAR1","VAPB","RMDN3")
    d[,label:=ifelse(gene %in% targets,gene,NA_character_)]
    d
  }
  make_heat <- function(m) {
    mapped <- symbol_vst(m)
    mat <- mapped$mat
    map <- mapped$map
    a <- rank_symbols(m$de,map,rownames(mat))
    pos <- head(a[log2FoldChange>0],25L)
    neg <- head(a[log2FoldChange<0],25L)
    assert(nrow(pos)==25L && nrow(neg)==25L,"6E requires 25 mapped DEGs per direction.")
    s <- rbind(pos,neg)
    sig <- intersect(focus_genes,rownames(mat))
    assert(length(sig)>1L,"Missing mapped genes for 6G.")
    ann <- data.frame(group=m$meta[study$sample,"group"],row.names=study$sample)
    z <- row_z(mat,s$SYMBOL)
    z[z>2.5] <- 2.5
    z[z< -2.5] <- -2.5
    sigtab <- data.table::copy(m$de)
    sigtab[,ENSEMBL:=sub("\\..*$","",gene)]
    sigtab <- merge(sigtab,map,by="ENSEMBL",all.x=TRUE)
    sigtab <- sigtab[SYMBOL %in% focus_genes,.(SYMBOL,ENSEMBL,gene,log2FoldChange,lfcSE,padj,pvalue)][order(padj)]
    list(balanced=z,signature=row_z(mat,sig),ann=ann,map=map,
         top50=s[,.(SYMBOL,ENSEMBL,gene,direction,log2FoldChange,padj,pvalue)],sigtab=sigtab)
  }
  prepare <- function(m,e) {
    list(m=m,e=e,heat=make_heat(m),pca=pca_data(m),
         dist=as.matrix(dist(t(m$v))),volcano=volcano_data(m$de))
  }
  panel_logs <- function(b,log,stage) {
    h <- b$heat
    log(b$pca,"Fig6B_PCA.tsv")
    log(data.frame(PC=c("PC1","PC2"),percent=100*attr(b$pca,"percentVar")),"Fig6B_explained_variance.tsv")
    log(data.frame(sample=rownames(b$dist),b$dist,check.names=FALSE),"Fig6C_distances.tsv")
    log(b$volcano[,.(gene,log2FoldChange,padj,status)],"Fig6D_volcano.tsv")
    log(h$top50,"Fig6E_checked.tsv")
    log(data.frame(SYMBOL=rownames(h$balanced),h$balanced,check.names=FALSE),"6E_row_z.tsv")
    log(b$e$upf,"Fig6F_GO_terms.tsv")
    log(data.frame(symbol=focus_genes,found=focus_genes %in% rownames(h$signature)),"Fig6G_signature_check.tsv")
    log(data.frame(SYMBOL=rownames(h$signature),h$signature,check.names=FALSE),"6G_row_z.tsv")
    log(b$e$key,"Fig6H_displayed.tsv")
    write_dt(h$top50,file.path(stage,"05_deseq2","Fig6E_Top50_balanced_DEG_table.tsv"))
    write_dt(h$sigtab,file.path(stage,"05_deseq2","Fig6G_signature_DEG_table.tsv"))
  }
  
  # Graphics
  draw_heat <- function(id,b) {
    h <- b$heat
    if (id=="6C") {
      ann <- data.frame(group=b$m$meta$group,row.names=b$m$meta$sample)
      pheatmap::pheatmap(b$dist,annotation_col=ann,annotation_row=ann,
                         main="Sample-to-sample distance (VST)")
    } else if (id=="6E") {
      ac <- list(group=c(Hypoxia_shRNA="#4C78A8",Hypoxia_shFUNDC1="#D64B35"))
      heat_cols <- colorRampPalette(rev(RColorBrewer::brewer.pal(7,"RdYlBu")))(100)
      pheatmap::pheatmap(h$balanced,color=heat_cols,annotation_col=h$ann,annotation_colors=ac,
                         cluster_cols=FALSE,cluster_rows=TRUE,show_colnames=TRUE,show_rownames=TRUE,
                         fontsize_row=8,fontsize_col=10,border_color="#E6E6E6",main="Top 50 balanced DEGs (VST, row Z-score)")
    } else if (id=="6G") {
      pheatmap::pheatmap(h$signature,annotation_col=h$ann,cluster_cols=FALSE,cluster_rows=TRUE,
                         show_colnames=TRUE,show_rownames=TRUE,fontsize_row=10,main="MQC / Mitophagy / MAMs signature (VST, row Z-score)")
    }
    invisible(NULL)
  }
  focus_plot <- function(df,title) {
    assert(nrow(df)>0,"No GO terms matching the selected terms for ",title)
    ggplot(df,aes(GeneRatioNum,Description)) +
      geom_point(aes(size=Count,color=p.adjust)) + theme_bw(base_size=11) +
      labs(x="GeneRatio",y=NULL,title=title) + scale_size_continuous(range=c(3,10))
  }
  plain_plot <- function(id,b) {
    e <- b$e
    if (id=="6B") {
      pct <- round(100*attr(b$pca,"percentVar"))
      return(ggplot(b$pca,aes(PC1,PC2,color=group)) + geom_point(size=3) +
               xlab(paste0("PC1: ",pct[1],"%")) + ylab(paste0("PC2: ",pct[2],"%")) + theme_bw(base_size=12))
    }
    if (id=="6D") {
      return(ggplot(b$volcano[is.finite(log2FoldChange) & is.finite(neglog10padj)],aes(log2FoldChange,neglog10padj)) +
               geom_point(aes(color=status),size=1.4,alpha=.75) +
               scale_color_manual(values=c(NS="grey70",Up="#D62728",Down="#1F77B4")) +
               geom_vline(xintercept=c(-1,1),linetype="dashed") +
               geom_hline(yintercept=-log10(.05),linetype="dashed") +
               ggrepel::geom_text_repel(aes(label=label),max.overlaps=60,size=3,
                                        box.padding=.35,point.padding=.2,na.rm=TRUE,seed=2026) +
               theme_bw(base_size=12) + labs(title="Volcano plot",x="log2FoldChange (shFUNDC1 vs shRNA)",
                                             y="-log10(adj.P)",color="") + coord_cartesian(xlim=c(-3,3),ylim=c(0,25)))
    }
    if (id=="6F") return(focus_plot(e$upf,"GO BP (Up) focused: ECM/migration/angiogenesis"))
    if (id=="6H") {
      assert(nrow(e$key)>0,"No key Hallmark pathways in the saved results.")
      return(ggplot(e$key,aes(NES,reorder(Description,NES))) +
               geom_point(aes(size=setSize,color=p.adjust)) + theme_bw(base_size=11) +
               labs(title="GSEA (Hallmark) \u2013 key programs",y=NULL))
    }
    fail("Unknown main panel: ",id)
  }
  check_graph <- function(f,q) {
    assert(file.exists(f) && file.size(f)>1000,"Missing or short output: ",f)
    if(endsWith(f,".png")) {
      x <- png_info(f)
      assert(x["w"]==q$width && x["h"]==q$height,"Unexpected PNG size: ",f)
      if(is.finite(x["dpi"])) assert(abs(x["dpi"]-q$dpi)<1,"Unexpected PNG resolution: ",f)
    } else {
      assert(pdf_pages(f)==1 && all(abs(pdf_info(f)-c(q$width,q$height)/q$dpi*72)<=1.01),
             "Expected one PDF page at physical size: ",f)
    }
  }
  save_one <- function(f,q,b,plot=NULL) {
    fmt <- tools::file_ext(f)
    width <- q$width/q$dpi
    height <- q$height/q$dpi
    if (is.null(plot)) {
      if(fmt=="png") grDevices::png(f,width=q$width,height=q$height,res=q$dpi) else
        grDevices::pdf(f,width=width,height=height,useDingbats=FALSE)
      device <- grDevices::dev.cur()
      tryCatch(draw_heat(q$panel,b),finally=grDevices::dev.off(device))
    } else {
      if (fmt=="pdf") {
        if (q$panel=="6H") plot <- plot + labs(title="GSEA (Hallmark) - key programs")
        ggplot2::ggsave(f,plot=plot,device=grDevices::pdf,width=width,height=height,
                        units="in",useDingbats=FALSE)
      } else ggplot2::ggsave(f,plot=plot,width=width,height=height,dpi=q$dpi,units="in")
    }
    check_graph(f,q)
  }
  render <- function(b,out) {
    plan <- panel_plan
    data <- list()
    for(i in seq_len(nrow(plan))) {
      q <- plan[i,]
      message(q$panel," | ",q$stem)
      obj <- if(q$panel %in% c("6C","6E","6G")) NULL else plain_plot(q$panel,b)
      for(fmt in c("png","pdf")) {
        rel <- file.path("07_figures",figure_dir,paste0(q$stem,".",fmt))
        f <- file.path(out,rel)
        save_one(f,q,b,obj)
        data[[length(data)+1L]] <- data.frame(q,file=rel,md5=unname(tools::md5sum(f)))
      }
    }
    do.call(rbind,data)
  }
  
  # Analysis records and verified export
  versions <- function() {
    packages <- c("DESeq2","SummarizedExperiment","matrixStats","AnnotationDbi","org.Hs.eg.db",
                  "GO.db","clusterProfiler","fgsea","DOSE","msigdbr","BiocParallel","pheatmap","ggplot2",
                  "RColorBrewer","scales","ggrepel","ragg","data.table","enrichplot","readxl")
    vs <- vapply(packages,function(n) if (nzchar(system.file(package=n)))
      as.character(utils::packageVersion(n)) else NA_character_, character(1))
    data.frame(package=c("R",packages),version=c(as.character(getRversion()),unname(vs)))
  }
  write_summary <- function(b,stage,p,q,checks) {
    folder <- file.path(stage,"99_logs",figure_dir)
    log <- function(x,name) write_dt(x,file.path(folder,name))
    x <- b$m$de
    files <- c(p$files,checks$files)
    log(versions(),"software.tsv")
    log(data.frame(input=names(files),file=basename(files),md5=unname(tools::md5sum(files))),"inputs.tsv")
    writeLines(capture.output(sessionInfo()),file.path(folder,"sessionInfo.txt"))
    log(data.frame(mode=p$mode,scope=scope,seed=if(p$mode=="saved") NA_character_ else argval("seed","2026"),
                   hallmark=if(p$mode=="saved") basename(p$hall) else if(nzchar(argval("hallmark")))
                     basename(argval("hallmark")) else "msigdbr",contrast=paste(groups[2],"vs",groups[1])),"run.tsv")
    log(b$m$meta,"samples.tsv")
    log(b$heat$map,"symbol_map.tsv")
    log(checks$info,"source_checks.tsv")
    if(!is.null(checks$comparison)) log(checks$comparison,"GSEA_summary_check.tsv")
    log(data.frame(result_rows=nrow(x),finite_P=sum(is.finite(x$pvalue)),
                   finite_padj=sum(is.finite(x$padj)),up=length(q$up),down=length(q$dn),
                   DEGs=length(q$up)+length(q$dn),at_exact_LFC_boundary=length(q$boundary)),"DE_summary.tsv")
    key <- b$e$key
    log(data.frame(ID=key$ID,label=key$Description,NES=key$NES,BH_adjusted_P=key$p.adjust,
                   setSize=key$setSize,enrichmentScore=key$enrichmentScore),"Hallmark_used.tsv")
    panel_logs(b,log,stage)
  }
  manifest_name <- function(scope) paste0(figure_dir,"_manifest.tsv")
  copy_outputs <- function(tmp,out,scope) {
    dir.create(file.path(out,"99_logs"),recursive=TRUE,showWarnings=FALSE)
    marker <- file.path("99_logs",manifest_name(scope))
    rel <- c(setdiff(list.files(tmp,recursive=TRUE),marker),marker)
    old <- rel[file.exists(file.path(out,rel))]
    backup <- tempfile(paste0("before_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=file.path(out,"99_logs"))
    if(length(old)) {
      for (f in old) {
        dest <- file.path(backup,f)
        dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
        assert(file.copy(file.path(out,f),dest,copy.date=TRUE),"Could not back up ",f)
      }
      message("Original same-name files copied to ",backup)
    }
    if (file.exists(file.path(out,marker))) assert(file.remove(file.path(out,marker)),"Cannot replace the manifest.")
    for (f in rel) {
      dir.create(dirname(file.path(out,f)),recursive=TRUE,showWarnings=FALSE)
      assert(file.copy(file.path(tmp,f),file.path(out,f),overwrite=TRUE),"Cannot write ",f)
    }
  }
  check_run <- function(out,scope) {
    hist <- tab(file.path(out,"99_logs",manifest_name(scope)))
    plan <- panel_plan
    hist <- hist[hist$panel %in% plan$panel,,drop=FALSE]
    assert(nrow(hist)==2*nrow(plan) && !anyDuplicated(hist$file),"Unexpected number of files.")
    for (i in seq_len(nrow(plan))) {
      q <- plan[i,]
      wanted <- file.path("07_figures",figure_dir,paste0(q$stem,c(".png",".pdf")))
      at <- match(wanted,hist$file)
      assert(!anyNA(at) && all(hist$panel[at]==q$panel),"Missing ",q$panel)
      for(j in at) {
        path <- file.path(out,hist$file[j])
        check_graph(path,q)
        assert(unname(tools::md5sum(path))==hist$md5[j],"Changed file: ",path)
      }
    }
    message("Validated ",nrow(hist)," graphics files in ",out)
    invisible(TRUE)
  }
  
  # Run
  run <- function() {
    p <- paths(find_project())
    message("Project: ",p$root)
    message(figure_dir," | ",scope," | ",p$mode," | ",p$out)
    if(tolower(argval("check-only","0")) %in% c("1","true","yes")) {
      print(data.frame(input=names(p$files),file=unname(p$files)),row.names=FALSE)
      message("Input paths checked. No results were read or written.")
      return(invisible(p))
    }
    requirements(p)
    meta <- read_meta(p)
    tmp <- tempfile("Fig6-")
    make_dirs(tmp)
    on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
    m <- if(p$mode=="refit") refit(count_input(p),meta,tmp) else read_model(p,meta)
    q <- de_sets(m$de)
    message(nrow(m$de)," DESeq2 rows. Up ",length(q$up),", down ",length(q$dn),".")
    e <- enrich(m,p,tmp)
    checks <- source_checks(p,m,e,q)
    b <- prepare(m,e)
    write_summary(b,tmp,p,q,checks)
    manifest <- render(b,tmp)
    write_dt(manifest,file.path(tmp,"99_logs",manifest_name(scope)))
    check_run(tmp,scope)
    copy_outputs(tmp,p$out,scope)
    check_run(p$out,scope)
    message("Figures: ",file.path(real(p$out),"07_figures",figure_dir))
    message("Checks: ",file.path(real(p$out),"99_logs",figure_dir))
    invisible(manifest)
  }
  run()
})
