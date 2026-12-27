(function() {
  paths <- list.files(c("code","tests"),pattern="[.]R$",full.names=TRUE)
  stopifnot(length(paths)>=8L)
  for(path in paths) invisible(parse(file=path,encoding="UTF-8"))
  assignments <- function(path) {
    expr <- parse(file=path,keep.source=FALSE,encoding="UTF-8")[[1L]]
    lines <- as.list(expr[[1L]][[2L]][[3L]])[-1L]
    out <- list()
    for(line in lines) {
      if(is.call(line) && identical(line[[1]],as.name("<-")) && is.symbol(line[[2]]))
        out[[as.character(line[[2]])]] <- line[[3]]
    }
    out
  }
  a <- assignments("code/Figure1_ST_main.R")
  b <- assignments("code/Figure1_ST_supplementary.R")
  names_to_check <- c("pre_n","pre","pt_levels","pre_order","pt_key","patient_of","check_patient",
                      "hypoxia","composite","matched_h","h19","m19","threshold_p","threshold_fc",
                      "pal","blue","red","clay","sage","ink","style","flag_core","archive_scores",
                      "compare_scores","align_spots","native_xy","map_geometry","spot_limits",
                      "run_sensitivity","reference_genes","wilcox_row","run_de","prepare_de")
  drift <- names_to_check[!vapply(names_to_check,function(k)
    !is.null(a[[k]]) && identical(a[[k]],b[[k]]),logical(1))]
  if (length(drift)) stop("Check divergent definitions: ",paste(drift,collapse=", "))
  g <- readLines("config/ST15_features.txt",warn=FALSE)
  stopifnot(length(g)==15144L,all(nzchar(g)),!anyDuplicated(g),
            all(c("FUNDC1","CA9","BNIP3L") %in% g))
  cat("PASS |",length(paths),"R files parsed |",length(names_to_check),
      "shared definitions agree |",length(g),"unique tested features\n")
})()
