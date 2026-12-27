check_qc <- function(q) {
  check(all(c('patient_id','cell','nCount_RNA','nFeature_RNA','percent.mt') %in% names(q)) &&
          nrow(q)==28922L && !anyNA(q$patient_id) && !anyDuplicated(q$cell) && !anyNA(q$cell) &&
          identical(as.integer(table(q$patient_id)),c(1897L,3669L,10838L,6598L,2862L,3058L)),
        'S4 must contain the 28,922 retained tumor cells in the six samples')
  check(all(q$nFeature_RNA>200 & q$nFeature_RNA<6000 & q$nCount_RNA>=q$nFeature_RNA &
              q$percent.mt>=0 & q$percent.mt<20),'Unexpected retained cell QC values')
  if ('orig.ident' %in% names(q)) check(all(as.character(q$orig.ident)==sample_labels[as.character(q$patient_id)]),
                                        'S4 sample mapping mismatch')
}
inspect_plots <- function(dest,plan,dpi) {
  x <- plan[rep(seq_len(nrow(plan)),each=2),c('stem','width_mm','height_mm')]
  x$file <- paste0(x$stem,c('.pdf','.png'))
  files <- file.path(dest,x$file)
  x$dpi <- ifelse(endsWith(files,'.png'),dpi,NA_integer_)
  x$bytes <- file.size(files)
  check(all(is.finite(x$bytes) & x$bytes>150),paste('Missing or empty output:',paste(x$file[is.na(x$bytes)|x$bytes<=150],collapse=', ')))
  x$ok <- vapply(seq_along(files),function(i) {
    raw <- readBin(files[i],'raw',n=24)
    if (endsWith(files[i],'.pdf')) return(identical(raw[1:5],charToRaw('%PDF-')))
    dims <- readBin(raw[17:24],integer(),n=2,size=4,endian='big')
    identical(as.integer(raw[1:8]),c(137L,80L,78L,71L,13L,10L,26L,10L)) &&
      all(abs(dims-c(x$width_mm[i],x$height_mm[i])*dpi/25.4)<=1.01)
  },logical(1))
  check(all(x$ok),paste('Invalid file type or wrong PNG dimensions',paste(x$file[!x$ok],collapse=', ')))
  x$md5 <- unname(tools::md5sum(files))
  check(!anyNA(x$md5),'Unable to checksum figures')
  x
}
