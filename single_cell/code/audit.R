results <- list()
verify <- function(name,ok) {
  check(ok,paste('Failed audit:',name))
  results[[name]] <<- TRUE
}
family_test <- function(panel,dat,s,programs_expected,measure,display,average,ci,pc='p',qc_col='q_BH') {
  verify(paste(panel,'paired grid'),setequal(dat$patient_id,patients) && setequal(dat$program,programs_expected) &&
           all(table(dat$patient_id,dat$program)==1) && !anyDuplicated(s$program) &&
           setequal(s$program,programs_expected) && all(s$n==6) && all(is.finite(dat[[measure]])))
  byprog <- function(col,fun) vapply(as.character(s$program),function(x) fun(dat[[col]][dat$program==x]),numeric(1))
  p <- byprog(measure,exact_signed_rank)
  verify(paste(panel,'exact signed-rank and BH'),near(p,s[[pc]]) && near(p.adjust(p,method='BH'),s[[qc_col]]))
  verify(paste(panel,'patient means'),near(byprog(display,mean),s[[average]]))
  if (nzchar(ci)) verify(paste(panel,'t intervals'),near(byprog(display,function(z) qt(.975,5)*sd(z)/sqrt(6)),s[[ci]]))
}
key <- function(z) paste(z$patient_id,z$tissue)
verify('paired epithelial DE FDR and ranking',nrow(f)==10196L && !anyDuplicated(f$gene) &&
         near(p.adjust(f$PValue,method='BH'),f$FDR) && near(sign(f$logFC)*sqrt(pmax(0,f$F)),f$rank_stat))
if (draw_main) {
  verify('2D subtraction',near(d$delta_raw,d$raw_Epithelial-d$raw_Other_lineages) &&
           near(d$delta_z,d$z_Epithelial-d$z_Other_lineages))
  family_test('2D',d,ds,programs,'delta_raw','delta_z','mean_delta_z','ci95_z')
  ix <- match(paste(e$patient_id,e$program),paste(ed$patient_id,ed$program))
  verify('2E matching by patient, tissue and program',near(e$n_cells,qc$epithelial_post[match(key(e),key(qc))]) &&
           near(e$mean_score,ifelse(e$tissue=='N',ed$N[ix],ed$T[ix])))
  family_test('2E',ed,es,programs,'delta','delta','mean_delta','ci95')
  j <- match(g$pathway,ga$pathway)
  verify('2G full BH family and displayed subset',near(ga$padj,p.adjust(ga$pval,'BH')) &&
           near(g$pval,ga$pval[j]) && near(g$size,ga$size[j]) && near(g$padj,ga$padj[j]))
}
if (draw_supp) {
  verify('S4G patient-lineage grid',nrow(line)==180 && all(table(line$patient_id,line$program,line$celltype_coarse)==1) &&
           near(line$n_cells,comp$n[match(paste(line$patient_id,line$celltype_coarse),paste(comp$patient_id,comp$celltype_coarse))]))
  for (j in seq_along(sens_specs)) {
    z <- sens_specs[[j]]
    delta <- read_tab('tumor',z$d)
    stats0 <- read_tab('tumor',z$s)
    delta$program <- delta$metric_label; stats0$program <- stats0$metric_label
    verify(paste('S6',j,'High-Low'),all(delta$eligible) && near(delta$avg_High-delta$avg_Low,delta$delta))
    family_test(paste0('S6',LETTERS[j]),delta,stats0,c('Hypoxia','MAMs','MQC','EMT'),'delta','delta','mean_delta','ci95','p_value','p_adj_BH')
  }
  family_test('S6D',rho,rhost,c('MAMs','MQC','EMT'),'rho','rho','mean_rho','')
  verify('S6E non-epithelial weighting',all(eq$n_lineages==5) && near(eq$delta_raw,eq$mean_raw-eq$other_raw) &&
           near(eq$delta_z,eq$mean_z-eq$other_z))
  family_test('S6E',eq,eqs,programs,'delta_raw','delta_z','mean_delta_z','ci95_z')
  verify('S5B detection and S5C groups',nrow(raw)==6 && setequal(raw$patient_id,patients) &&
           near(raw$detection_pct,100*raw$n_detected/raw$n_cells) && nrow(pb)==12 &&
           all(table(pb$patient_id,pb$hypoxia_group)==1) && near(pb$CPM,1e6*pb$total_FUNDC1/pb$total_library))
  for (field in c('n_cells','n_detected','total_FUNDC1','total_library')) {
    totals <- tapply(pb[[field]],pb$patient_id,sum)
    verify(paste('S5C patient total',field),near(raw[[field]],as.numeric(totals[raw$patient_id])))
  }
  verify('S5D-E N/T counts, CPM and edgeR',near(fn$n_cells,qc$epithelial_post[match(key(fn),key(qc))]) &&
           near(fn$detection_pct,100*fn$n_detected/fn$n_cells) && near(fn$raw_CPM,1e6*fn$total_FUNDC1/fn$library_size) &&
           near(fstat$PValue,fun$PValue) && near(fstat$FDR,fun$FDR))
  tumors <- fn[fn$tissue=='T',]
  for (field in c('n_cells','n_detected','total_FUNDC1'))
    verify(paste('S5B vs S5D',field),near(raw[[field]],tumors[[field]][match(raw$patient_id,tumors$patient_id)]))
  if (draw_features) {
    ids <- md$patient_id[match(ft$cell,md$cell)]
    detected <- tapply(ft$FUNDC1>0,ids,sum)
    verify('S5A vs S5B detection by patient',near(raw$n_detected,as.numeric(detected[raw$patient_id])))
  }
}
write.csv(data.frame(check=names(results),ok=unlist(results)),file.path(ROOT,'05_logs','statistical_checks.csv'),row.names=FALSE)
logmsg(length(results),'statistical and cohort checks passed')
