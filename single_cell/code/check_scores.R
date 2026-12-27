read0 <- function(dir,key) read.csv(input_file(file.path(dir,'04_tables',paste0(key,'.csv'))),stringsAsFactors=FALSE,check.names=FALSE)
x <- read0(TUMOR,'Fig2_global_metadata_with_program_scores')
e <- read0(TUMOR,'Fig2_epithelial_metadata_with_scores')
line <- read0(PATIENT,'Fig2_patient_lineage_scores')
pooled <- read0(PATIENT,'Fig2_G_patient_deltas')
equal <- read0(PATIENT,'Fig2_equal_lineage_patient_deltas')
rho <- read0(PATIENT,'FigS_hypoxia_continuous_patient_rho')
gene <- read0(TUMOR,'Fig2C_celltype_program_score_summary')
hyp <- read0(PATIENT,'FUNDC1_counts_hypoxia_thresholds')
ids <- sprintf('P%02d',1:6)
cols <- c(Hypoxia='Hypoxia_Score_global',Composite='FUNDC1_MAMs_MQC_Score_global',
          MAMs='MAMs_Score_global',MQC='MQC_Score_global',EMT='EMT_Score_global')
stopifnot(nrow(x)==28922,nrow(e)==6196,all(x$tissue=='Tumor'),all(e$tissue=='Tumor'),
          !anyDuplicated(e$cell),!anyDuplicated(x$cell),setequal(e$cell,x$cell[x$celltype_coarse=='Epithelial']),
          all(e$patient_id==x$patient_id[match(e$cell,x$cell)]),setequal(x$patient_id,ids),
          nrow(line)==180,nrow(pooled)==30,nrow(equal)==30,nrow(rho)==18,nrow(gene)==30)
for (k in names(cols)) {
  z <- drop(scale(x[[cols[k]]]))
  u <- gene[gene$program_label==if(k=='Composite') 'FUNDC1-MAMs/MQC' else k,]
  for (type in unique(x$celltype_coarse)) {
    j <- x$celltype_coarse==type
    stopifnot(near(mean(z[j]),u$mean_z[u$celltype_coarse==type]),
              near(mean(z[j]>0)*100,u$pct_high[u$celltype_coarse==type]))
  }
  for (pid in ids) {
    j <- x$patient_id==pid
    means <- tapply(z[j],x$celltype_coarse[j],mean)
    l <- line[line$patient_id==pid & line$program==k,]
    stopifnot(near(l$mean_z,means[l$celltype_coarse]))
    others <- j & x$celltype_coarse!='Epithelial'
    d0 <- means['Epithelial']-mean(z[others])
    d1 <- means['Epithelial']-mean(means[names(means)!='Epithelial'])
    stopifnot(near(d0,pooled$delta_z[pooled$program==k & pooled$patient_id==pid]),
              near(d1,equal$delta_z[equal$program==k & equal$patient_id==pid]))
  }
}
message('2C, 2D, S4G, S6E: global standardization and both lineage comparisons verified.')
top <- function(v,cells) {
  j <- order(-v,cells)
  j[seq_len(floor(length(j)*.15))]
}
intop <- rep(FALSE,nrow(e))
for (pid in ids) {
  j <- which(e$patient_id==pid)
  intop[j[top(e$FUNDC1_Module[j],e$cell[j])]] <- TRUE
  high <- j[top(e$Hypoxia_Score[j],e$cell[j])]
  stopifnot(length(high)==hyp$n_high[hyp$patient_id==pid],
            near(min(e$Hypoxia_Score[high]),hyp$threshold[hyp$patient_id==pid]))
  for (k in c('MAMs','MQC','EMT')) {
    r <- cor(e$Hypoxia_Score[j],e[[paste0(k,'_Score')]][j],method='spearman')
    check(near(r,rho$rho[rho$program==k & rho$patient_id==pid],tol=1e-5),
          paste('Spearman mismatch, check rounding and ties',pid,k))
  }
}
globaltop <- seq_len(nrow(e)) %in% top(e$FUNDC1_Module,e$cell)
stopifnot(all(intop==(e$FUNDC1_group=='High')),all(globaltop==(e$FUNDC1_group_global=='High')))
keys <- c('Sensitivity_full_signatures','Fig2G_nonoverlap','Sensitivity_global_top15')
for (i in seq_along(keys)) {
  d <- read0(TUMOR,paste0(keys[i],'_patient_deltas'))
  top15 <- if(i==3) globaltop else intop
  stopifnot(nrow(d)==24,all(d$eligible))
  for (j in seq_len(nrow(d))) {
    cells <- e$patient_id==d$patient_id[j]
    y <- e[[d$metric[j]]]
    stopifnot(near(mean(y[cells & top15]),d$avg_High[j]),
              near(mean(y[cells & !top15]),d$avg_Low[j]),
              near(sum(cells & top15),d$n_valid_High[j]),near(sum(cells & !top15),d$n_valid_Low[j]))
  }
}
message('S5C thresholds, S6A-C high/low groups and S6D Spearman correlations verified.')
