qc_plot <- function(var,ylab,log_axis=FALSE) {
  check(all(is.finite(qm[[var]])),paste('Non-finite QC values:',var))
  if(log_axis) check(all(qm[[var]]>0),paste('Nonpositive QC values:',var))
  pal <- qc_pal[[var]]
  p <- ggplot(qm,aes(patient_id,.data[[var]]))+
    geom_point(position=position_jitter(width=.24,height=0,seed=20260427),
               shape=16,size=.17,alpha=.18,colour=unname(pal['point']),stroke=0)+
    geom_boxplot(width=.52,fill=unname(pal['fill']),colour=unname(pal['line']),
                 linewidth=.26,outlier.shape=NA)+
    scale_x_discrete(limits=patients,breaks=patients,labels=unname(sample_labels[patients]),expand=expansion(add=.8))+
    labs(x='Sample',y=if(log_axis) paste0(ylab,' (log10 scale)') else ylab)+th
  if(log_axis) {
    lr <- range(log10(qm[[var]]))
    pad <- max(diff(lr)*.045,.025)
    yl <- 10^(lr+c(-pad,pad))
    p <- p + scale_y_continuous(breaks=scales::breaks_log(n=6),labels=scales::label_comma(),expand=expansion(mult=0,add=0))
    if('coord_transform' %in% getNamespaceExports('ggplot2')) {
      p <- p + ggplot2::coord_transform(y='log10',ylim=yl,expand=TRUE)
    } else {
      p <- p + ggplot2::coord_trans(y='log10',ylim=yl,expand=TRUE)
    }
  } else p <- p + geom_hline(yintercept=20,linetype='dashed',linewidth=.35,colour='#B66C70')
  p
}
pS4a <- qc_plot('nFeature_RNA','Detected genes',TRUE)
pS4b <- qc_plot('nCount_RNA','UMI counts',TRUE)
pS4c <- qc_plot('percent.mt','Mitochondrial transcripts (%)')
