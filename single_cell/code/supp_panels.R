pS4d <- ggplot(aa,aes(UMAP1,UMAP2,colour=patient_id))+geom_point(size=.19,alpha=.91,stroke=0)+
  scale_colour_manual(values=patient_pal,breaks=patients,labels=unname(sample_labels[patients]),name='Sample')+guides(colour=guide_legend(override.aes=list(size=1.35,alpha=1)))+coord_equal()+labs(x='UMAP 1',y='UMAP 2')+th
comp <- md %>% count(patient_id,celltype_coarse,name='n') %>% group_by(patient_id) %>% mutate(fraction=n/sum(n)) %>% ungroup()
comp$patient_id <- factor(comp$patient_id,levels=patients)
comp$celltype_coarse <- factor(comp$celltype_coarse,levels=lineages)
pS4e <- ggplot(comp,aes(patient_id,fraction,fill=celltype_coarse))+geom_col(width=.75)+scale_fill_manual(values=cell_pal,name=NULL)+scale_y_continuous(labels=label_percent())+scale_x_discrete(breaks=patients,labels=unname(sample_labels[patients]))+labs(x='Sample',y='Cell fraction')+th
ce <- comp[comp$celltype_coarse=='Epithelial',]
pS4f <- ggplot(ce,aes(patient_id,fraction))+geom_col(width=.65,fill=DOWN)+geom_text(aes(label=n),vjust=-.4,size=2.4)+scale_y_continuous(labels=label_percent(),expand=expansion(mult=c(0,.18)))+scale_x_discrete(breaks=patients,labels=unname(sample_labels[patients]))+labs(x='Sample',y='Epithelial fraction')+th
pS4f_count <- ggplot(ce,aes(patient_id,n))+geom_col(width=.65,fill=DOWN)+scale_x_discrete(breaks=patients,labels=unname(sample_labels[patients]))+labs(x='Sample',y='Epithelial cells')+th
write_tab(qm[,c('cell','patient_id','nFeature_RNA','nCount_RNA','percent.mt')],'S4_QC_retained_tumor_cells.csv')
write_tab(comp,'S4_patient_cell_composition.csv')
sens_specs<-list(
  list(d='Sensitivity_full_signatures_patient_deltas.csv',s='Sensitivity_full_signatures_stats.csv',title='Full signatures'),
  list(d='Fig2G_nonoverlap_patient_deltas.csv',s='Fig2G_nonoverlap_stats.csv',title='Non-overlapping signatures'),
  list(d='Sensitivity_global_top15_patient_deltas.csv',s='Sensitivity_global_top15_stats.csv',title='Global threshold; non-overlap'))
sensplots<-lapply(sens_specs,function(z){
  dd<-read_tab('tumor',z$d,c('metric_label','delta','eligible')); ss<-read_tab('tumor',z$s,c('metric_label','mean_delta','ci95','p_adj_BH'))
  dd$program<-dd$metric_label;ss$program<-ss$metric_label;dd<-dd[as.logical(dd$eligible),]
  write_tab(dd,paste0('Supp_',z$d));write_tab(ss,paste0('Supp_',z$s))
  effect_plot(dd,ss,c('Hypoxia','MAMs','MQC','EMT'),'delta','mean_delta','ci95','p_adj_BH',z$title,'High - Low module score')
})
save_plot(cowplot::plot_grid(plotlist=sensplots,ncol=1,labels=c('a','b','c'),label_size=11,label_x=.008,label_y=.995,hjust=0,vjust=1.05),'Supp_Fig2_A_signature_sensitivity',150,168,'06_supplement')
eq<-read_tab('patient','Fig2_equal_lineage_patient_deltas.csv',c('program','delta_z')); eqs<-read_tab('patient','Fig2_equal_lineage_stats.csv',c('program','mean_delta_z','ci95_z','q_BH'))
line<-read_tab('patient','Fig2_patient_lineage_scores.csv',c('patient_id','program','celltype_coarse','mean_z'))
write_tab(eq,'Supp_equal_lineage_patient_deltas.csv');write_tab(eqs,'Supp_equal_lineage_stats.csv');write_tab(line,'Supp_patient_lineage_scores.csv')
pEq<-effect_plot(eq,eqs,programs,'delta_z','mean_delta_z','ci95_z','q_BH','Equal-weight non-epithelial comparison','Difference in mean score (z units)','Six patient-level contrasts')
line$program<-prog_fac(line$program);line$celltype_coarse<-factor(line$celltype_coarse,levels=rev(lineages));ll<-max(abs(line$mean_z),na.rm=TRUE)
pLine<-ggplot(line,aes(patient_id,celltype_coarse,fill=mean_z))+geom_tile(colour='white',linewidth=.3)+facet_wrap(~program,ncol=3,labeller=as_labeller(c(Hypoxia='Hypoxia',Composite='FUNDC1–MAMs/MQC',MAMs='MAMs',MQC='MQC',EMT='EMT')))+
  scale_fill_gradient2(low=DOWN,mid=MID,high=UP,midpoint=0,limits=c(-ll,ll),name='Mean z')+labs(title='Patient-resolved programs',x='Patient',y=NULL)+th+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(angle=45,hjust=1),legend.position='right')
save_plot(pEq,'Supp_Fig2_B1_equal_lineage',110,58,'06_supplement');save_plot(pLine,'Supp_Fig2_B2_patient_lineage_heatmap',183,110,'06_supplement')
rho<-read_tab('patient','FigS_hypoxia_continuous_patient_rho.csv',c('patient_id','program','rho'))
rhost<-read_tab('patient','FigS_hypoxia_continuous_stats.csv',c('program','q_BH'))
write_tab(rho,'Supp_continuous_rho.csv');write_tab(rhost,'Supp_continuous_stats.csv')
rho$program<-factor(rho$program,levels=c('MAMs','MQC','EMT')); rlab<-setNames(paste0(rhost$program,'\nq = ',qfmt(rhost$q_BH)),rhost$program)
pRho<-ggplot(rho,aes(patient_id,rho))+geom_hline(yintercept=0,linetype='dashed',colour='#8A9298',linewidth=.35)+geom_point(colour=INK,size=1.9)+facet_wrap(~program,nrow=1,labeller=as_labeller(rlab))+labs(title='Within-tumor epithelial associations',subtitle='Hypoxia vs each program; patient-level Spearman rho',x='Patient',y='Spearman rho')+th+theme(axis.text.x=element_text(angle=45,hjust=1))
raw<-read_tab('patient','FUNDC1_raw_count_detection_by_patient.csv',c('patient_id','n_cells','n_detected','total_FUNDC1','detection_pct'))
pb<-read_tab('patient','FUNDC1_pseudobulk_by_hypoxia_group.csv',c('patient_id','hypoxia_group','CPM','total_FUNDC1'))
write_tab(raw,'Supp_FUNDC1_detection.csv');write_tab(pb,'Supp_FUNDC1_hypoxia_counts.csv')
pb$hypoxia_group<-factor(pb$hypoxia_group,levels=c('Low','High'))
pPB<-ggplot(pb,aes(hypoxia_group,CPM,group=patient_id))+geom_line(colour='#A0A5AA',linewidth=.45)+geom_point(aes(colour=hypoxia_group),size=2)+scale_colour_manual(values=c(Low=DOWN,High=UP),guide='none')+labs(title='FUNDC1 by hypoxia score',subtitle='Within-patient top 15% vs remainder; descriptive',x=NULL,y='Raw-count CPM')+th
pDet<-ggplot(raw,aes(patient_id,detection_pct))+geom_col(fill=DOWN,width=.65)+geom_text(aes(label=paste0(n_detected,'/',n_cells)),vjust=-.5,size=2.3)+scale_y_continuous(expand=expansion(mult=c(0,.23)))+labs(title='FUNDC1 transcript detection',subtitle=sprintf('%d / 6,196 tumor epithelial cells',sum(raw$n_detected)),x='Patient',y='Detected cells (%)')+th
save_plot(pRho,'Supp_Fig2_C1_continuous_associations',183,56,'06_supplement');save_plot(row_grid(list(pDet,pPB),c('a','b'),c(1,1)),'Supp_Fig2_C2_FUNDC1_tumor_counts',183,60,'06_supplement')
fn<-read_tab('paired','FUNDC1_TN_detection_and_CPM.csv',c('patient_id','tissue','n_cells','n_detected','total_FUNDC1','raw_CPM','detection_pct'))
fstat<-read_tab('paired','FUNDC1_edgeR_status.csv',c('gene','logFC','FDR','PValue'))
check(nrow(fn)==12&&all(table(fn$patient_id,fn$tissue)==1)&&near(fstat$logFC,fun$logFC)&&near(fstat$FDR,fun$FDR),'FUNDC1 paired DE/count mismatch')
write_tab(fn,'Supp_FUNDC1_TN_counts.csv');write_tab(fstat,'Supp_FUNDC1_edgeR_status.csv')
fn$tissue<-factor(fn$tissue,levels=c('N','T'))
paired_fun<-function(var,y,title,sub=NULL) ggplot(fn,aes(tissue,.data[[var]],group=patient_id))+geom_line(colour='#A0A5AA',linewidth=.45)+geom_point(aes(colour=tissue),size=2)+scale_colour_manual(values=tissue_pal,guide='none')+labs(title=title,subtitle=sub,x=NULL,y=y)+th
pFN1<-paired_fun('detection_pct','Detected epithelial cells (%)','FUNDC1 detection','N and T, six matched patients')
pFN2<-paired_fun('raw_CPM','Raw-count CPM','FUNDC1 aggregated expression',paste0('Paired edgeR log2FC = ',formatC(fun$logFC,format='f',digits=3),'; FDR = ',qfmt(fun$FDR)))
save_plot(row_grid(list(pFN1,pFN2),c('a','b'),c(1,1)),'Supp_Fig2_D_FUNDC1_paired_TN',183,65,'06_supplement')
cl<-read_tab('tumor','Fig2_epithelial_patient_cluster_counts.csv',c('patient_id','epithelial_cluster','Freq'))
check(sum(cl$Freq)==6196,'TUMOR cluster table count mismatch');write_tab(cl,'Supp_cluster_patient_counts.csv')
cl<-cl%>%group_by(epithelial_cluster)%>%mutate(fraction=Freq/sum(Freq))%>%ungroup()
cl$epithelial_cluster<-factor(cl$epithelial_cluster,levels=paste0('Epi-',sort(as.integer(sub('Epi-','',unique(cl$epithelial_cluster))))))
pCl<-ggplot(cl,aes(epithelial_cluster,fraction,fill=patient_id))+geom_col(width=.77)+scale_fill_manual(values=patient_pal,name='Patient')+scale_y_continuous(labels=label_percent())+labs(title='Patient composition of epithelial clusters',x=NULL,y='Fraction of cells')+th+theme(axis.text.x=element_text(angle=45,hjust=1),legend.position='bottom')
save_plot(pCl,'Supp_Fig2_E_cluster_patient_composition',183,65,'06_supplement')

s4 <- list(a=pS4a,b=pS4b,c=pS4c,d=pS4d,e=pS4e,f=pS4f_count,g=pLine)
s6 <- list(a=sensplots[[1]],b=sensplots[[2]],c=sensplots[[3]],d=pRho,e=pEq)
export_set(s4,4,c(a=65,b=65,c=65,d=85,e=100,f=80,g=183),c(a=65,b=65,c=65,d=75,e=75,f=65,g=110))
export_set(s6,6,c(a=150,b=150,c=150,d=183,e=150),c(a=56,b=56,c=56,d=56,e=65))
save_plot(pS4f_count,'S4f_epithelial_count',80,65,'06_supplement/S4')
save_plot(pS4f,'S4f_epithelial_fraction',80,65,'06_supplement/S4')
for(k in programs) save_plot(with_rows(pLine,line[line$program==k,]),paste0('S4g_',k),85,65,'06_supplement/S4')
for(k in c('MAMs','MQC','EMT')) save_plot(with_rows(pRho,rho[rho$program==k,]),paste0('S6d_',k),65,60,'06_supplement/S6')
s4_composite <- s4
s4_composite$e <- pS4e + theme(axis.text.x=element_text(angle=45,hjust=1,size=6.5))
figS4 <- cowplot::plot_grid(row_grid(s4[1:3],letters[1:3],c(1,1,1)),row_grid(s4_composite[4:6],letters[4:6],c(1,1,1)),row_grid(s4[7],'g',1),ncol=1,rel_heights=c(65,75,110))
figS6 <- cowplot::plot_grid(plotlist=s6,ncol=1,labels=letters[1:5],label_size=11,rel_heights=c(56,56,56,56,65))
save_plot(figS4,'Supplementary_Fig4',183,250,'06_supplement/S4')
save_plot(figS6,'Supplementary_Fig6',183,289,'06_supplement/S6')
if (draw_features) {
  s5 <- list(a=cowplot::plot_grid(plotlist=feature_parts,ncol=5),b=pDet,c=pPB,d=pFN1,e=pFN2)
  export_set(s5,5,c(a=183,b=91,c=91,d=91,e=91),c(a=115,b=65,c=65,d=65,e=65))
  for(k in genesS5) save_plot(feature_parts[[k]],paste0('S5a_',k),60,60,'06_supplement/S5/FeaturePlot_13_genes')
  figS5 <- cowplot::plot_grid(row_grid(s5[1],'a',1),row_grid(s5[2:3],c('b','c'),c(1,1)),row_grid(s5[4:5],c('d','e'),c(1,1)),ncol=1,rel_heights=c(115,65,65))
  save_plot(figS5,'Supplementary_Fig5',183,245,'06_supplement/S5')
} else {
  export_set(list(b=pDet,c=pPB,d=pFN1,e=pFN2),5,
             c(b=91,c=91,d=91,e=91), c(b=65,c=65,d=65,e=65))
}
