centers<-a %>% group_by(celltype_coarse) %>% summarise(UMAP1=median(UMAP1),UMAP2=median(UMAP2),.groups='drop')
xr<-range(a$UMAP1); yr<-range(a$UMAP2); dx<-diff(xr); dy<-diff(yr)
ax<-data.frame(x=xr[1]-.025*dx,y=yr[1]-.045*dy)
pA<-ggplot(aa,aes(UMAP1,UMAP2,colour=celltype_coarse))+
  geom_point(size=.19,alpha=.91,stroke=0)+
  scale_colour_manual(values=cell_pal,guide='none')+
  ggrepel::geom_text_repel(data=centers,aes(label=celltype_coarse),colour=INK,
                           size=2.50,fontface='plain',box.padding=.28,point.padding=.12,
                           min.segment.length=0,segment.size=.20,segment.colour='#777777',seed=20260427,max.overlaps=Inf,show.legend=FALSE)+
  geom_segment(data=ax,aes(x=x,y=y,xend=x+.17*dx,yend=y),inherit.aes=FALSE,linewidth=.32,colour=INK)+
  geom_segment(data=ax,aes(x=x,y=y,xend=x,yend=y+.17*dy),inherit.aes=FALSE,linewidth=.32,colour=INK)+
  geom_text(data=ax,aes(x=x+.085*dx,y=y-.045*dy,label='UMAP 1'),inherit.aes=FALSE,size=2.05,colour=INK)+
  geom_text(data=ax,aes(x=x-.045*dx,y=y+.085*dy,label='UMAP 2'),inherit.aes=FALSE,size=2.05,angle=90,colour=INK)+
  coord_equal(xlim=c(xr[1]-.09*dx,xr[2]+.07*dx),ylim=c(yr[1]-.11*dy,yr[2]+.07*dy),clip='off',expand=FALSE)+
  labs(title='OSCC cellular landscape',subtitle='28,922 cells | 6 patients',x=NULL,y=NULL)+th+
  theme(axis.text=element_blank(),axis.title=element_blank(),axis.ticks=element_blank(),axis.line=element_blank(),legend.position='none',plot.margin=margin(7,5,5,10))

blim<-max(abs(b$avg.exp.scaled),na.rm=TRUE); check(is.finite(blim)&&blim>0,'Invalid marker colour range')
marker_blocks<-vapply(marker_list,function(x) sum(x %in% markers),numeric(1))
marker_sep<-head(cumsum(marker_blocks),-1)+.5
pB<-ggplot(b,aes(features.plot,id,colour=avg.exp.scaled,size=pct.exp))+
  geom_vline(xintercept=marker_sep,colour='#B9BDC2',linewidth=.30)+geom_point(alpha=.96)+
  scale_signed(blim,'Scaled mean\nexpression',breaks=pretty(c(-blim,blim),n=4))+
  scale_size_area(max_size=3.8,limits=c(0,100),breaks=c(25,50,75,100),name='Cells expressing (%)')+
  labs(title='Canonical cell-type markers',x=NULL,y=NULL)+th+
  theme(axis.text.x=element_text(angle=55,hjust=1,vjust=1,size=7),axis.ticks=element_blank(),
        panel.grid.major=element_line(colour='#EBEDF0',linewidth=.16),legend.position='bottom',legend.box='horizontal',legend.spacing.x=unit(3,'mm'))+
  guides(colour=guide_colourbar(barwidth=unit(28,'mm'),barheight=unit(2.4,'mm'),title.position='top',order=2),size=guide_legend(title.position='top',nrow=1,order=1))

c0<-read_tab('tumor','Fig2C_celltype_program_score_summary.csv',c('celltype_coarse','program_label','mean_z','pct_high'))
c0$program<-ifelse(c0$program_label=='FUNDC1-MAMs/MQC','Composite',c0$program_label)
check(nrow(c0)==30&&setequal(c0$program,programs)&&setequal(c0$celltype_coarse,lineages)&&!anyDuplicated(c0[c('program','celltype_coarse')]),'Invalid TUMOR program summary')
c0$program<-prog_fac(c0$program); c0$celltype_coarse<-factor(c0$celltype_coarse,levels=rev(lineages))
write_tab(c0,'Fig2c_celltype_program_scores.csv')
clim<-max(abs(c0$mean_z),na.rm=TRUE)
pC<-ggplot(c0,aes(program,celltype_coarse,colour=mean_z,size=pct_high))+geom_point(alpha=.98)+
  scale_size_area(max_size=4.4,limits=c(0,100),breaks=c(25,50,75,100),name='Cells above mean (%)')+
  scale_x_discrete(labels=c(Hypoxia='Hypoxia',Composite='Composite',MAMs='MAMs',MQC='MQC',EMT='EMT'))+
  labs(title='Transcriptional programs',subtitle='Composite: FUNDC1–MAMs/MQC',x=NULL,y=NULL)+th+
  theme(axis.text.x=element_text(angle=30,hjust=1,vjust=1,size=7),axis.text.y=element_text(size=7),
        axis.ticks=element_blank(),panel.grid.major=element_line(colour='#EBEDF0',linewidth=.18),
        legend.position='bottom',legend.box='vertical',legend.box.just='left',legend.spacing.y=unit(0,'mm'),
        legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0),plot.margin=margin(5,4,3,5))+
  guides(colour=guide_colourbar(barwidth=unit(32,'mm'),barheight=unit(2.5,'mm'),title.position='left',order=2),
         size=guide_legend(nrow=1,title.position='top',order=1,override.aes=list(colour=INK,alpha=1)))+
  scale_colour_gradient2(low=DOWN,mid=MID,high=UP,midpoint=0,limits=c(-clim,clim),breaks=c(-clim,0,clim),labels=function(x) sprintf('%.2f',x),name='Mean z-score')

d<-read_tab('patient','Fig2_G_patient_deltas.csv',c('patient_id','program','delta_raw','delta_z'))
ds<-read_tab('patient','Fig2_G_patient_stats.csv',c('program','n','mean_delta_z','ci95_z','p','q_BH'))
check(nrow(d)==30&&all(table(d$program,d$patient_id)==1)&&setequal(d$patient_id,patients)&&setequal(d$program,programs)&&nrow(ds)==5&&setequal(ds$program,programs)&&all(ds$n==6),'PATIENT patient/program count mismatch')
check(near(ds$mean_delta_z,vapply(ds$program,function(k) mean(d$delta_z[d$program==k]),numeric(1))),'PATIENT plotted means do not match stored stats')
write_tab(d,'Fig2d_patient_deltas.csv');write_tab(ds,'Fig2d_patient_stats.csv')
pD<-effect_plot(d,ds,programs,'delta_z','mean_delta_z','ci95_z','q_BH','Epithelial versus non-epithelial cells','Difference in mean score (z units)','Six patient-level contrasts')

e<-read_tab('paired','TN_patient_program_scores.csv',c('patient_id','tissue','program','n_cells','mean_score'))
es<-read_tab('paired','TN_program_stats.csv',c('program','n','mean_delta','ci95','p','q_BH'))
ed<-read_tab('paired','TN_patient_program_deltas.csv',c('patient_id','program','N','T','delta','eligible'))
check(nrow(e)==60&&all(table(e$patient_id,e$tissue,e$program)==1)&&setequal(e$patient_id,patients)&&setequal(e$tissue,c('N','T'))&&setequal(e$program,programs)&&all(es$n==6)&&all(as.logical(ed$eligible)),'PAIRED paired score rows mismatch')
check(near(ed$delta,ed$T-ed$N),'PAIRED T-N delta mismatch')
check(near(es$mean_delta,vapply(es$program,function(k) mean(ed$delta[ed$program==k]),numeric(1))),'PAIRED stored means mismatch')
write_tab(e,'Fig2e_paired_epithelial_scores.csv');write_tab(es,'Fig2e_paired_program_stats.csv');write_tab(ed,'Fig2e_patient_deltas.csv')
facet_head<-programs
facet_labels<-setNames(paste0(facet_head,'\nq = ',qfmt(es$q_BH[match(programs,es$program)])),programs)
e$program<-prog_fac(e$program);e$tissue<-factor(e$tissue,levels=c('N','T'))
pE<-ggplot(e,aes(tissue,mean_score,group=patient_id))+geom_line(colour='#A0A5AA',linewidth=.42)+geom_point(aes(colour=tissue),size=1.75)+
  facet_wrap(~program,nrow=1,scales='free_y',labeller=as_labeller(facet_labels))+scale_colour_manual(values=tissue_pal,guide='none')+
  labs(title='Paired tumor–adjacent epithelial scores',subtitle='N: adjacent non-tumorous tissue; T: tumor | 6 pairs; independent y scales',x=NULL,y='Mean module score')+th+
  theme(panel.spacing=unit(3.3,'mm'),axis.text.x=element_text(size=7),strip.text=element_text(size=7.4,face='plain',margin=margin(b=3)))

f<-read_tab('paired','edgeR_T_vs_N_all_tested_genes.csv',c('gene','logFC','FDR','PValue','rank_stat'))
check(nrow(f)==10196&&!anyDuplicated(f$gene)&&all(is.finite(f$logFC))&&all(is.finite(f$FDR))&&all(f$FDR>=0 & f$FDR<=1),'PAIRED DE table mismatch')
fun<-f[f$gene=='FUNDC1',];check(nrow(fun)==1,'FUNDC1 must be present in DE table')
f$direction<-factor(ifelse(f$FDR<.05 & f$logFC>0,'Higher in T',ifelse(f$FDR<.05 & f$logFC<0,'Lower in T','Not significant')),levels=c('Lower in T','Not significant','Higher in T'))
f$y_plot<--log10(pmax(f$FDR,.Machine$double.xmin))
write_tab(f,'Fig2f_all_DE_genes.csv')
nup<-sum(f$direction=='Higher in T');ndn<-sum(f$direction=='Lower in T')
focus_genes<-c('HIF1A','SLC2A1','P4HA1','P4HA2','MFN2','DNM1L','ITPR3','FUNDC1','PINK1','VDAC1')
plot_genes<-c('HIF1A','SLC2A1','P4HA1','MFN2','DNM1L','ITPR3','FUNDC1','PINK1')
all_focus<-f[match(intersect(focus_genes,f$gene),f$gene),]
fl<-f[match(intersect(plot_genes,f$gene),f$gene),];ff<-f[order(f$direction!='Not significant'),]
write_tab(data.frame(gene=focus_genes,tested=focus_genes%in%f$gene,plotted=focus_genes%in%fl$gene),'Fig2f_fixed_label_manifest.csv')
write_tab(all_focus,'Fig2f_all_fixed_marker_results.csv');write_tab(fl,'Fig2f_labelled_genes.csv')
pF<-ggplot(ff,aes(logFC,y_plot,colour=direction))+geom_point(size=.58,alpha=.65,stroke=0)+
  geom_hline(yintercept=-log10(.05),linetype='dashed',linewidth=.35,colour='#777E85')+
  geom_vline(xintercept=0,linewidth=.25,colour='#A0A5AA')+
  geom_point(data=fl,shape=21,fill='white',colour=INK,size=1.6,stroke=.45)+
  ggrepel::geom_text_repel(data=fl,aes(label=gene),colour=INK,size=2.35,seed=20260427,box.padding=.32,point.padding=.20,force=2.0,force_pull=.35,max.time=3,max.iter=30000,min.segment.length=0,segment.colour='#777777',segment.size=.22,max.overlaps=Inf,show.legend=FALSE)+
  scale_colour_manual(values=c('Lower in T'=DOWN,'Not significant'=NS,'Higher in T'=UP),name=NULL)+
  labs(title='Paired epithelial DE',subtitle=paste0('10,196 tested genes\n',ndn,' lower; ',nup,' higher (FDR < 0.05)'),x=expression(log[2]~'fold change (T/N)'),y=expression(-log[10]~'BH FDR'))+th+
  theme(legend.position='bottom')+guides(colour=guide_legend(nrow=2,override.aes=list(size=2,alpha=1)))

ga<-read_tab('paired','GSEA_all_results.csv',c('pathway','NES','padj','pval','size'))
g<-read_tab('paired','GSEA_focus_results.csv',c('pathway','NES','padj','pval','size'))
check(nrow(ga)==56&&!anyDuplicated(ga$pathway)&&nrow(g)==11&&!anyDuplicated(g$pathway),'Unexpected PAIRED GSEA family/focus size')
idx<-match(g$pathway,ga$pathway); check(!anyNA(idx)&&near(g$NES,ga$NES[idx])&&near(g$padj,ga$padj[idx]),'GSEA focus differs from full table')
pretty_gsea<-c(GOBP_AUTOPHAGY_OF_MITOCHONDRION='Autophagy of mitochondrion',GOBP_MITOCHONDRIAL_ELECTRON_TRANSPORT_NADH_TO_UBIQUINONE='NADH to ubiquinone transport',GOBP_MITOCHONDRIAL_FISSION='Mitochondrial fission',GOBP_MITOCHONDRIAL_FUSION='Mitochondrial fusion',GOBP_MITOCHONDRION_ORGANIZATION='Mitochondrion organization',GOBP_MITOPHAGY='Mitophagy',HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION='EMT',HALLMARK_GLYCOLYSIS='Glycolysis',HALLMARK_HYPOXIA='Hypoxia',HALLMARK_OXIDATIVE_PHOSPHORYLATION='Oxidative phosphorylation',HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY='Reactive oxygen species')
check(setequal(g$pathway,names(pretty_gsea)),'Focus set changed; do not silently omit pathways')
g$label<-unname(pretty_gsea[g$pathway])
order_labels<-c('Hypoxia','Glycolysis','Oxidative phosphorylation','NADH to ubiquinone transport','Reactive oxygen species',
                'Mitophagy','Autophagy of mitochondrion','Mitochondrion organization','Mitochondrial fission','Mitochondrial fusion','EMT')
g<-g[match(order_labels,g$label),]; check(!anyNA(g$pathway),'GSEA functional display order mismatch')
g$yy<-c(13,12,11,10,9,7,6,5,4,3,1)
g$direction<-ifelse(g$padj<.05 & g$NES>0,'Positive enrichment',ifelse(g$padj<.05 & g$NES<0,'Negative enrichment','Not significant'))
g$q_label<-paste0('q = ',qfmt(g$padj));write_tab(g,'Fig2g_focus_GSEA.csv');write_tab(ga,'Fig2g_all_56_GSEA.csv')
lab_g<-c('Hypoxia','Glycolysis','Oxidative phosphorylation','NADH to ubiquinone\ntransport','Reactive oxygen species',
         'Mitophagy','Autophagy of mitochondrion','Mitochondrion organization','Mitochondrial fission','Mitochondrial fusion','EMT')
pG<-ggplot(g,aes(NES,yy,fill=direction))+
  geom_hline(yintercept=c(8,2),colour='#DADDE1',linewidth=.3)+
  geom_vline(xintercept=0,colour='#80868B',linewidth=.35)+geom_col(orientation='y',width=.64)+
  geom_text(aes(x=3.52,y=yy,label=q_label),hjust=0,size=2.2,colour=INK,inherit.aes=FALSE)+
  scale_y_continuous(breaks=g$yy,labels=lab_g,expand=expansion(add=.55))+
  scale_x_continuous(breaks=-2:3)+coord_cartesian(xlim=c(min(-2.1,min(g$NES)-.15),5.8),clip='off')+
  scale_fill_manual(values=c('Positive enrichment'=UP,'Negative enrichment'=DOWN,'Not significant'=NS),labels=c('Negative enrichment'='Negative (q < 0.05)','Positive enrichment'='Positive (q < 0.05)','Not significant'='q >= 0.05'),name=NULL)+
  labs(title='Gene set enrichment analysis',subtitle='11 selected sets; FDR across all 56 tested',x='Normalized enrichment score (T vs N)',y=NULL)+th+
  theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(size=6.6),legend.position='bottom',plot.margin=margin(5,6,4,3))+
  guides(fill=guide_legend(nrow=2,byrow=TRUE))
parts<-list(a=pA,b=pB,c=pC,d=pD,e=pE,f=pF,g=pG)
widths<-c(a=65,b=118,c=83,d=100,e=183,f=80,g=103); heights<-c(a=58,b=58,c=69,d=69,e=53,f=80,g=80)
for(k in names(parts)) save_plot(parts[[k]],paste0('Fig2',k),widths[k],heights[k])
for(k in programs) save_plot(with_rows(pE,e[e$program==k,]),paste0('Fig2e_',k),65,65,'02_panels/Fig2e_subpanels')
row1<-row_grid(list(pA,pB),c('a','b'),c(65,118))
row2<-row_grid(list(pC,pD),c('c','d'),c(83,100))
row3<-row_grid(list(pE),'e',1)
row4<-row_grid(list(pF,pG),c('f','g'),c(80,103))
fig<-cowplot::plot_grid(row1,row2,row3,row4,ncol=1,rel_heights=c(58,69,53,80),align='none')
save_plot(fig,'Figure2',183,260,'03_composite')
save_plot(fig,'Figure2_compact',183,254,'03_composite')
save_plot(fig,'Figure2_230mm',183,230,'03_composite')
logmsg('Figure 2 panels and composites exported.')
