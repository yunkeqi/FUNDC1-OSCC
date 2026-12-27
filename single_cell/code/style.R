patients<-sprintf('P%02d',1:6)
sample_labels <- setNames(c('A1_T','A2_T','A3_T','B1_T','B2_T','B3_T'),patients)
lineages<-c('Epithelial','CAF','TAM/Myeloid','T/NK','B cell','Endothelial')
programs<-c('Hypoxia','Composite','MAMs','MQC','EMT')
short_program<-c(Hypoxia='Hypoxia',Composite='FUNDC1–MAMs/MQC\ncomposite',MAMs='MAMs',MQC='MQC',EMT='EMT')
program_pal<-c(Hypoxia='#BC837C',Composite='#A395B1',MAMs='#C2AB7D',MQC='#86A497',EMT='#7799B4')
cell_pal<-c(Epithelial='#BC837C',CAF='#86A497',`TAM/Myeloid`='#A395B1',`T/NK`='#7799B4',`B cell`='#C2AB7D',Endothelial='#A5ADB2')
patient_pal<-setNames(c('#7799B4','#BC837C','#86A497','#A395B1','#C2AB7D','#A5ADB2'),patients)
UP<-'#BD827C'; DOWN<-'#7598B2'; NS<-'#D6D9DB'; INK<-'#262B30'; MID<-'#F5F5F3'
tissue_pal<-c(N=DOWN,T=UP)
qc_pal <- list(
  nFeature_RNA=c(fill='#B8CCD9',line='#526C7E',point='#9EAFBD'),
  nCount_RNA=c(fill='#DCC9B7',line='#8B7058',point='#BCA892'),
  percent.mt=c(fill='#B5CD9D',line='#6D8A5F',point='#9EB68B')
)
qfmt<-function(x) vapply(x,function(v) if(!is.finite(v)) 'NA' else if(v<.001) formatC(v,format='e',digits=1) else formatC(v,format='f',digits=4),character(1))
prog_fac<-function(x) factor(x,levels=programs)
th<-theme_classic(base_size=8,base_family='sans')+theme(
  text=element_text(colour=INK),axis.text=element_text(colour=INK,size=7),
  axis.title=element_text(size=8),axis.line=element_line(linewidth=.35),
  axis.ticks=element_line(linewidth=.3),axis.ticks.length=unit(1.3,'mm'),
  plot.title=element_text(size=9,face='bold',hjust=0,margin=margin(b=3)),
  plot.subtitle=element_text(size=7,colour=INK,margin=margin(b=3)),
  legend.title=element_text(size=7),legend.text=element_text(size=6.5),
  legend.key.height=unit(2.8,'mm'),legend.key.width=unit(3.2,'mm'),
  legend.spacing.x=unit(1.1,'mm'),legend.margin=margin(0,0,0,0),
  plot.margin=margin(7,5,4,9),strip.background=element_blank(),
  strip.text=element_text(size=7,face='bold'),panel.spacing=unit(2.2,'mm'),
  plot.background=element_rect(fill='white',colour=NA))
scale_signed<-function(lim,name,breaks=waiver()) scale_colour_gradient2(low=DOWN,mid=MID,high=UP,midpoint=0,limits=c(-lim,lim),breaks=breaks,name=name)
marker_list<-list(Epithelial=c('KRT5','KRT14','EPCAM','TP63'),CAF=c('COL1A1','COL3A1','DCN','ACTA2','FAP'),
                  `TAM/Myeloid`=c('LST1','CTSS','APOE','TYROBP','CD68'),`T/NK`=c('CD3D','IL7R','NKG7','GZMB'),
                  `B cell`=c('MS4A1','CD79A','CD79B','MZB1'),Endothelial=c('PECAM1','VWF','KDR','CLDN5'))
genesS5 <- c('FUNDC1','CALR','VDAC1','HIF1A','CA9','PINK1','PRKN','MAP1LC3B','SQSTM1','DNM1L','MFN1','MFN2','OPA1')
effect_plot<-function(d,s,lev,value,avg,ci,q,title,xlabel,subtitle=NULL){
  d<-as.data.frame(d); s<-as.data.frame(s)
  d$yy<-match(as.character(d$program),rev(lev)); s$yy<-match(as.character(s$program),rev(lev))
  d$x<-d[[value]]; s$x<-s[[avg]]; s$low<-s$x-s[[ci]]; s$high<-s$x+s[[ci]]
  rr<-range(c(0,d$x,s$low,s$high),finite=TRUE); span<-max(diff(rr),.001)
  lo<-rr[1]-.07*span; qx<-rr[2]+.13*span; hi<-rr[2]+.47*span
  s$lab<-paste0('q = ',qfmt(s[[q]])); br<-pretty(rr,n=4); br<-br[br>=lo & br<=rr[2]+.03*span]
  ggplot()+geom_vline(xintercept=0,colour='#9AA0A6',linetype='dashed',linewidth=.35)+
    geom_point(data=d,aes(x,yy,colour=program),position=position_jitter(width=0,height=.13,seed=20260427),size=1.75,alpha=.72,na.rm=TRUE)+
    geom_segment(data=s,aes(x=low,xend=high,y=yy,yend=yy,colour=program),linewidth=.72,na.rm=TRUE)+
    geom_point(data=s,aes(x,yy,fill=program),shape=23,colour=INK,stroke=.35,size=2.9,na.rm=TRUE)+
    scale_colour_manual(values=program_pal,guide='none')+scale_fill_manual(values=program_pal,guide='none')+
    geom_text(data=s,aes(x=qx,y=yy,label=lab),size=2.3,hjust=0,colour=INK)+
    scale_y_continuous(breaks=seq_along(lev),labels=unname(short_program[rev(lev)]),limits=c(.55,length(lev)+.45))+
    scale_x_continuous(breaks=br)+coord_cartesian(xlim=c(lo,hi),clip='off')+
    labs(title=title,subtitle=subtitle,x=xlabel,y=NULL)+th+theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),plot.margin=margin(5,7,4,5))
}
row_grid<-function(plots,labels,rel_widths) cowplot::plot_grid(plotlist=plots,labels=labels,rel_widths=rel_widths,nrow=1,label_size=11,label_fontface='bold',label_x=.008,label_y=.995,hjust=0,vjust=1.05,align='none')
export_set <- function(plots,num,w,h) {
  for(k in names(plots)) save_plot(plots[[k]],paste0('S',num,k),w[[k]],h[[k]],paste0('06_supplement/S',num))
}

with_rows <- function(plot, dat) { plot$data <- dat; plot }
