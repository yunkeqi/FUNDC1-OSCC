qc<-read_tab('paired','QC_and_epithelial_counts.csv',c('patient_id','tissue','post_QC','epithelial_post'))
check(nrow(qc)==12L && setequal(qc$patient_id,patients) && all(table(qc$patient_id,qc$tissue)==1L),'PAIRED cohort must contain six complete N/T pairs')
check(setequal(qc$tissue,c('N','T')),'Unexpected PAIRED tissue code')
check(sum(qc$post_QC)==49961 && sum(qc$epithelial_post)==12889,'PAIRED differs from study cohort')
check(sum(qc$post_QC[qc$tissue=='T'])==28922 && sum(qc$epithelial_post[qc$tissue=='T'])==6196,'PAIRED tumor counts differ from TUMOR')
qc_match<-read_tab('paired','T_QC_concordance.csv',c('patient_id','match_QC','post_QC_tumor','post_QC_paired'))
check(nrow(qc_match)==6 && setequal(qc_match$patient_id,patients) && all(as.logical(qc_match$match_QC)) && all(qc_match$post_QC_tumor==qc_match$post_QC_paired),'tumor and paired tumor QC mismatch')

if (mode=='tables' && !file.exists(input_file(file.path(tables,'pair_eligibility.csv')))) {
  elig <- transform(qc, eligible_specimen=epithelial_post>=30)
  elig$complete_pair <- ave(elig$eligible_specimen,elig$patient_id,FUN=all)
} else {
  elig<-read_tab('paired','pair_eligibility.csv',c('patient_id','tissue','eligible_specimen','complete_pair'))
}
check(nrow(elig)==12 && all(as.logical(elig$eligible_specimen)) && all(as.logical(elig$complete_pair)),'Some paired specimens are ineligible')

check(identical(sort(qc$sample_id),sort(c(unname(sample_labels),sub('_T$','_N',unname(sample_labels))))) &&
        all(qc$sample_id==paste0(sub('_T$','',sample_labels[qc$patient_id]),'_',qc$tissue)) &&
        sum(qc$pre_QC)==64366 && all(qc$epithelial_post>=30), 'N/T sample labels or input cell counts are inconsistent')
check(setequal(elig$sample_id, qc$sample_id) && all(elig$epithelial_post[match(qc$sample_id,elig$sample_id)]==qc$epithelial_post),
      'Eligibility differs from specimen counts')
write_tab(elig,'pair_eligibility.csv')
if (mode=='tables') {
  md <- a
  md$orig.ident <- unname(sample_labels[md$patient_id])
  md$tissue <- 'Tumor'
} else {
  md<-read_tab('tumor','Fig2_global_metadata_with_program_scores.csv',c('cell','patient_id','tissue','celltype_coarse','orig.ident'))
}
check(nrow(md)==28922 && !anyDuplicated(md$cell) && all(md$tissue=='Tumor') && setequal(md$celltype_coarse,lineages) && setequal(md$patient_id,patients),'TUMOR global metadata mismatch')
check(sum(md$celltype_coarse=='Epithelial')==6196,'TUMOR epithelial count mismatch')
check(all(as.character(md$orig.ident)==unname(sample_labels[as.character(md$patient_id)])),'TUMOR original sample names differ from the patient mapping')
for(pid in patients) {
  x<-md[md$patient_id==pid,]; y<-qc[qc$patient_id==pid & qc$tissue=='T',]
  check(nrow(x)==y$post_QC && sum(x$celltype_coarse=='Epithelial')==y$epithelial_post,paste('Patient count mismatch:',pid))
}
write_tab(qc,'cohort_counts.csv'); write_tab(qc_match,'QC_concordance.csv')
logmsg('Cohort checks passed: 28,922 tumor cells, 6,196 tumor epithelial; 49,961 paired cells, 12,889 paired epithelial; six patients.')

check(near(qc_match$post_QC_paired,qc$post_QC[match(qc_match$sample_id,qc$sample_id)]),
      'QC concordance does not match the paired table')
