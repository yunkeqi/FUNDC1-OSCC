# Tumor cell processing and program scores

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(tibble); library(tidyr); library(dplyr)
})
ROOT <- TUMOR
set.seed(20260427)
dir.create(ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "00_objects"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "01_qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "02_panels"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "03_composite"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "04_tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ROOT, "05_logs"), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(INPUT)) stop("Input RData not found: ", INPUT)
input_env <- new.env(parent = globalenv())
load(INPUT, envir = input_env)
if (!exists("sce.all.filt", envir = input_env, inherits = FALSE)) stop("Missing sce.all.filt")
source_obj <- input_env$sce.all.filt
if (!inherits(source_obj, "Seurat")) stop("Input is not a Seurat object")
DefaultAssay(source_obj) <- "RNA"
source_meta <- source_obj@meta.data
if (!"orig.ident" %in% colnames(source_meta)) stop("Missing orig.ident")
tumor_ids <- c("A1_T", "A2_T", "A3_T", "B1_T", "B2_T", "B3_T")
patient_map <- setNames(sprintf("P%02d", seq_along(tumor_ids)), tumor_ids)
sid <- as.character(source_meta$orig.ident)
if (anyNA(sid)) stop("Missing specimen labels in input")
if (!all(tumor_ids %in% sid)) stop("Missing expected tumor specimens: ", paste(setdiff(tumor_ids, sid), collapse=", "))
keep_cells <- rownames(source_meta)[sid %in% tumor_ids]
if ("Two_groups" %in% names(source_meta) && !isTRUE(all(as.character(source_meta[keep_cells, "Two_groups"]) == "T"))) {
  stop("Specimen allowlist conflicts with Two_groups metadata; verify labels")
}
n_input <- ncol(source_obj)
source_obj <- subset(source_obj, cells=keep_cells)
if (inherits(source_obj[["RNA"]], "Assay5")) {
  source_obj <- SeuratObject::JoinLayers(source_obj, assay="RNA")
  counts <- SeuratObject::LayerData(source_obj, assay="RNA", layer="counts")
} else {
  counts <- GetAssayData(source_obj, assay="RNA", slot="counts")
}
if (nrow(counts) < 1L || ncol(counts) != length(keep_cells) || !setequal(colnames(counts), keep_cells)) stop("RNA count matrix does not match tumor cell selection")

vals <- if (inherits(counts,'sparseMatrix')) counts@x else counts
stopifnot(all(is.finite(vals)),all(vals>=0),all(vals==round(vals)))
rm(vals)
meta <- data.frame(orig.ident=as.character(source_meta[colnames(counts), "orig.ident"]), row.names=colnames(counts))
meta$patient_id <- unname(patient_map[meta$orig.ident])
meta$tissue <- "Tumor"
meta$celltype_fine_original <- as.character(Idents(source_obj)[colnames(counts)])
if (!any(grepl("Epithel", meta$celltype_fine_original, ignore.case=TRUE))) {
  if ("celltype" %in% names(source_meta) && any(grepl("Epithel", source_meta[colnames(counts), "celltype"], ignore.case=TRUE))) {
    meta$celltype_fine_original <- as.character(source_meta[colnames(counts), "celltype"])
  } else stop("Cannot identify epithelial labels; inspect original cell-type annotation")
}
mt_features <- grep("^MT[-.]", rownames(counts), ignore.case=TRUE, value=TRUE)
mt_source <- "Unavailable"
meta$percent.mt <- NA_real_
if (length(mt_features) > 0L) {
  mt_counts <- Matrix::colSums(counts[mt_features, , drop=FALSE])
  total_counts <- Matrix::colSums(counts)
  if (any(mt_counts > 0, na.rm=TRUE)) {
    meta$percent.mt <- ifelse(total_counts > 0, 100 * mt_counts / total_counts, NA_real_)
    mt_source <- "Calculated from RNA counts"
  }
}
if (mt_source == "Unavailable") {
  for (nm in intersect(c("percent.mt", "percent_mito", "percent.mito"), names(source_meta))) {
    x <- suppressWarnings(as.numeric(as.character(source_meta[colnames(counts), nm])))
    if (all(is.finite(x) & x >= 0 & x <= 100) && any(x > 0)) {
      meta$percent.mt <- x; mt_source <- paste("Inherited metadata:", nm); break
    }
  }
}
if (mt_source=='Unavailable') stop('No mitochondrial percentages. Cannot reproduce this QC cohort.')
seu <- CreateSeuratObject(counts=counts, assay="RNA", project="OSCC_tumor", meta.data=meta, min.cells=0, min.features=0)
seu$orig.ident <- meta[colnames(seu), "orig.ident"]
rm(source_obj, source_meta, input_env, counts, meta, keep_cells, sid)
invisible(gc())

fine_id <- as.character(seu$celltype_fine_original)
coarse <- rep(NA_character_, length(fine_id))
coarse[grepl("Epithel", fine_id, ignore.case=TRUE)] <- "Epithelial"
coarse[grepl("Fibro|CAF", fine_id, ignore.case=TRUE)] <- "CAF"
coarse[grepl("Macro|TAM|Dendritic|Mastoc|Mono|Myeloid", fine_id, ignore.case=TRUE)] <- "TAM/Myeloid"
coarse[grepl("NK|T cell|T.cells|T/NK", fine_id, ignore.case=TRUE)] <- "T/NK"
coarse[grepl("B cell|B.cells|B lineage|B.lineage|Plasma", fine_id, ignore.case=TRUE)] <- "B cell"
coarse[grepl("Endothel", fine_id, ignore.case=TRUE)] <- "Endothelial"
coarse[is.na(coarse)] <- "Other"
seu$celltype_coarse <- factor(coarse, levels=c("Epithelial","CAF","TAM/Myeloid","T/NK","B cell","Endothelial","Other"))
write.csv(as.data.frame(table(original_label=seu$celltype_fine_original, coarse_label=seu$celltype_coarse)), file.path(ROOT,"04_tables","Fig2_celltype_annotation_mapping.csv"), row.names=FALSE)
pre_qc <- table(factor(seu$orig.ident, levels=tumor_ids))

qc_keep <- seu$nFeature_RNA > 200 & seu$nFeature_RNA < 6000
if (mt_source != "Unavailable") qc_keep <- qc_keep & is.finite(seu$percent.mt) & seu$percent.mt < 20
seu <- subset(seu, cells=colnames(seu)[which(qc_keep)])
post_qc <- table(factor(seu$orig.ident, levels=tumor_ids))
if (any(post_qc == 0L)) stop("A tumor specimen has no retained cells after QC; investigate")
write.csv(data.frame(sample_id=tumor_ids, patient_id=unname(patient_map[tumor_ids]), pre_QC=as.integer(pre_qc), post_QC=as.integer(post_qc)), file.path(ROOT,"04_tables","Fig2_tumor_sample_inclusion.csv"), row.names=FALSE)
writeLines(c(paste("Source accession: HRA011848"), paste("Input cells (all specimens):", n_input), paste("Tumor cells before QC:", sum(pre_qc)), paste("Tumor cells after QC:", ncol(seu)), paste("MT QC source:", mt_source)), file.path(ROOT,"05_logs","Fig2_object_check.txt"))
write.table(table(seu$celltype_coarse), file=file.path(ROOT,"04_tables","Fig2_celltype_coarse_counts.tsv"), sep="\t", quote=FALSE)

stopifnot(identical(as.integer(post_qc),c(1897L,3669L,10838L,6598L,2862L,3058L)),
          sum(seu$celltype_coarse=='Epithelial')==6196L,!any(seu$celltype_coarse=='Other'))
seu <- NormalizeData(seu, normalization.method="LogNormalize", scale.factor=1e4, verbose=FALSE)
seu <- FindVariableFeatures(seu, selection.method="vst", nfeatures=2000, verbose=FALSE)
seu <- ScaleData(seu, features=VariableFeatures(seu), verbose=FALSE)
seu <- RunPCA(seu, features=VariableFeatures(seu), npcs=30, verbose=FALSE)
seu <- FindNeighbors(seu, dims=1:30, verbose=FALSE)
seu <- FindClusters(seu, resolution=0.6, random.seed=20260427, verbose=FALSE)
seu <- RunUMAP(seu, dims=1:30, umap.method="uwot", metric="cosine", seed.use=20260427, verbose=FALSE)
saveRDS(seu, file.path(ROOT,"00_objects","Fig2_step1_global_processed.rds"))
genesets <- list(
  Hypoxia = c("HIF1A","EPAS1","CA9","SLC2A1","VEGFA","ALDOA","LDHA","PGK1","ENO1","P4HA1","P4HA2","BNIP3","NDRG1"),
  MAMs = c("FUNDC1","CALR","HSPA9","VDAC1","VDAC2","MFN2","RMDN3","VAPB","ITPR1","ITPR2","ITPR3","MCU","PACS2"),
  MQC = c("PINK1","PRKN","BNIP3","BNIP3L","FUNDC1","SQSTM1","OPTN","TBK1","MAP1LC3B","GABARAPL1","ATG5","ATG7","DNM1L","MFN1","MFN2","OPA1","TOMM20","VDAC1"),
  EMT = c("VIM","FN1","ITGA5","ITGB1","SNAI1","SNAI2","ZEB1","ZEB2","TWIST1","MMP2","MMP9","TAGLN","COL1A1","COL1A2")
)

fundc1_mams_mqc_genes <- c(
  "FUNDC1","BNIP3","BNIP3L","HIF1A","CA9","SLC2A1","NDRG1",
  "CALR","HSPA9","VDAC1","MFN2","ITPR3","MCU","SQSTM1","MAP1LC3B","GABARAPL1"
)

resolve_genes2 <- function(genes, object) {
  rn <- rownames(object)
  rn_upper <- toupper(rn)
  matched <- rn[match(toupper(genes), rn_upper)]
  alias_idx <- which(toupper(genes) == "RMDN3" & is.na(matched))
  if (length(alias_idx)) matched[alias_idx] <- rn[match("PTPIP51", rn_upper)]
  unique(matched[!is.na(matched)])
}

drop_meta_cols2 <- function(object, patterns) {
  cols_remove <- unique(unlist(lapply(patterns, function(x) {
    grep(paste0("^", x), colnames(object@meta.data), value = TRUE)
  })))
  cols_remove <- intersect(cols_remove, colnames(object@meta.data))
  if (length(cols_remove) > 0) {
    object@meta.data <- object@meta.data[, setdiff(colnames(object@meta.data), cols_remove), drop = FALSE]
  }
  object
}

add_named_score2 <- function(object, genes, prefix, final_name) {
  genes_use <- resolve_genes2(genes, object)
  message(final_name, " hits: ", length(genes_use), " | ", paste(genes_use, collapse = ", "))
  if (length(genes_use) < 2) stop("Insufficient matched genes for ", final_name)
  object <- AddModuleScore(object, features = list(genes_use), name = prefix, assay = DefaultAssay(object), seed = 20260427)
  tmp_col <- paste0(prefix, "1")
  object@meta.data[[final_name]] <- object@meta.data[[tmp_col]]
  object@meta.data[[tmp_col]] <- NULL
  object
}

nonoverlap_sets <- lapply(genesets, setdiff, y=fundc1_mams_mqc_genes)
all_sets <- c(list(Composite=fundc1_mams_mqc_genes), genesets,
              setNames(nonoverlap_sets, paste0(names(nonoverlap_sets), "_nonoverlap")))
manifest <- bind_rows(lapply(names(all_sets), function(nm) {
  genes <- all_sets[[nm]]
  hits <- vapply(genes, function(g) { z <- resolve_genes2(g, seu); if(length(z)) z[1] else NA_character_ }, character(1))
  data.frame(signature=nm, predefined_gene=genes, matched_feature=unname(hits),
             matched=!is.na(hits), stringsAsFactors=FALSE)
}))
write.csv(manifest, file.path(ROOT,"04_tables","Fig2_gene_signature_manifest.csv"),row.names=FALSE)
write.csv(data.frame(program=names(genesets), n_predefined=lengths(genesets),
                     n_overlap=lengths(lapply(genesets, intersect, y=fundc1_mams_mqc_genes)),
                     n_nonoverlap=lengths(nonoverlap_sets)), file.path(ROOT,"04_tables","Fig2_signature_overlap.csv"),row.names=FALSE)
DefaultAssay(seu) <- "RNA"
seu <- drop_meta_cols2(seu, c("Hypoxia_Score_global","FUNDC1_MAMs_MQC_Score_global","MAMs_Score_global","MQC_Score_global","EMT_Score_global"))
seu <- add_named_score2(seu, genesets$Hypoxia, "Hypoxia_global_tmp", "Hypoxia_Score_global")
seu <- add_named_score2(seu, fundc1_mams_mqc_genes, "FUNDC1_MAMs_MQC_global_tmp", "FUNDC1_MAMs_MQC_Score_global")
seu <- add_named_score2(seu, genesets$MAMs, "MAMs_global_tmp", "MAMs_Score_global")
seu <- add_named_score2(seu, genesets$MQC, "MQC_global_tmp", "MQC_Score_global")
seu <- add_named_score2(seu, genesets$EMT, "EMT_global_tmp", "EMT_Score_global")
saveRDS(seu, file.path(ROOT, "00_objects", "Fig2_global_with_program_scores.rds"))
program_cols_global <- c("Hypoxia_Score_global","FUNDC1_MAMs_MQC_Score_global","MAMs_Score_global","MQC_Score_global","EMT_Score_global")
program_label_map_global <- c(
  "Hypoxia_Score_global" = "Hypoxia",
  "FUNDC1_MAMs_MQC_Score_global" = "FUNDC1-MAMs/MQC",
  "MAMs_Score_global" = "MAMs",
  "MQC_Score_global" = "MQC",
  "EMT_Score_global" = "EMT"
)

score_long_global <- seu@meta.data %>%
  rownames_to_column("cell") %>%
  select(cell, celltype_coarse, all_of(program_cols_global)) %>%
  pivot_longer(cols = all_of(program_cols_global), names_to = "program", values_to = "score") %>%
  mutate(
    program_label = factor(program_label_map_global[program],
                           levels = c("Hypoxia","FUNDC1-MAMs/MQC","MAMs","MQC","EMT")),
    celltype_coarse = factor(celltype_coarse, levels = rev(levels(seu$celltype_coarse)))
  )

score_summary_global <- score_long_global %>%
  group_by(program_label) %>%
  mutate(score_z = as.numeric(scale(score))) %>%
  ungroup() %>%
  group_by(celltype_coarse, program_label) %>%
  summarise(mean_z = mean(score_z, na.rm = TRUE),
            pct_high = mean(score_z > 0, na.rm = TRUE) * 100,
            .groups = "drop")

write.csv(score_summary_global, file.path(ROOT, "04_tables", "Fig2C_celltype_program_score_summary.csv"), row.names = FALSE)
epi <- subset(seu, subset = celltype_coarse == "Epithelial" & tissue == "Tumor")
if (ncol(epi) < 100) stop("Epithelial cells are too few. Please check celltype_coarse annotation.")

DefaultAssay(epi) <- "RNA"
epi <- NormalizeData(epi, verbose = FALSE)
epi <- FindVariableFeatures(epi, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
epi <- ScaleData(epi, features = VariableFeatures(epi), verbose = FALSE)
epi <- RunPCA(epi, features = VariableFeatures(epi), npcs=25, verbose = FALSE)
epi <- FindNeighbors(epi, dims = 1:25, verbose = FALSE)
epi <- FindClusters(epi, resolution = 0.5, random.seed=20260427, verbose = FALSE)
epi <- RunUMAP(epi, dims = 1:25, umap.method = "uwot", metric = "cosine", seed.use = 20260427, verbose = FALSE)

epi$epi_cluster <- paste0("Epi-", as.character(epi$seurat_clusters))
saveRDS(epi, file.path(ROOT, "00_objects", "Fig2_epithelial_processed.rds"))
epi <- drop_meta_cols2(epi, c("FUNDC1_Module","Hypoxia_Score","MAMs_Score","MQC_Score","EMT_Score","FUNDC1_group"))
epi <- add_named_score2(epi, fundc1_mams_mqc_genes, "FUNDC1_Module_tmp", "FUNDC1_Module")
epi <- add_named_score2(epi, genesets$Hypoxia, "Hypoxia_Score_tmp", "Hypoxia_Score")
epi <- add_named_score2(epi, genesets$MAMs, "MAMs_Score_tmp", "MAMs_Score")
epi <- add_named_score2(epi, genesets$MQC, "MQC_Score_tmp", "MQC_Score")
epi <- add_named_score2(epi, genesets$EMT, "EMT_Score_tmp", "EMT_Score")

for (nm in names(nonoverlap_sets)) {
  epi <- add_named_score2(epi, nonoverlap_sets[[nm]], paste0(nm,"_no_tmp"), paste0(nm,"_nonoverlap"))
}
MIN_GROUP <- 10L
md <- epi@meta.data
if (any(!is.finite(md$FUNDC1_Module))) stop("Nonfinite composite scores; inspect expression data")
within_group <- setNames(rep("Low",nrow(md)),rownames(md))
rank_ids <- function(ids) ids[order(-md[ids,"FUNDC1_Module"], ids)]
for (pid in unique(md$patient_id)) {
  ids <- rownames(md)[md$patient_id==pid]
  n_high <- floor(length(ids)*0.15)
  if (n_high > 0L) within_group[head(rank_ids(ids), n_high)] <- "High"
}
global_group <- setNames(rep("Low",nrow(md)),rownames(md))
global_group[head(rank_ids(rownames(md)),floor(nrow(md)*0.15))] <- "High"
epi$FUNDC1_group <- factor(within_group[colnames(epi)], levels=c("Low","High"))
epi$FUNDC1_group_global <- factor(global_group[colnames(epi)], levels=c("Low","High"))
write.csv(as.data.frame(table(patient_id=epi$patient_id, score_group=epi$FUNDC1_group)), file.path(ROOT,"04_tables","Fig2G_patient_group_counts.csv"),row.names=FALSE)
write.csv(as.data.frame(table(patient_id=epi$patient_id, epithelial_cluster=epi$epi_cluster)), file.path(ROOT,"04_tables","Fig2_epithelial_patient_cluster_counts.csv"),row.names=FALSE)
saveRDS(epi, file.path(ROOT,"00_objects","Fig2_epithelial_program_scores.rds"))
exact_signed_rank <- function(d) {
  d <- d[is.finite(d)]
  if(length(d)<3L) return(NA_real_)
  d <- d[d!=0]
  if(!length(d)) return(1)
  r <- rank(abs(d),ties.method="average")
  obs <- abs(sum(sign(d)*r))
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),length(r))))
  mean(abs(drop(signs %*% r)) >= obs - 1e-10)
}
metric_levels <- c("Hypoxia","MAMs","MQC","EMT")
compute_deltas <- function(group_col, score_cols, tag) {
  m <- epi@meta.data
  long <- m %>% select(patient_id, all_of(group_col), all_of(score_cols)) %>%
    rename(score_group=all_of(group_col)) %>%
    pivot_longer(cols=all_of(score_cols),names_to="metric",values_to="score") %>%
    group_by(patient_id,score_group,metric) %>%
    summarise(n_valid=sum(is.finite(score)), avg=if(any(is.finite(score))) mean(score[is.finite(score)]) else NA_real_, .groups="drop")
  long <- long %>% ungroup() %>% complete(patient_id=unname(patient_map),metric=score_cols,
                                          score_group=factor(c("Low","High"),levels=c("Low","High")), fill=list(n_valid=0L))
  all <- long %>% pivot_wider(names_from=score_group, values_from=c(n_valid,avg)) %>%
    mutate(metric_label=factor(metric_levels[match(metric,score_cols)],levels=metric_levels),
           eligible=n_valid_Low>=MIN_GROUP & n_valid_High>=MIN_GROUP & is.finite(avg_Low) & is.finite(avg_High),
           delta=ifelse(eligible,avg_High-avg_Low,NA_real_),
           exclusion_reason=ifelse(eligible,"", "Insufficient finite cells per group (minimum 10)"))
  stat <- all %>% group_by(metric,metric_label) %>% summarise(
    n=sum(is.finite(delta)), n_nonzero=sum(is.finite(delta)&delta!=0),
    mean_delta=if(n>0) mean(delta,na.rm=TRUE) else NA_real_,
    median_delta=if(n>0) median(delta,na.rm=TRUE) else NA_real_,
    ci95=if(n>1) qt(0.975,n-1)*sd(delta,na.rm=TRUE)/sqrt(n) else NA_real_,
    p_value=exact_signed_rank(delta), .groups="drop") %>%
    mutate(p_adj_BH=p.adjust(p_value,method="BH",n=length(metric_levels)))
  write.csv(all,file.path(ROOT,"04_tables",paste0(tag,"_patient_deltas.csv")),row.names=FALSE)
  write.csv(stat,file.path(ROOT,"04_tables",paste0(tag,"_stats.csv")),row.names=FALSE)
  list(data=all,stat=stat)
}
full_score_cols <- paste0(metric_levels,"_Score")
nonoverlap_cols <- paste0(metric_levels,"_nonoverlap")
primary <- compute_deltas("FUNDC1_group",nonoverlap_cols,"Fig2G_nonoverlap")
write.csv(primary$data,file.path(ROOT,"04_tables","Fig2G_delta_program_scores.csv"),row.names=FALSE)
write.csv(primary$stat,file.path(ROOT,"04_tables","Fig2G_delta_program_stats.csv"),row.names=FALSE)
full <- compute_deltas("FUNDC1_group",full_score_cols,"Sensitivity_full_signatures")
global15 <- compute_deltas("FUNDC1_group_global",nonoverlap_cols,"Sensitivity_global_top15")
fund_gene <- resolve_genes2("FUNDC1",epi)
if(length(fund_gene)!=1L) stop("FUNDC1 not found in tumor epithelial RNA assay")
expr_mat <- if (inherits(epi[["RNA"]], "Assay5")) SeuratObject::LayerData(epi, assay="RNA", layer="data") else GetAssayData(epi, assay="RNA", slot="data")
md_gene <- epi@meta.data
md_gene$fundc1_expression <- as.numeric(expr_mat[fund_gene,rownames(md_gene)])
cor_data <- bind_rows(lapply(seq_along(nonoverlap_cols),function(i) {
  bind_rows(lapply(unname(patient_map),function(pid) {
    d <- md_gene[md_gene$patient_id==pid,,drop=FALSE]
    x <- d$fundc1_expression; y <- d[[nonoverlap_cols[i]]]
    ok <- is.finite(x)&is.finite(y); detected <- sum(x[ok]>0)
    valid <- sum(ok)>=30L && detected>=10L && length(unique(x[ok]))>1L && length(unique(y[ok]))>1L
    data.frame(patient_id=pid,metric_label=factor(metric_levels[i],levels=metric_levels),n_cells=sum(ok),n_detected=detected,
               detection_fraction=if(sum(ok)>0) detected/sum(ok) else NA_real_,
               rho=if(valid) cor(x[ok],y[ok],method="spearman") else NA_real_)
  }))
}))
cor_stat <- cor_data %>% group_by(metric_label) %>% summarise(
  n=sum(is.finite(rho)), mean_rho=if(n>0) mean(rho,na.rm=TRUE) else NA_real_,
  median_rho=if(n>0) median(rho,na.rm=TRUE) else NA_real_,
  ci95=if(n>1) qt(0.975,n-1)*sd(rho,na.rm=TRUE)/sqrt(n) else NA_real_,
  p_value=exact_signed_rank(rho),.groups="drop") %>% mutate(p_adj_BH=p.adjust(p_value,method="BH",n=length(metric_levels)))
write.csv(cor_data,file.path(ROOT,"04_tables","Sensitivity_FUNDC1_single_gene_patient_rho.csv"),row.names=FALSE)
write.csv(cor_stat,file.path(ROOT,"04_tables","Sensitivity_FUNDC1_single_gene_stats.csv"),row.names=FALSE)
write.csv(seu@meta.data %>% rownames_to_column("cell"),
          file.path(ROOT, "04_tables", "Fig2_global_metadata_with_program_scores.csv"), row.names = FALSE)
write.csv(epi@meta.data %>% rownames_to_column("cell"),
          file.path(ROOT, "04_tables", "Fig2_epithelial_metadata_with_scores.csv"), row.names = FALSE)
write.csv(data.frame(stage=c("Input object (all specimens)","Tumor before QC","Tumor after QC","Tumor-derived epithelial cells"),n_cells=c(n_input,sum(pre_qc),ncol(seu),ncol(epi))),file.path(ROOT,"04_tables","Fig2_analysis_cell_counts.csv"),row.names=FALSE)
stopifnot(all(as.character(seu$orig.ident) %in% tumor_ids),
          all(as.character(epi$orig.ident) %in% tumor_ids),
          all(as.character(epi$celltype_coarse) == "Epithelial"))
message("Tumor analysis complete.")
message("Output root: ", ROOT)
writeLines(capture.output(sessionInfo()),file.path(ROOT,'05_logs','sessionInfo.txt'))
