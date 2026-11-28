suppressPackageStartupMessages({library(SeuratObject);library(Matrix)})
root <- Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/"))
out <- file.path(root,'results/manuscript_audit_20261120_v2/cell_external')
obj <- readRDS(file.path(root,'data/followup_2_3_20261116/Maas2026_seurat_single_cell.rds'))
md <- obj@meta.data
cts <- GetAssayData(obj,assay='RNA',slot='counts')
stopifnot(identical(colnames(cts),rownames(md)))
md$cell_id <- rownames(md)
md$patient_audit <- sub('_tumor[0-9]+$','',md$orig.ident)
md$raw_total_UMI <- as.numeric(Matrix::colSums(cts))
stopifnot(all(md$raw_total_UMI==md$nCount_RNA))
write.csv(md,file.path(out,'Maas_independent_RDS_metadata.csv'),row.names=FALSE)
targets <- c('ALX3','ALX4','HOXA1','HOXA2','HOXA3','HOXA4','HOXB1','HOXB2','HOXB3','HOXB4','HOXC4','HOXD1','HOXD3','HOXD4','SSTR2','PECAM1','TFAP2A')
hox <- setdiff(targets,c('ALX3','ALX4','SSTR2','PECAM1','TFAP2A'))
rows <- list();k <- 1
for (s in unique(md$orig.ident)) {
 for (c in unique(md$merged_annot)) {
  ix <- which(md$orig.ident==s & md$merged_annot==c)
  if (!length(ix)) next
  tot <- sum(md$raw_total_UMI[ix]);gs <- Matrix::rowSums(cts[targets,ix,drop=FALSE])
  hs <- sum(gs[hox]);gs <- c(gs,SET_HOX1_4=hs)
  rows[[k]] <- data.frame(sample=s,patient=sub('_tumor[0-9]+$','',s),celltype=c,n_cells=length(ix),total_umi=tot,MC=paste(unique(md$MC[ix]),collapse=';'),WHO=paste(unique(md$WHO[ix]),collapse=';'),gene=names(gs),umi_sum=as.numeric(gs),cpm=1e6*as.numeric(gs)/tot)
  k <- k+1
 }
}
write.csv(do.call(rbind,rows),file.path(out,'Maas_independent_raw_specimen_pseudobulk.csv'),row.names=FALSE)
write.csv(data.frame(genes=nrow(cts),cells=ncol(cts),patients=length(unique(md$patient_audit)),samples=length(unique(md$orig.ident))),file.path(out,'Maas_independent_RDS_dimensions.csv'),row.names=FALSE)
cat('Done independent RDS extraction\n')
