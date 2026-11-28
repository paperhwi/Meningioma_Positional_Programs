# Independent Baylor raw-IDAT reprocessing. Run only after the heavy-R slot is free.
# Single-sample Noob permits batches without changing the source normalization.
setwd(Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/")))
.libPaths(c(normalizePath('data/revision_20261117/Rlib'), .libPaths()))
suppressPackageStartupMessages({library(minfi);library(limma);library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)})
options(mc.cores=1)
out <- 'results/manuscript_audit_20261120_v2/bulk/full_Baylor_EWAS'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
checkpoint <- file.path(out,'checkpoints');dir.create(checkpoint,showWarnings=FALSE)
meta <- read.csv('data/revision_20261117/methylation/GSE189521_metadata.csv')
files <- list.files('data/revision_20261117/methylation/GSE189521_IDAT',pattern='_Grn[.]idat([.]gz)?$',full.names=TRUE)
fg <- sub('^(GSM[0-9]+)_.*$','\\1',basename(files))
stopifnot(nrow(meta)==110,length(files)==110,setequal(fg,meta$GSM),!anyDuplicated(fg))
meta$Basename <- sub('_Grn[.]idat([.]gz)?$','',files[match(meta$GSM,fg)])
ann <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
cross <- unique(c(read.csv('data/revision_20261117/methylation/Chen2013_crossreactive450K.csv')[[1]],read.csv('data/revision_20261117/methylation/Pidsley2016_crossreactiveEPIC.csv')[[1]]))
static <- rownames(ann)[!(ann$chr%in%c('chrX','chrY')) & grepl('^cg',rownames(ann)) & (is.na(ann$CpG_maf)|ann$CpG_maf<.05) & (is.na(ann$SBE_maf)|ann$SBE_maf<.05) & !(rownames(ann)%in%cross)]
paths <- character()
for(start in seq(1,110,by=10)) {
 ix <- start:min(start+9,110);m <- meta[ix,];path <- file.path(checkpoint,sprintf('batch_%03d_%03d.rds',min(ix),max(ix)));paths <- c(paths,path)
 if(file.exists(path)){cat('RESUME',path,'\n');next}
 cat(format(Sys.time()),'RAW',start,'\n');flush.console()
 rg <- read.metharray(m$Basename,extended=TRUE,force=TRUE,verbose=FALSE);colnames(rg)<-m$GSM
 stopifnot(nrow(rg)==1051815L)
 dp <- detectionP(rg,type='m+u');nb<-getNBeads(rg)
 pi<-getProbeInfo(rg,type='I');pii<-getProbeInfo(rg,type='II');rownames(pi)<-as.character(pi$Name);rownames(pii)<-as.character(pii$Name)
 bead <- matrix(NA_real_,nrow(dp),ncol(dp),dimnames=dimnames(dp))
 ii<-intersect(rownames(pi),rownames(dp));jj<-intersect(rownames(pii),rownames(dp))
 bead[ii,]<-pmin(nb[as.character(pi[ii,'AddressA']),,drop=FALSE],nb[as.character(pi[ii,'AddressB']),,drop=FALSE]);bead[jj,]<-nb[as.character(pii[jj,'AddressA']),,drop=FALSE]
 stopifnot(length(ii)+length(jj)==nrow(dp),mean(is.finite(bead))>.99)
 qc <- data.frame(GSM=m$GSM,Sample_Title=m$Sample_Title,mean_detectionP=colMeans(dp),fraction_failed=colMeans(!is.finite(dp)|dp>.01))
 stopifnot(all(is.finite(qc$mean_detectionP)))
 qc$pass <- qc$mean_detectionP<=.01 & qc$fraction_failed<=.05
 det_count<-rowSums(is.finite(dp[,qc$pass,drop=FALSE])&dp[,qc$pass,drop=FALSE]<=.01)
 bead_count<-rowSums(is.finite(bead[,qc$pass,drop=FALSE])&bead[,qc$pass,drop=FALSE]>=3)
 snp <- getSnpBeta(rg);addresses<-rownames(rg)
 rm(dp,nb,pi,pii,bead);gc()
 cat(format(Sys.time()),'NOOB',start,'\n');flush.console()
 noob <- preprocessNoob(rg,offset=15,dyeCorr=TRUE,dyeMethod='single',verbose=FALSE)
 beta <- getBeta(noob,offset=0)
 saveRDS(list(beta=beta,snp=snp,qc=qc,det_count=det_count,bead_count=bead_count,addresses=addresses),path,compress=TRUE)
 rm(rg,noob,beta,snp,qc,det_count,bead_count);gc()
}
# All110 specimens, including donor duplicates and noncranial controls, define QC95.
ref_ids<-ref_addresses<-NULL;det_total<-bead_total<-NULL;n_pass<-0L;qc_all<-snp_all<-imm_all<-list()
immune_genes<-c('PTPRC','CD3D','CD3E','ITGAM','LCP1','CORO1A','CD14','CD68','TYROBP','AIF1')
immune_ids<-rownames(ann)[!(ann$chr%in%c('chrX','chrY')) & grepl('^cg',rownames(ann)) & grepl(paste0('(^|;)(',paste(immune_genes,collapse='|'),')(;|$)'),ann$UCSC_RefGene_Name) & grepl("(TSS200|TSS1500|5'UTR|1stExon)",ann$UCSC_RefGene_Group)]
for(path in paths) {
 z<-readRDS(path)
 if(is.null(ref_ids)){ref_ids<-names(z$det_count);ref_addresses<-z$addresses;det_total<-setNames(integer(length(ref_ids)),ref_ids);bead_total<-det_total}
 stopifnot(identical(ref_ids,names(z$det_count)),identical(ref_addresses,z$addresses))
 det_total<-det_total+z$det_count;bead_total<-bead_total+z$bead_count;n_pass<-n_pass+sum(z$qc$pass);qc_all[[length(qc_all)+1]]<-z$qc;snp_all[[length(snp_all)+1]]<-z$snp
 imm_all[[length(imm_all)+1]]<-z$beta[intersect(immune_ids,rownames(z$beta)),,drop=FALSE];rm(z);gc()
}
qc<-do.call(rbind,qc_all);stopifnot(nrow(qc)==110,n_pass==110)
imm<-do.call(cbind,imm_all);informative<-apply(imm,1,median,na.rm=TRUE)>.50
proxy<-data.frame(GSM=colnames(imm),n_candidate_probes=nrow(imm),n_informative=sum(informative),mean_beta=colMeans(imm[informative,,drop=FALSE]),median_beta=apply(imm[informative,,drop=FALSE],2,median))
old_proxy<-read.csv('results/revision_20261119/idat_genomics/Baylor110_rawIDAT_CNV_and_purity.csv')
proxy<-merge(proxy,old_proxy[,c('GSM','Meth_NonImmune_Purity')],by='GSM');proxy$mean_minus_source<-proxy$mean_beta-proxy$Meth_NonImmune_Purity;proxy$median_minus_source<-proxy$median_beta-proxy$Meth_NonImmune_Purity
write.csv(proxy,file.path(out,'nonimmune_marker_mean_vs_median_raw_check.csv'),row.names=FALSE);rm(imm,imm_all,old_proxy);gc()
q95<-ref_ids[det_total/n_pass>=.95 & bead_total/n_pass>=.95];retain<-intersect(q95,static)
write.csv(qc,file.path(out,'all110_fresh_sample_QC.csv'),row.names=FALSE)
write.csv(data.frame(Probe_ID=ref_ids,denominator=n_pass,det_count=det_total,bead_count=bead_total,pass95=ref_ids%in%q95,pass_static=ref_ids%in%static),gzfile(file.path(out,'full_probe_QC.csv.gz')),row.names=FALSE)
snp<-do.call(cbind,snp_all);write.csv(cbind(SNP_ID=rownames(snp),as.data.frame(snp)),file.path(out,'SNP59_fresh_betas.csv'),row.names=FALSE)
writeLines(c(paste('QC denominator',n_pass),paste('QC95',length(q95)),paste('static',length(static)),paste('retained',length(retain))),file.path(out,'denominators.txt'))
stopifnot(length(retain)==782798L)
B<-matrix(NA_real_,length(retain),110,dimnames=list(retain,meta$GSM))
for(path in paths){z<-readRDS(path);B[,colnames(z$beta)]<-z$beta[retain,,drop=FALSE];rm(z);gc()}
stopifnot(all(is.finite(B)));saveRDS(B,file.path(out,'Baylor110_full782798_Noob_beta.rds'),compress=TRUE)
# Prior target values are consulted only AFTER independent reprocessing.
prior<-read.csv(gzfile('results/revision_20261117/methylation/GSE189521_GPL23976_target_noob_beta.csv.gz'),row.names=1,check.names=FALSE);common<-intersect(rownames(prior),rownames(B))
write.csv(data.frame(n_CpGs=length(common),n_samples=110,max_abs_Beta_error=max(abs(B[common,colnames(prior)]-as.matrix(prior[common,])),na.rm=TRUE)),file.path(out,'prior_target_crosscheck.csv'),row.names=FALSE);rm(prior);gc()
clin<-read.csv('results/manuscript_audit_20261120_v2/bulk/metadata_for_R.csv')
clin$drop<-as.logical(clin$drop);clin$mut_NF2<-as.logical(clin$mut_NF2)
clin<-clin[!clin$drop & clin$site%in%c('Anterior','Posterior'),];clin$is_ant<-as.integer(clin$site=='Anterior');clin$Driver<-factor(clin$Driver)
for(cohort in c('NF2mut27','AllCranial83')) {
 d<-if(cohort=='NF2mut27')clin[clin$mut_NF2,] else clin
 stopifnot(nrow(d)==if(cohort=='NF2mut27')27L else 83L)
 form<-if(cohort=='NF2mut27')~is_ant+Grade_High+Loss1p+Age_num+Sex_M else ~is_ant+Driver+Grade_High+Loss1p+Age_num+Sex_M
 design<-model.matrix(form,d);stopifnot(qr(design)$rank==ncol(design))
 bs<-B[,d$GSM,drop=FALSE];bc<-pmin(pmax(bs,1e-4),1-1e-4);M<-log2(bc/(1-bc));rm(bc);gc()
 cat(format(Sys.time()),'LIMMA',cohort,'df',nrow(d)-ncol(design),'\n');flush.console()
 fit<-eBayes(lmFit(M,design),robust=TRUE);tt<-topTable(fit,coef='is_ant',number=Inf,sort.by='P');tt$Probe_ID<-rownames(tt)
 tt$Delta_Beta_Ant_minus_Post<-rowMeans(bs[tt$Probe_ID,d$is_ant==1,drop=FALSE])-rowMeans(bs[tt$Probe_ID,d$is_ant==0,drop=FALSE]);tt$GW_Rank<-seq_len(nrow(tt))
 tt<-cbind(tt,ann[tt$Probe_ID,c('chr','pos','UCSC_RefGene_Name','UCSC_RefGene_Group','Relation_to_Island'),drop=FALSE])
 write.csv(tt,gzfile(file.path(out,paste0(cohort,'_all782798_CpGs.csv.gz'))),row.names=FALSE)
 alx<-tt[grepl('(^|;)ALX3(;|$)',tt$UCSC_RefGene_Name),];write.csv(alx,file.path(out,paste0(cohort,'_ALX3_CpGs.csv')),row.names=FALSE)
 named<-tt[nzchar(tt$UCSC_RefGene_Name),];named$gene<-sub(';.*$','',named$UCSC_RefGene_Name);groups<-split(seq_len(nrow(named)),named$gene)
 gg<-do.call(rbind,lapply(names(groups),function(g){ix<-groups[[g]];data.frame(Gene=g,Best_CpG_Rank=min(named$GW_Rank[ix]),Best_P=min(named$P.Value[ix]),Best_CpG_BH_FDR=min(named$adj.P.Val[ix]),N_CpG_Total=length(ix),N_CpG_FDR05=sum(named$adj.P.Val[ix]<.05),Median_Delta_Beta=median(named$Delta_Beta_Ant_minus_Post[ix]))}))
 gg<-gg[order(gg$Best_P),];gg$Gene_Rank<-seq_len(nrow(gg));write.csv(gg,gzfile(file.path(out,paste0(cohort,'_all_gene_descriptive_ranks.csv.gz'))),row.names=FALSE)
 write.csv(design,file.path(out,paste0(cohort,'_design.csv')),row.names=TRUE)
 write.csv(data.frame(cohort=cohort,n=nrow(d),anterior=sum(d$is_ant==1),posterior=sum(d$is_ant==0),CpGs=nrow(tt),genes=nrow(gg),significant_CpGs=sum(tt$adj.P.Val<.05),RNAplatform_adjusted=FALSE),file.path(out,paste0(cohort,'_family_summary.csv')),row.names=FALSE)
 rm(bs,M,fit,tt,named,groups,gg,alx);gc()
}
writeLines(c('QC95 is calculated over110 source specimens before donor filtering.','Noob offset15, dyeMethod single; beta offset0.','Full EPIC annotation and CpG/SBE-MAF plus Chen/Pidsley masks match the source design.','EWAS is robust limma on M-values; RNA platform is NOT a covariate in the source EWAS.','Gene rank uses first RefGene and minimum CpG P; Best_CpG_BH_FDR is not a gene-level adjusted P.'),file.path(out,'methods_limits.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'));writeLines(paste(format(Sys.time()),'COMPLETE'),file.path(out,'COMPLETE.txt'))
