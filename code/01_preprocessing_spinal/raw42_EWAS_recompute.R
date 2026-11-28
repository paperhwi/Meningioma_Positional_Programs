# Bounded-memory independent raw-channel QC/SNP65 and Noob42 full EWAS audit.
setwd(Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/")))
.libPaths(c(normalizePath('data/revision_20261117/Rlib',winslash='/'),.libPaths()))
suppressPackageStartupMessages({library(minfi);library(limma);library(illuminaio);library(IlluminaHumanMethylation450kanno.ilmn12.hg19);library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)})
options(mc.cores=1)
O<-'results/manuscript_audit_20261120_v2/spinal';M<-'results/revision_20261117/methylation';D<-'data/revision_20261117/methylation'
meta<-read.csv(file.path(O,'fresh_GEO65_metadata.csv'),check.names=FALSE)
primary<-read.csv(file.path(O,'fresh_primary42_metadata.csv'),check.names=FALSE)
files<-list.files(file.path(D,'GSE212449_IDAT'),pattern='_Grn[.]idat([.]gz)?$',full.names=TRUE)
fgsm<-sub('^(GSM[0-9]+)_.*$','\\1',basename(files));stopifnot(setequal(fgsm,meta$GSM))
meta$Basename<-sub('_Grn[.]idat([.]gz)?$','',files[match(meta$GSM,fgsm)])
a450<-as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19));aepic<-as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
write.csv(cbind(Probe_ID=rownames(a450),a450[,c('chr','pos','UCSC_RefGene_Name','UCSC_RefGene_Group','Relation_to_Island','CpG_maf','SBE_maf')]),gzfile(file.path(O,'fresh_installed_full450K_annotation.csv.gz')),row.names=FALSE)
cross<-unique(c(read.csv(file.path(D,'Chen2013_crossreactive450K.csv'))[[1]],read.csv(file.path(D,'Pidsley2016_crossreactiveEPIC.csv'))[[1]]))
clean<-function(a){p<-rownames(a);p[grepl('^cg',p)&!a$chr%in%c('chrX','chrY')&(is.na(a$CpG_maf)|a$CpG_maf<.05)&(is.na(a$SBE_maf)|a$SBE_maf<.05)&!p%in%cross]}
q450<-read.csv(gzfile(file.path(M,'GSE212449_HM450K_all_probe_QC.csv.gz')));qepic<-read.csv(gzfile(file.path(M,'GSE212449_EPIC_all_probe_QC.csv.gz')))
wanted<-Reduce(intersect,list(clean(a450),clean(aepic),q450$Probe_ID[q450$pass95],qepic$Probe_ID[qepic$pass95]));stopifnot(length(wanted)==391574)
B<-matrix(NA_real_,length(wanted),nrow(primary),dimnames=list(wanted,primary$GSM));SNP<-list();QC<-list();ADDR<-list();QCHECK<-list()
for(plat in c('HM450K','EPIC')){
 mm<-meta[meta$Array_Platform==plat,,drop=FALSE]
 cat(format(Sys.time()),'ADDRESS INVENTORY',plat,nrow(mm),'arrays\n');flush.console()
 common<-NULL
 for(i in seq_len(nrow(mm))){
  fp<-paste0(mm$Basename[i],'_Grn.idat.gz');if(!file.exists(fp))fp<-sub('[.]gz$','',fp)
  z<-readIDAT(fp);ad<-rownames(z$Quants);ADDR[[length(ADDR)+1L]]<-data.frame(GSM=mm$GSM[i],platform=plat,n_addresses=length(ad));common<-if(is.null(common))ad else intersect(common,ad);rm(z);gc(FALSE)
 }
 cat(format(Sys.time()),'COMMON ADDRESSES',plat,length(common),'\n');flush.console()
 if(plat=='EPIC')stopifnot(length(common)==1051539)
 det_count<-bead_count<-NULL;n_pass<-0L;snps<-list()
 chunks<-split(seq_len(nrow(mm)),ceiling(seq_len(nrow(mm))/5))
 for(ii in seq_along(chunks)){
  rows<-chunks[[ii]];m<-mm[rows,,drop=FALSE]
  cat(format(Sys.time()),'RAW/QC + Noob SELECTED',plat,'chunk',ii,'/',length(chunks),'n',nrow(m),'\n');flush.console()
  rg<-read.metharray(m$Basename,extended=TRUE,force=TRUE,verbose=FALSE);colnames(rg)<-m$GSM
  # Exactly the complete-platform address universe, independent of the five-array chunk.
  rg<-rg[match(common,rownames(rg)),,drop=FALSE];stopifnot(identical(rownames(rg),common))
  snps[[ii]]<-getSnpBeta(rg)
  dp<-detectionP(rg,type='m+u');nb<-getNBeads(rg);pI<-getProbeInfo(rg,type='I');pII<-getProbeInfo(rg,type='II');rownames(pI)<-as.character(pI$Name);rownames(pII)<-as.character(pII$Name)
  bead<-matrix(NA_real_,nrow(dp),ncol(dp),dimnames=dimnames(dp));iI<-intersect(rownames(pI),rownames(dp));iII<-intersect(rownames(pII),rownames(dp));bead[iI,]<-pmin(nb[as.character(pI[iI,'AddressA']),,drop=FALSE],nb[as.character(pI[iI,'AddressB']),,drop=FALSE]);bead[iII,]<-nb[as.character(pII[iII,'AddressA']),,drop=FALSE]
  stopifnot(length(iI)+length(iII)==nrow(dp),mean(is.finite(bead))>.99)
  qq<-data.frame(GSM=m$GSM,Sample_Title=m$Sample_Title,Array_Platform=plat,n_probes=nrow(dp),mean_detectionP=colMeans(dp),fraction_detP_gt_0.01=colMeans(!is.finite(dp)|dp>.01),fraction_beads_lt3=colMeans(!is.finite(bead)|bead<3))
  qq$sample_fail<-qq$mean_detectionP>.01|qq$fraction_detP_gt_0.01>.05;QC[[length(QC)+1L]]<-qq;pass<-!qq$sample_fail
  if(is.null(det_count)){det_count<-setNames(rep(0L,nrow(dp)),rownames(dp));bead_count<-det_count}
  stopifnot(identical(names(det_count),rownames(dp)))
  det_count<-det_count+rowSums(is.finite(dp[,pass,drop=FALSE])&dp[,pass,drop=FALSE]<=.01);bead_count<-bead_count+rowSums(is.finite(bead[,pass,drop=FALSE])&bead[,pass,drop=FALSE]>=3);n_pass<-n_pass+sum(pass)
  rm(dp,bead,nb,pI,pII);gc(FALSE)
  pick<-which(m$GSM%in%primary$GSM);if(length(pick)){
   noob<-preprocessNoob(rg[,pick,drop=FALSE],offset=15,dyeCorr=TRUE,dyeMethod='single',verbose=FALSE);bb<-getBeta(noob)
   stopifnot(all(wanted%in%rownames(bb)));B[,colnames(bb)]<-bb[wanted,,drop=FALSE];rm(noob,bb);gc(FALSE)
  }
  rm(rg);gc(FALSE)
 }
 SNP[[plat]]<-do.call(cbind,snps)
 freshq<-data.frame(Probe_ID=names(det_count),fraction_detP_pass=det_count/n_pass,fraction_beads_pass=bead_count/n_pass)
 freshq$pass95<-freshq$fraction_detP_pass>=.95&freshq$fraction_beads_pass>=.95;freshq$passAll<-freshq$fraction_detP_pass==1&freshq$fraction_beads_pass==1
 oldq<-if(plat=='HM450K')q450 else qepic;j<-match(freshq$Probe_ID,oldq$Probe_ID)
 QCHECK[[plat]]<-data.frame(platform=plat,n_pass=n_pass,n_probes=nrow(freshq),max_det_fraction_error=max(abs(freshq$fraction_detP_pass-oldq$fraction_detP_pass[j])),max_bead_fraction_error=max(abs(freshq$fraction_beads_pass-oldq$fraction_beads_pass[j])),pass95_disagreements=sum(freshq$pass95!=oldq$pass95[j]),passAll_disagreements=sum(freshq$passAll!=oldq$passAll[j]))
 write.csv(freshq,gzfile(file.path(O,paste0('fresh_',plat,'_all_probe_QC.csv.gz'))),row.names=FALSE)
 cat(format(Sys.time()),'PLATFORM DONE',plat,'pass',n_pass,'\n');flush.console()
}
stopifnot(all(is.finite(B)))
saveRDS(B,file.path(O,'fresh_spinal42_391574_Noob_beta.rds'),compress='gzip')
write.csv(do.call(rbind,QC),file.path(O,'fresh_all65_sample_QC.csv'),row.names=FALSE);write.csv(do.call(rbind,ADDR),file.path(O,'fresh_all65_raw_address_counts.csv'),row.names=FALSE);write.csv(do.call(rbind,QCHECK),file.path(O,'fresh_QC_vs_cached_all_probe_checks.csv'),row.names=FALSE)
ss<-intersect(rownames(SNP[[1]]),rownames(SNP[[2]]));snp<-cbind(SNP[[1]][ss,,drop=FALSE],SNP[[2]][ss,,drop=FALSE]);write.csv(cbind(SNP_ID=rownames(snp),snp),file.path(O,'fresh_all65_SNP_betas.csv'),row.names=FALSE)
cat(format(Sys.time()),'FULL CACHE SAVED; LIMMA + HC3 EWAS\n');flush.console()
X<-model.matrix(~vertebra+Grade_High+Plat_EPIC+age+Sex_M,data=primary);stopifnot(ncol(X)==6,qr(X)$rank==6)
MM<-log2(pmin(pmax(B,1e-4),1-1e-4)/(1-pmin(pmax(B,1e-4),1-1e-4)))
fit<-eBayes(lmFit(MM,X),robust=TRUE);tt<-topTable(fit,coef='vertebra',number=Inf,sort.by='P');tt$Probe_ID<-rownames(tt);tt$GW_Rank<-seq_len(nrow(tt))
pin<-solve(crossprod(X))%*%t(X);coefB<-B%*%t(pin);tt$Beta_Slope_Per_Vertebra<-coefB[tt$Probe_ID,'vertebra']
coefM<-MM%*%t(pin);E<-MM-coefM%*%t(X);h<-rowSums(X*t(pin));se3<-sqrt(rowSums(sweep(E,2,pin['vertebra',]/(1-h),'*')^2));p3<-2*pt(-abs(coefM[,'vertebra']/se3),df=nrow(primary)-ncol(X));q3<-p.adjust(p3,'BH');tt$HC3_t_p<-p3[tt$Probe_ID];tt$HC3_BH<-q3[tt$Probe_ID]
tt<-cbind(tt,a450[tt$Probe_ID,c('chr','pos','UCSC_RefGene_Name','UCSC_RefGene_Group','Relation_to_Island')]);write.csv(tt,gzfile(file.path(O,'fresh_full391574_EWAS_results.csv.gz')),row.names=FALSE)
is_hox<-grepl('(^|;)HOX[ABCD][0-9]+(;|$)',tt$UCSC_RefGene_Name);sig<-tt$adj.P.Val<.05;cont<-matrix(c(sum(sig&is_hox),sum(sig&!is_hox),sum(!sig&is_hox),sum(!sig&!is_hox)),nrow=2);ft<-fisher.test(cont)
write.csv(data.frame(n_probes=nrow(tt),n_sig=sum(sig),n_HOX=sum(is_hox),n_sig_HOX=sum(sig&is_hox),top20_HOX=sum(is_hox[1:20]),top100_HOX=sum(is_hox[1:100]),Fisher_conditional_OR=unname(ft$estimate),Fisher_p=ft$p.value,n_HC3_sig=sum(tt$HC3_BH<.05),n_HC3_sig_HOX=sum(tt$HC3_BH<.05&is_hox)),file.path(O,'fresh_EWAS_enrichment_summary.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(O,'fresh_raw_R_sessionInfo.txt'))
cat(format(Sys.time()),'COMPLETE',nrow(tt),'EWAS probes; significant',sum(sig),'HOX',sum(sig&is_hox),'/',sum(is_hox),'OR',ft$estimate,'P',ft$p.value,'\n');flush.console()
