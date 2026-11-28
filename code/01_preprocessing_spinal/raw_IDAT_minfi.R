# Raw-IDAT robustness analysis. R 4.3.2 / Bioconductor 3.18.
# Run only one heavy instance at a time. No source data are modified.
args <- commandArgs(trailingOnly=TRUE)
series <- if(length(args)) args[[1]] else 'GSE212449'
stopifnot(series %in% c('GSE212449','GSE189521'))
tasklib <- normalizePath('data/revision_20261117/Rlib',winslash='/',mustWork=TRUE)
.libPaths(c(tasklib,.libPaths()))
suppressPackageStartupMessages(library(minfi))
suppressPackageStartupMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
options(mc.cores=1)
D <- 'data/revision_20261117/methylation'
O <- 'results/revision_20261117/methylation'
dir.create(O,recursive=TRUE,showWarnings=FALSE)
meta <- read.csv(file.path(D,paste0(series,'_metadata.csv')),stringsAsFactors=FALSE)
idatdir <- file.path(D,paste0(series,'_IDAT'))
files <- list.files(idatdir,pattern='_Grn[.]idat([.]gz)?$',full.names=TRUE)
stopifnot(length(files)==nrow(meta))
filegsm <- sub('^(GSM[0-9]+)_.*$','\\1',basename(files))
stopifnot(!anyDuplicated(filegsm),setequal(filegsm,meta$GSM))
meta$Basename <- sub('_Grn[.]idat([.]gz)?$','',files[match(meta$GSM,filegsm)])
targetann <- read.csv(file.path(O,'target_probe_annotation_context.csv'),stringsAsFactors=FALSE)
targets <- unique(targetann$Probe_ID)
ann450 <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))
annotationCols <- intersect(c('chr','pos','Type','Probe_rs','Probe_maf','CpG_rs','CpG_maf','SBE_rs','SBE_maf','Relation_to_Island'),names(ann450))
annout <- cbind(Probe_ID=rownames(ann450),ann450[,annotationCols,drop=FALSE])
write.csv(annout,file.path(O,'minfi_450K_hg19_SNP_annotation.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(O,paste0(series,'_minfi_sessionInfo.txt')))
writeLines(c('Method: minfi detectionP(type="m+u") on unnormalized raw RGChannelSet.',
 'Normalization: preprocessNoob(offset=15,dyeCorr=TRUE,dyeMethod="single"); no across-sample quantile normalization.',
 'Sample fail: mean detectionP >0.01 OR >5% probes with detectionP>0.01/nonfinite.',
 'Probe QC recorded at >=95% and 100% samples passing detectionP<=0.01 and minimum bead count>=3.',
 'Bead count: min(AddressA,AddressB) for Type I; AddressA for Type II; raw extended NBeads.',
 'Static filtering and common-probe intersection are applied in downstream Python using 450K annotation.',
 'Noob is an independent robustness pipeline, not an attempted exact recreation of deposited ChAMP/BMIQ processing.'),file.path(O,paste0(series,'_minfi_methods.txt')))

for (plat in unique(meta$Array_Platform)) {
 tag <- paste0(series,'_',plat)
 done <- file.path(O,paste0(tag,'_complete_QCv2.txt'))
 if(file.exists(done)){cat('SKIP completed ',tag,'\n');next}
 m <- meta[meta$Array_Platform==plat,,drop=FALSE]
 cat(format(Sys.time()),'READ',tag,nrow(m),'samples\n');flush.console()
 # minfi explicitly supports force=TRUE for revisions of the same platform
 # having different raw bead-address counts; shared addresses are retained.
 rg <- read.metharray(m$Basename,extended=TRUE,verbose=TRUE,force=TRUE)
 colnames(rg) <- m$GSM
 cat('RAW dimensions',dim(rg),'annotation',annotation(rg),'\n');flush.console()
 dp <- detectionP(rg,type='m+u')
 # NBeads are stored by bead address; map both Infinium-I addresses.
 nb <- getNBeads(rg)
 pI <- getProbeInfo(rg,type='I');pII <- getProbeInfo(rg,type='II')
 # getProbeInfo stores CpG IDs in Name, not row names. This explicit mapping
 # prevents an empty intersection and is validated before any filtering.
 rownames(pI) <- as.character(pI$Name);rownames(pII) <- as.character(pII$Name)
 cat('NBeads',dim(nb),'I',dim(pI),'II',dim(pII),'\n');flush.console()
 bead <- matrix(NA_real_,nrow=nrow(dp),ncol=ncol(dp),dimnames=dimnames(dp))
 idsI <- intersect(rownames(pI),rownames(dp));idsII <- intersect(rownames(pII),rownames(dp))
 a <- nb[as.character(pI[idsI,'AddressA']),,drop=FALSE]
 b <- nb[as.character(pI[idsI,'AddressB']),,drop=FALSE]
 bead[idsI,] <- pmin(a,b)
 bead[idsII,] <- nb[as.character(pII[idsII,'AddressA']),,drop=FALSE]
 stopifnot(length(idsI)+length(idsII)==nrow(dp),mean(is.finite(bead))>.99)
 raw <- preprocessRaw(rg)
 qc <- as.data.frame(getQC(raw))
 sampleqc <- data.frame(GSM=m$GSM,Sample_Title=m$Sample_Title,Array_Platform=plat,
  n_probes=nrow(dp),mean_detectionP=colMeans(dp),median_detectionP=apply(dp,2,median),
  fraction_detP_gt_0.01=colMeans(!is.finite(dp)|dp>0.01),
  fraction_beads_lt3=colMeans(!is.finite(bead)|bead<3),
  median_log2_M=if('mMed'%in%names(qc)) qc$mMed else apply(log2(getMeth(raw)),2,median),
  median_log2_U=if('uMed'%in%names(qc)) qc$uMed else apply(log2(getUnmeth(raw)),2,median))
 sampleqc$sample_fail <- sampleqc$mean_detectionP>0.01 | sampleqc$fraction_detP_gt_0.01>0.05
 write.csv(sampleqc,file.path(O,paste0(tag,'_sample_QC.csv')),row.names=FALSE)
 keepSamples <- !sampleqc$sample_fail
 stopifnot(any(keepSamples))
 pp <- data.frame(Probe_ID=rownames(dp),Array_Platform=plat,
  fraction_detP_pass=rowMeans(is.finite(dp[,keepSamples,drop=FALSE])&dp[,keepSamples,drop=FALSE]<=0.01),
  fraction_beads_pass=rowMeans(is.finite(bead[,keepSamples,drop=FALSE])&bead[,keepSamples,drop=FALSE]>=3))
 pp$pass95 <- pp$fraction_detP_pass>=.95 & pp$fraction_beads_pass>=.95
 pp$passAll <- pp$fraction_detP_pass==1 & pp$fraction_beads_pass==1
 write.csv(pp,gzfile(file.path(O,paste0(tag,'_all_probe_QC.csv.gz'))),row.names=FALSE)
 tt <- intersect(targets,rownames(dp))
 write.csv(cbind(Probe_ID=tt,dp[tt,,drop=FALSE]),gzfile(file.path(O,paste0(tag,'_target_detectionP.csv.gz'))),row.names=FALSE)
 write.csv(cbind(Probe_ID=tt,bead[tt,,drop=FALSE]),gzfile(file.path(O,paste0(tag,'_target_beads.csv.gz'))),row.names=FALSE)
 rb <- getBeta(raw)
 write.csv(cbind(Probe_ID=tt,rb[tt,,drop=FALSE]),gzfile(file.path(O,paste0(tag,'_target_raw_beta.csv.gz'))),row.names=FALSE)
 rm(raw,rb,dp,bead,nb,a,b);gc()
 cat(format(Sys.time()),'NOOB',tag,'\n');flush.console()
 noobfile <- file.path(O,paste0(tag,'_target_noob_beta.csv.gz'))
 if(!file.exists(noobfile)){
  noob <- preprocessNoob(rg,offset=15,dyeCorr=TRUE,dyeMethod='single',verbose=TRUE)
  bb <- getBeta(noob)
  write.csv(cbind(Probe_ID=tt,bb[tt,,drop=FALSE]),gzfile(noobfile),row.names=FALSE)
  rm(noob,bb)
 } else cat('Reusing existing Noob normalization; QC bead mapping updated independently\n')
 # All-probe beta values remain reproducible from raw inputs; compact target
 # matrices and all-probe QC tables are retained to avoid multi-GB duplication.
 writeLines(paste(format(Sys.time()),'COMPLETE samples',nrow(m),'target probes',length(tt)),done)
 rm(rg,pp,qc,sampleqc);gc()
 cat(format(Sys.time()),'DONE',tag,'\n');flush.console()
}
