options(stringsAsFactors=FALSE)
suppressPackageStartupMessages(library(limma));suppressPackageStartupMessages(library(survival))
o <- file.path(Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/")), "results/manuscript_audit_20261120_v2/bulk")
y <- as.matrix(read.csv(gzfile(file.path(o,'RNA15826_logCPM.csv.gz')),row.names=1,check.names=FALSE));b <- read.csv(file.path(o,'metadata_for_R.csv'))
b$mut_NF2 <- as.logical(b$mut_NF2);b$drop <- as.logical(b$drop);ap<-b[!b$drop & b$site %in% c('Anterior','Posterior'),];ap$is_ant<-as.integer(ap$site=='Anterior');ap$DrvNon<-as.integer(ap$Driver=='NonNF2');ap$DrvUncl<-as.integer(ap$Driver=='Unclassified')
for(cohort in c('NF2mut27','AP83')) {
 d <- if(cohort=='NF2mut27')ap[ap$mut_NF2,] else ap
 formula <- if(cohort=='NF2mut27') ~ is_ant+Grade_High+Loss1p+Age_num+Sex_M+Platform_Illumina else ~ is_ant+Grade_High+Loss1p+Age_num+Sex_M+Platform_Illumina+DrvNon+DrvUncl
 x<-model.matrix(formula,d);fit<-lmFit(y[,d$Sample],x)
 for(trend in c(FALSE,TRUE)) {
  f<-eBayes(fit,robust=TRUE,trend=trend);tt<-topTable(f,coef='is_ant',number=Inf,sort.by='P');tt$Gene<-rownames(tt);tt$rank<-seq_len(nrow(tt));write.csv(tt,file.path(o,paste0('RNA_true_limma_',cohort,'_trend',trend,'.csv')),row.names=FALSE)
  cat(cohort,'trend',trend,'sig',sum(tt$adj.P.Val<.05),'ALX3\n');print(tt[tt$Gene=='ALX3',])
 }
}
writeLines(capture.output(sessionInfo()),file.path(o,'R_limma_sessionInfo.txt'))
