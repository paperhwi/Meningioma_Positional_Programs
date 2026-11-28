# Complementary independent count-aware rerun.  All outputs are new 20261118.
suppressPackageStartupMessages({library(edgeR);library(limma);library(jsonlite)})
root <- getwd()
out <- file.path(root,'results/reaudit_20261118/external_rescue')
old <- file.path(root,'results/revision_20261117/rescue')
meta <- read.csv(file.path(out,'GSE224347_rebuilt_metadata.csv'),check.names=FALSE)
meta$condition <- factor(meta$condition,levels=c('deficient','rescue'))
meta$prefix <- factor(meta$prefix)
mapping <- read.csv(file.path(out,'GSE224347_independent_gene_mapping.csv'))
gs <- fromJSON(file.path(root,'scripts/objections/genesets.json'))
primary <- fromJSON(file.path(old,'rescue_analysis_plan_locked.json'))$primary_programs
sets <- gs[intersect(names(gs),primary)]
sets$ALX3 <- 'ALX3';sets$TFAP2A <- 'TFAP2A'
stopifnot(length(sets)==9)
nf <- list(); checks <- list(); genes <- list(); fries <- list()
for (scheme in c('primary99','human_fraction95','stricter_min200')) {
  C <- as.matrix(read.csv(gzfile(file.path(old,paste0('human_pseudobulk_counts_',scheme,'.csv.gz'))),row.names=1,check.names=FALSE))
  C <- C[,meta$GSM]
  design <- model.matrix(~condition,meta)
  y <- DGEList(C)
  retain <- filterByExpr(y,design=design)
  y <- calcNormFactors(y[retain,,keep.lib.sizes=FALSE],method='TMM')
  nf[[scheme]] <- data.frame(scheme=scheme,GSM=meta$GSM,norm.factors=y$samples$norm.factors,raw_human_UMIs=colSums(C),filtered_UMIs=y$samples$lib.size)
  if (scheme!='primary99') next
  for (kind in c('condition_only','prefix_adjusted')) {
    X <- if(kind=='condition_only') model.matrix(~condition,meta) else model.matrix(~prefix+condition,meta)
    y0 <- DGEList(C)
    keep <- filterByExpr(y0,design=X)
    y0 <- calcNormFactors(y0[keep,,keep.lib.sizes=FALSE])
    y0 <- estimateDisp(y0,X,robust=TRUE)
    fit <- glmQLFit(y0,X,robust=TRUE)
    coef <- which(colnames(X)=='conditionrescue')
    result <- topTags(glmQLFTest(fit,coef=coef),n=Inf,sort.by='none')$table
    result$gene_id <- rownames(result)
    result$model <- kind
    genes[[kind]] <- result
    checks[[kind]] <- data.frame(model=kind,n_features_input=nrow(C),n_features_tested=nrow(result),n_genome_FDR05=sum(result$FDR<.05),residual_design_df=nrow(X)-ncol(X))
    v <- voom(y0,X,plot=FALSE)
    index <- lapply(sets,function(s)which(rownames(v$E)%in%mapping$gene_id[mapping$requested_symbol%in%s]))
    fr <- fry(v,index=index[lengths(index)>0],design=X,contrast=coef,sort='none')
    fr$program <- rownames(fr);fr$model <- kind
    fr$FDR_BH9_directional <- p.adjust(fr$PValue,'BH',n=9)
    fr$FDR_BH9_mixed <- p.adjust(fr$PValue.Mixed,'BH',n=9)
    fries[[kind]] <- fr
    cat('RERUN',kind,'tested',nrow(result),'genomeFDR05',sum(result$FDR<.05),'\n')
  }
}
write.csv(do.call(rbind,nf),file.path(out,'GSE224347_recomputed_TMM_factors.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,'GSE224347_recomputed_edgeR_model_QC.csv'),row.names=FALSE)
write.csv(do.call(rbind,fries),file.path(out,'GSE224347_recomputed_fry_BH9.csv'),row.names=FALSE)
G <- do.call(rbind,genes)
write.csv(G,gzfile(file.path(out,'GSE224347_recomputed_edgeR_primary99_gene_tests.csv.gz')),row.names=FALSE)
write.csv(G[G$gene_id==mapping$gene_id[mapping$requested_symbol=='NF2'],],file.path(out,'GSE224347_recomputed_NF2_edgeR.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'independent_R_sessionInfo.txt'))
