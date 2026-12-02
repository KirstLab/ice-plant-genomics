suppressPackageStartupMessages({library(edgeR);library(WGCNA)})
allowWGCNAThreads(nThreads=4)
out<-'results/networks'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_mat<-function(f)as.matrix(read.delim(f,row.names=1,check.names=FALSE)[,-1])
cts<-read_mat('data/iceplant/gene_counts.tsv.gz')
len<-read_mat('data/iceplant/gene_lengths.tsv.gz')
meta<-read.delim('data/iceplant/sample_table.tsv')
meta<-meta[meta$in_primary_run,]
meta$condition<-factor(meta$condition,levels=c('C','S'))
meta$time<-factor(meta$ZT,levels=seq(0,20,4))
meta$cell<-interaction(meta$condition,meta$time,drop=TRUE)
cts<-cts[,meta$sample]
len<-len[,meta$sample]
keep<-filterByExpr(DGEList(cts),group=meta$cell)
cts<-cts[keep,]
len<-len[keep,]
lf<-len/exp(rowMeans(log(len)))
lc<-cts/lf
el<-calcNormFactors(lc)*colSums(lc)
y<-scaleOffset(DGEList(cts),log(sweep(lf,2,el,'*')))
datExpr<-t(cpm(y,log=TRUE,prior.count=2))
centered<-datExpr
for(cond in levels(meta$condition)){
  i<-meta$condition==cond
  centered[i,]<-sweep(datExpr[i,,drop=FALSE],2,colMeans(datExpr[i,,drop=FALSE]),'-')
}
saveRDS(list(datExpr=datExpr,centered=centered,meta=meta),file.path(out,'prepared.rds'))
write.table(data.frame(gene_id=colnames(datExpr),t(datExpr),check.names=FALSE),file.path(out,'normalized_logCPM.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
powers<-c(1:10,12,14,16,18,20,24)
for(nm in c('combined','condition_centered')){
  dat<-if(nm=='combined')datExpr else centered
  sft<-pickSoftThreshold(dat,powerVector=powers,networkType='signed',corFnc='bicor',corOptions=list(use='p',maxPOutliers=0.05,pearsonFallback='individual'),blockSize=1000,verbose=0)
  write.table(sft$fitIndices,file.path(out,paste0(nm,'_power_diagnostics.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
}
