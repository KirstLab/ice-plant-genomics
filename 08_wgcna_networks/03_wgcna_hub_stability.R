suppressPackageStartupMessages({library(WGCNA);library(edgeR)})
allowWGCNAThreads(nThreads=4)
set.seed(20261010)
B<-100
out<-'results/networks'
d<-readRDS(file.path(out,'prepared.rds'))
view<-function(x,meta,centered){
  if(centered)for(c in unique(meta$condition)){i<-meta$condition==c;x[i,]<-sweep(x[i,,drop=FALSE],2,colMeans(x[i,,drop=FALSE]),'-')}
  x
}
hub_cor<-function(x){
  s<-apply(x,2,sd)
  z<-sweep(sweep(x,2,colMeans(x),'-'),2,ifelse(s>1e-10,s,1),'/')
  z[,s<=1e-10]<-0
  v<-eigen(tcrossprod(z),symmetric=TRUE)$vectors[,1]
  if(sum(v*rowMeans(z))<0)v<- -v
  as.numeric(bicor(x,v,use='p',maxPOutliers=0.05,pearsonFallback='individual'))
}
read_mat<-function(f)as.matrix(read.delim(f,row.names=1,check.names=FALSE)[,-1])
allmeta<-read.delim('data/iceplant/sample_table.tsv')
allmeta<-allmeta[allmeta$in_count_matrix,]
cts<-read_mat('data/iceplant/gene_counts.tsv.gz')[colnames(d$datExpr),allmeta$sample]
len<-read_mat('data/iceplant/gene_lengths.tsv.gz')[colnames(d$datExpr),allmeta$sample]
lf<-len/exp(rowMeans(log(len)))
lc<-cts/lf
el<-calcNormFactors(lc)*colSums(lc)
y<-scaleOffset(DGEList(cts),log(sweep(lf,2,el,'*')))
allExpr<-t(cpm(y,log=TRUE,prior.count=2))
strata<-split(seq_len(nrow(d$meta)),d$meta$cell)
resamples<-replicate(B,unlist(lapply(strata,function(i)sample(i,length(i),replace=TRUE))),simplify=FALSE)
for(nm in c('combined','condition_centered')){
  center<-nm=='condition_centered'
  colors<-read.delim(file.path(out,paste0(nm,'_gene_membership.tsv')))$module
  dat<-view(d$datExpr,d$meta,center)
  res<-list()
  for(mod in setdiff(unique(colors),'grey')){
    idx<-which(colors==mod)
    boot<-vapply(resamples,function(s)hub_cor(view(d$datExpr[s,idx,drop=FALSE],d$meta[s,],center)),numeric(length(idx)))
    loo<-sapply(seq(0,20,4),function(t){s<-which(d$meta$ZT!=t);hub_cor(view(d$datExpr[s,idx,drop=FALSE],d$meta[s,],center))})
    ranks<-apply(boot,2,function(x)rank(-x,ties.method='average',na.last='keep')/length(x))
    res[[mod]]<-data.frame(gene_id=colnames(dat)[idx],module=mod,kME=hub_cor(dat[,idx,drop=FALSE]),
      bootstrap_median=apply(boot,1,median,na.rm=TRUE),bootstrap_q025=apply(boot,1,quantile,0.025,na.rm=TRUE),bootstrap_q975=apply(boot,1,quantile,0.975,na.rm=TRUE),
      bootstrap_fraction_kME_ge_08=rowMeans(boot>=0.8,na.rm=TRUE),bootstrap_fraction_top_decile=rowMeans(ranks<=0.1,na.rm=TRUE),
      leave_one_ZT_out_min_kME=apply(loo,1,min,na.rm=TRUE),kME_with_excluded_library=hub_cor(view(allExpr[,idx,drop=FALSE],allmeta,center)))
  }
  write.table(do.call(rbind,res),file.path(out,paste0(nm,'_hub_stability.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
}
