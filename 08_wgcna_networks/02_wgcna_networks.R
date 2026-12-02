suppressPackageStartupMessages({library(WGCNA);library(limma)})
allowWGCNAThreads(nThreads=4)
out<-'results/networks'
w<-function(x,f)write.table(x,file.path(out,f),sep='\t',quote=FALSE,row.names=FALSE,na='')
d<-readRDS(file.path(out,'prepared.rds'))
ann<-read.delim('data/iceplant/gene_annotation.tsv.gz',quote='')
powers<-c(combined=24,condition_centered=16)
cm<-factor(paste(d$meta$condition,d$meta$ZT,sep='_'),levels=c(paste0('C_',seq(0,20,4)),paste0('S_',seq(0,20,4))))
design<-model.matrix(~0+cm)
colnames(design)<-levels(cm)
con<-matrix(0,12,7,dimnames=list(colnames(design),c('day_average',paste0('SvsC_ZT',seq(0,20,4)))))
con[,1]<-c(rep(-1/6,6),rep(1/6,6))
for(j in 1:6){con[j,j+1]<- -1;con[j+6,j+1]<-1}
inter<-sapply(2:6,function(j){v<-rep(0,12);v[j+6]<-1;v[j]<- -1;v[7]<- -1;v[1]<-1;v})
for(nm in names(powers)){
  dat<-if(nm=='combined')d$datExpr else d$centered
  set.seed(20261009)
  net<-blockwiseModules(dat,checkMissingData=TRUE,maxBlockSize=5000,randomSeed=20261009,power=powers[[nm]],networkType='signed',TOMType='signed',corType='bicor',maxPOutliers=0.05,pearsonFallback='individual',deepSplit=2,minModuleSize=40,mergeCutHeight=0.20,minKMEtoStay=0.3,reassignThreshold=0,numericLabels=FALSE,pamRespectsDendro=TRUE,saveTOMs=FALSE,nThreads=4)
  colors<-net$colors
  MEs<-moduleEigengenes(dat,colors=colors,excludeGrey=TRUE)$eigengenes
  rownames(MEs)<-rownames(dat)
  kme<-as.matrix(signedKME(dat,MEs,corFnc='bicor',corOptions='use = "p", maxPOutliers = 0.05, pearsonFallback = "individual"'))
  kme_own<-kme[cbind(seq_along(colors),match(paste0('kME',colors),colnames(kme)))]
  w(data.frame(gene_id=colnames(dat),symbol=ann$symbol[match(colnames(dat),ann$gene_id)],module=colors,kME=kme_own),paste0(nm,'_gene_membership.tsv'))
  w(data.frame(sample=rownames(MEs),MEs,check.names=FALSE),paste0(nm,'_eigengenes.tsv'))
  fit<-lmFit(t(as.matrix(MEs)),design)
  f<-eBayes(contrasts.fit(fit,con))
  assoc<-do.call(rbind,lapply(1:7,function(j){
    tt<-topTable(f,coef=j,number=Inf,sort.by='none')
    data.frame(module=sub('^ME','',rownames(tt)),contrast=colnames(con)[j],effect=tt$logFC,pvalue=tt$P.Value,FDR=tt$adj.P.Val)
  }))
  fi<-eBayes(contrasts.fit(fit,inter))
  tt<-topTable(fi,coef=1:5,number=Inf,sort.by='none')
  assoc<-rbind(assoc,data.frame(module=sub('^ME','',rownames(tt)),contrast='condition_time_interaction',effect=NA,pvalue=tt$P.Value,FDR=tt$adj.P.Val))
  w(assoc,paste0(nm,'_module_associations.tsv'))
}
