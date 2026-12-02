suppressPackageStartupMessages({library(GO.db);library(AnnotationDbi);library(data.table)})
out<-'results/networks'
tested<-colnames(readRDS(file.path(out,'prepared.rds'))$datExpr)
w<-read.delim('data/iceplant/gene2go.tsv.gz',header=FALSE,col.names=c('gene_id','go'))
w<-w[w$gene_id %in% tested,]
s<-strsplit(w$go,',')
g<-unique(data.table(gene_id=rep(w$gene_id,lengths(s)),go_id=unlist(s)))
known<-keys(GOTERM)
syn<-intersect(setdiff(unique(g$go_id),known),keys(GOSYNONYM))
synmap<-setNames(vapply(syn,function(x)GOID(GOSYNONYM[[x]]),''),syn)
g[go_id %in% syn,go_id:=unname(synmap[go_id])]
g<-unique(g[go_id %in% known])
onts<-Ontology(unique(g$go_id))
g[,ontology:=unname(onts[go_id])]
parents<-list(BP=as.list(GOBPPARENTS),MF=as.list(GOMFPARENTS),CC=as.list(GOCCPARENTS))
all<-list()
for(o in names(parents)){
  p<-parents[[o]]
  cache<-new.env(parent=emptyenv())
  ancestors<-function(id){
    if(exists(id,cache,inherits=FALSE))return(get(id,cache))
    par<-p[[id]]
    par<-par[names(par) %in% c('isa','partof','is_a','part_of')]
    par<-par[!is.na(par)]
    ans<-unique(c(id,unlist(lapply(par,ancestors),use.names=FALSE)))
    assign(id,ans,cache)
    ans
  }
  terms<-unique(g[ontology==o]$go_id)
  ac<-setNames(lapply(terms,ancestors),terms)
  ex<-data.table(go_id=rep(names(ac),lengths(ac)),term=unlist(ac,use.names=FALSE))
  x<-unique(merge(g[ontology==o],ex,by='go_id',allow.cartesian=TRUE)[,.(gene_id,go_id=term,ontology)])
  all[[o]]<-x[!go_id %in% c('all','GO:0008150','GO:0003674','GO:0005575')]
}
x<-rbindlist(all)
fwrite(x,file.path(out,'gene_GO_propagated.tsv.gz'),sep='\t')
ids<-unique(x$go_id)
fwrite(data.frame(go_id=ids,term=unname(Term(ids)),ontology=unname(Ontology(ids))),file.path(out,'GO_terms.tsv'),sep='\t')
