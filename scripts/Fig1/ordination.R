library(vegan)
library(permute)
set.seed(20261101)
out <- file.path(Sys.getenv('MAM_RESULTS_DIR'),'Fig1','ordination')
dir.create(out, showWarnings=FALSE, recursive=TRUE)
{
 d=Sys.getenv('MAM_INPUT_DIR')
 meta=read.delim(file.path(d,'primary_metadata.tsv'))
 stopifnot(nrow(meta)==685L,!anyDuplicated(meta$unified_code),all(is.finite(meta$log10_reads)))
 res=NULL
 for(n in (c('all','noCA'))){
  dm=as.matrix(read.delim(file.path(d,paste0('primary_',n,'_distance.tsv')),row.names=1,check.names=F))
  stopifnot(all(rownames(dm)==meta$sample_id))
  pc=wcmdscale(as.dist(dm),k=3)
  write.table(cbind(meta,pc),file.path(out,paste0('pc_',n,'.tsv')),sep='\t',quote=F,row.names=F)
  model=rda(pc~splines::ns(age,df=3)+city+log10_reads,data=meta)
  tab=anova(model,by='margin',permutations=how(nperm=9999,blocks=factor(meta$city)))
  tab[2,]=anova(model,by='margin',permutations=how(nperm=9999))[2,]
  res=rbind(res,data.frame(fit=n,term=c('Age','City','Read depth'),pct=100*tab$Variance[1:3]/model$tot.chi,p=tab[1:3,'Pr(>F)']))
 }
 res$q=p.adjust(res$p,'BH');print(res);write.table(res,file.path(out,'variation.tsv'),sep='\t',quote=F,row.names=F)
}
