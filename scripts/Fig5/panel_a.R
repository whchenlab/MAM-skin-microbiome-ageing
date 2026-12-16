OUT <- file.path(Sys.getenv('MAM_RESULTS_DIR'),'Fig5')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
DATA_DIR <- Sys.getenv('MAM_INPUT_DIR')
PH <- c("age", "shannon", "richness", "ph_face", "hydration_face",
        "sebum_forehead", "visia_porphyrins_FractionalArea",
        "visia_pores_FractionalArea", "smoothness_neck",
        "visia_brown_spots_FractionalArea", "visia_wrinkles_FractionalArea",
        "elasticity_R2_face", "ultrasound_neck",
        "visia_texture_FractionalArea", "tewl_face")
LAB <- c("Age", "Shannon", "Richness", "pH", "Hydration", "Sebum", "Porphyrins", "Pores", "Smoothness", "Brown spots", "Wrinkles", "Elasticity R2", "Ultrasound", "Texture", "TEWL")
names(LAB) <- PH

raw <- read.delim(file.path(DATA_DIR,'hbn_overview.tsv'),check.names=FALSE)
pheno <- read.delim(file.path(DATA_DIR,'hbn_phenotype_700.tsv'),check.names=FALSE)
raw$ph_face <- pheno$ph_face[match(raw$sample_id,pheno$sample_id)]
raw$hydration_face <- pheno$hydration_face[match(raw$sample_id,pheno$sample_id)]
rp <- read.delim(file.path(DATA_DIR,'primary_metadata.tsv'))
D <- raw[match(rp$sample_id,raw$sample_id),]
ok <- complete.cases(D[,PH]); D <- D[ok,]; rp <- rp[ok,]
DM <- as.matrix(read.delim(file.path(DATA_DIR,'primary_all_distance.tsv'),row.names=1,check.names=FALSE))
PC <- cmdscale(as.dist(DM[D$sample_id,D$sample_id]),k=3)
n <- nrow(D); stopifnot(n==684L); NP <- length(PH)
M <- matrix(NA_real_,NP,NP,dimnames=list(PH,PH)); PM <- M
for(i in seq_len(NP)) for(j in seq_len(NP)) if(i<j){
 ct<-cor.test(D[[PH[i]]],D[[PH[j]]],method='spearman',exact=FALSE)
 M[i,j]<-unname(ct$estimate); PM[i,j]<-ct$p.value
}
# Added partial R2 from the 3-dimensional ordination, after city/read depth.
# For skin phenotypes, additionally adjust age. Age links adjust city/depth.
# These associations are not mediation tests and do not establish direction.
set.seed(20261101)
env <- do.call(rbind,lapply(PH,function(ph){
 nuisance <- if(ph=='age') model.matrix(~factor(rp$city)+rp$log10_reads) else
  model.matrix(~factor(rp$city)+rp$log10_reads+splines::ns(rp$age,df=3))
 qz<-qr(nuisance); yr<-qr.resid(qz,scale(D[[ph]])[,1]); Xr<-qr.resid(qz,PC)
 qx<-qr(Xr); dfX<-qx$rank; dfR<-n-qz$rank-dfX
 sse<-sum(qr.resid(qx,yr)^2); ss0<-sum(yr^2); r2<-1-sse/ss0
 Fobs<-(ss0-sse)/dfX/(sse/dfR)
 groups<-split(seq_len(n),rp$city)
 perm<-replicate(999,{
  yp<-yr; for(ii in groups) yp[ii]<-sample(yr[ii])
  yp<-qr.resid(qz,yp); ss<-sum(qr.resid(qx,yp)^2)
  (sum(yp^2)-ss)/dfX/(ss/dfR)
 })
 data.frame(ph=ph,ph_lab=LAB[[ph]],R2=r2,q=(1+sum(perm>=Fobs))/1000)
}))
env$q_BH<-p.adjust(env$q,'BH')
write.table(env,file.path(OUT,'figure5A_robust_aitchison_associations.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(list(M=M,PM=PM,env=env,n=n),file.path(OUT,'figure5A_audit.rds'))
