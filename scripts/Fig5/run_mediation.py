"""Exploratory bidirectional indirect associations, without outcome-based screening.
All taxa with >=20% prevalence x 13 prespecified phenotypes x both configurations.
Participant-cluster-robust a/b tests; intersection-union p=max(pa,pb) tests a*b=0; global BH and BY.
City-stratified bootstrap CIs are descriptive, not causal-identification evidence.
"""
from common import *
rng=np.random.default_rng(20261103);B=499
ph=read('hbn_phenotype_700.tsv').set_index('sample_id').reindex(ids)
phenos=['sebum_forehead','visia_porphyrins_FractionalArea','visia_pores_FractionalArea','visia_wrinkles_FractionalArea','elasticity_R2_face','ultrasound_intensity_face','vc20_smoothness_hand','visia_texture_FractionalArea','tewl_face','erythema_face','visia_brown_spots_FractionalArea','ph_face','hydration_face']
cand=(S>0).mean(0)>=.2;taxa=sp.index[cand].tolist()
# Identical pseudocount convention to the saved mediation models.
l=np.log(S+1e-5);clr=l-l.mean(1,keepdims=True);T=clr[:,cand]

def cluster_se(influence,code,k):
 ix=pd.factorize(code)[0];g=ix.max()+1;n=len(ix);summed=np.zeros((g,influence.shape[1]));np.add.at(summed,ix,influence)
 return np.sqrt(np.sum(summed**2,axis=0)*g/(g-1)*(n-1)/(n-k))

def regress_multi(Y,Z,code):
 inv=np.linalg.inv(Z.T@Z);coef=inv@Z.T@Y;res=Y-Z@coef;h=np.sum((Z@inv)*Z,axis=1)
 influence=(Z@inv)[:,1,None]*res/(1-h)[:,None];se=cluster_se((Z@inv)[:,1,None]*res,code,Z.shape[1])
 p=2*stats.norm.sf(np.abs(coef[1]/se))
 return coef[1],p,res,h

def fit_all(A,C,Y,code):
 # Y column0=phenotype, remaining columns=taxa. Standardize on complete cases.
 Y=(Y-Y.mean(0))/Y.std(0,ddof=1);A=(A-A.mean())/A.std(ddof=1)
 Z=np.column_stack([np.ones(len(A)),A,C]);a,pa,R,h=regress_multi(Y,Z,code)
 cross=R[:,0]@R[:,1:];vp=np.sum(R[:,0]**2);vt=np.sum(R[:,1:]**2,axis=0)
 benv=cross/vp;bmic=cross/vt
 envres=R[:,1:]-R[:,0,None]*benv;micres=R[:,0,None]-R[:,1:]*bmic
 henv=h+R[:,0]**2/vp;hmic=h[:,None]+R[:,1:]**2/vt
 seenv=cluster_se(R[:,0,None]*envres,code,Z.shape[1]+1)/vp
 semic=cluster_se(R[:,1:]*micres,code,Z.shape[1]+1)/vt
 penv=2*stats.norm.sf(np.abs(benv/seenv));pmic=2*stats.norm.sf(np.abs(bmic/semic))
 return a,pa,benv,bmic,penv,pmic

rows=[]
for scenario,extra in [('all',np.ones(N,bool)),('one_per_code',md.one_per_code.to_numpy())]:
 for phenotype in phenos:
  v=pd.to_numeric(ph[phenotype],errors='coerce').to_numpy();ok=np.isfinite(v)&md.depth_observed.to_numpy()&extra
  A=age[ok];C=np.column_stack([md.log10_reads[ok],pd.get_dummies(city[ok],drop_first=True,dtype=float)]);Y=np.column_stack([v[ok],T[ok]])
  a,pa,be,bm,pe,pm=fit_all(A,C,Y,md.unified_code.to_numpy()[ok]);bounds={}
  if scenario=='all':
   code=md.unified_code.to_numpy()[ok];pools=[np.unique(code[city[ok]==c]) for c in cities];members={s:np.flatnonzero(code==s) for s in code};bootenv=[];bootmic=[]
   for b in range(B):
    draw=np.concatenate([rng.choice(g,len(g),replace=True) for g in pools]);ix=np.concatenate([members[s] for s in draw]);ab,_,eb,mb,_,_=fit_all(A[ix],C[ix],Y[ix],code[ix]);bootenv.append(ab[0]*eb);bootmic.append(ab[1:]*mb)
   bounds['skin_to_taxon']=np.quantile(bootenv,[.025,.975],axis=0);bounds['taxon_to_skin']=np.quantile(bootmic,[.025,.975],axis=0)
  for direction,b,pb,aa,ap in [('skin_to_taxon',be,pe,np.repeat(a[0],len(taxa)),np.repeat(pa[0],len(taxa))),('taxon_to_skin',bm,pm,a[1:],pa[1:])]:
   for j,taxon in enumerate(taxa):
    rows.append(dict(scenario=scenario,phenotype=phenotype,taxon=taxon,direction=direction,n=sum(ok),a=aa[j],b=b[j],indirect=aa[j]*b[j],a_p=ap[j],b_p=pb[j],p_joint=max(ap[j],pb[j]),lo=bounds[direction][0,j] if direction in bounds else np.nan,hi=bounds[direction][1,j] if direction in bounds else np.nan))
  print(scenario,phenotype,'complete',flush=True)
  save(pd.DataFrame(rows),'mediation_unscreened')
r=pd.DataFrame(rows);r['q_global_BH']=r.groupby('scenario').p_joint.transform(bh)
r['q_global_BY']=r.groupby('scenario').p_joint.transform(lambda p:np.minimum(1,bh(p)*np.sum(1/np.arange(1,len(p)+1))))
save(r,'mediation_unscreened')
save(r.groupby(['scenario','direction']).agg(tests=('p_joint','size'),BH_supported=('q_global_BH',lambda p:sum(p<.05)),BY_supported=('q_global_BY',lambda p:sum(p<.05))).reset_index(),'mediation_summary')
print('Mediation sensitivity complete',flush=True)
