"""Cross-cohort ecological validation; source data are read-only.
Common age range 22--63, first sample per MAM woman, within-city pairs <=5 y.
Primary estimand: adjusted spline-predicted age 60 minus age 30 contrast.
Fixed-margin Curveball null preserves richness and city-specific prevalence.
Positive-value shuffle null preserves exact incidence and each woman's abundance
multiset, but destroys the allocation of positive abundances to feature identities.
Neither null establishes assembly mechanisms or causal ageing effects.
"""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']: os.environ[v]='1'
import sys,json,time
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import pdist,squareform
from patsy import dmatrix,build_design_matrices
from numba import njit
from statsmodels.stats.multitest import multipletests
INPUT=Path(os.environ['MAM_PAIR_INPUT'])
O=Path(__file__).resolve().parents[2]/'results/analysis_v0.20/Fig3/community'
O.mkdir(parents=True,exist_ok=True)

B=999
rng=np.random.default_rng(20261104)

@njit
def trade(a,steps,seed):
 np.random.seed(seed);n,p=a.shape;pool=np.empty(p,np.int64)
 for it in range(steps):
  i=np.random.randint(n);j=np.random.randint(n-1)
  if j>=i:j+=1
  count=0;ni=0
  for k in range(p):
   if a[i,k]!=a[j,k]:
    pool[count]=k;count+=1
    if a[i,k]:ni+=1
  if ni==0 or ni==count:continue
  for k in range(count-1,0,-1):
   t=np.random.randint(k+1);temp=pool[k];pool[k]=pool[t];pool[t]=temp
  for k in range(count):
   a[i,pool[k]]=k<ni;a[j,pool[k]]=k>=ni
 return a

@njit
def binary_pairs(packed,rich,i,j):
 y=np.empty(len(i))
 for q in range(len(i)):
  inter=0
  for k in range(packed.shape[1]):
   b=np.int64(packed[i[q],k]&packed[j[q],k])
   while b:
    b &= b-1;inter+=1
  y[q]=inter/(rich[i[q]]+rich[j[q]]-inter)
 return y

@njit
def ai_pairs(z,i,j):
 y=np.empty(len(i))
 for q in range(len(i)):
  v=0.
  for k in range(z.shape[1]):v+=(z[i[q],k]-z[j[q],k])**2
  y[q]=np.sqrt(v/z.shape[1])
 return y

@njit
def shuffle_positive(a,seed):
 np.random.seed(seed);b=a.copy()
 for r in range(len(b)):
  ix=np.where(b[r]>0)[0]
  for k in range(len(ix)-1,0,-1):
   t=np.random.randint(k+1);temp=b[r,ix[k]];b[r,ix[k]]=b[r,ix[t]];b[r,ix[t]]=temp
 return b

def clr(a,eps):
 z=np.log(a+eps);return z-z.mean(1,keepdims=True)
def write(df,name):pd.DataFrame(df).to_csv(O/(name+'.tsv'),sep='\t',index=False)

cohorts={}
for co in ['MAM','SUN']:
 z=dict(np.load(INPUT/(co+'.npz'),allow_pickle=True));m=pd.read_table(INPUT/(co+'_metadata.tsv'))
 cohorts[co]=dict(S=z['S'],P=z['P'],age=m.age.to_numpy(),city=m.city.to_numpy(),depth=m.log10_reads.to_numpy() if co=='MAM' else None,unique=np.ones(len(m),bool),ids=m.sample_id.to_numpy())
results=[];draws=[];sens=[];curves=[];diagnostics=[];audit=[];checks=[]
for cohort,d in cohorts.items():
 keep=d['unique']&(d['age']>=22)&(d['age']<=63)
 age=d['age'][keep].astype(float);city=d['city'][keep];n=len(age);cities=np.unique(city)
 i,j=np.triu_indices(n,1);valid=(city[i]==city[j])&(abs(age[i]-age[j])<=5);i=i[valid];j=j[valid]
 meanage=(age[i]+age[j])/2;gap=abs(age[i]-age[j]);citymat=pd.get_dummies(city[i],drop_first=True,dtype=float).to_numpy()
 basis=dmatrix('bs(age, knots=(30,45,60), degree=3, lower_bound=20, upper_bound=70, include_intercept=False)',{'age':meanage})
 extra=[gap[:,None],citymat]
 if d['depth'] is not None:
  dep=d['depth'][keep];extra += [np.column_stack([(dep[i]+dep[j])/2,abs(dep[i]-dep[j])])]
 X=np.column_stack([basis]+extra);grid=np.arange(25,61)
 extra_pred=[np.full((len(grid),1),np.median(gap)),np.full((len(grid),len(cities)-1),1/len(cities))]
 if d['depth'] is not None:extra_pred += [np.tile(np.median(extra[-1],axis=0),(len(grid),1))]
 pred=np.column_stack([build_design_matrices([basis.design_info],{'age':grid})[0]]+extra_pred)
 c=pred[grid==60][0]-pred[grid==30][0];h=c@np.linalg.pinv(X)
 pools=[np.flatnonzero(city==v) for v in cities]
 audit.append(dict(cohort=cohort,n=n,pairs=len(i),cities=len(cities),design_rank=int(np.linalg.matrix_rank(X)),design_columns=X.shape[1],age_min=age.min(),age_max=age.max(),depth_adjusted=d['depth'] is not None))
 write([dict(cohort=cohort,sample_id=id,age=a,city=ct) for id,a,ct in zip(d['ids'][keep],age,city)],cohort+'_included')
 print(cohort,'women',n,'pairs',len(i),flush=True)
 for layer,key in [('Taxonomic','S'),('Functional','P')]:
  raw=d[key][keep];raw=raw[:,raw.sum(0)>0]
  ys=[];keys=[]
  for cutoff in [0,1e-6,1e-5,1e-4,1e-3]:
   a=np.where(raw>=cutoff,raw,0);a=a[:,a.sum(0)>0]
   assert np.all(a.sum(1)>0)
   binary=a>0;rich=binary.sum(1);packed=np.packbits(binary,axis=1)
   y=binary_pairs(packed,rich,i,j);ys.append(y);keys.append(('Jaccard similarity',cutoff,0,a.shape[1]))
   for eps in [1e-6,1e-5,1e-4]:
    # Pseudocount in original fraction units; closing is unnecessary for CLR.
    y=ai_pairs(clr(a,eps),i,j);ys.append(y);keys.append(('Aitchison RMS',cutoff,eps,a.shape[1]))
   if cutoff not in [0,1e-4]:continue
   obsj=float(h@ys[-4]);obsa=float(h@ys[-2]);nullj=[];nulla=[]
   for chain,reps in [(0,500),(1,499)]:
    state=binary.copy()
    for ix in pools:state[ix]=trade(state[ix].copy(),50*len(ix),int(rng.integers(1,2**30)))
    for rep in range(reps):
     for ix in pools:
      state[ix]=trade(state[ix].copy(),10*len(ix),int(rng.integers(1,2**30)))
      assert np.array_equal(state[ix].sum(0),binary[ix].sum(0))
     assert np.array_equal(state.sum(1),rich)
     nj=float(h@binary_pairs(np.packbits(state,axis=1),rich,i,j))
     sh=shuffle_positive(a,int(rng.integers(1,2**30)))
     if rep==0:
      assert np.array_equal(sh>0,binary)
      assert np.allclose(np.sort(sh,axis=1),np.sort(a,axis=1))
     na=float(h@ai_pairs(clr(sh,1e-5),i,j))
     nullj.append(nj);nulla.append(na)
     for metric,value in [('Jaccard similarity',nj),('Aitchison RMS',na)]:draws.append(dict(cohort=cohort,layer=layer,cutoff=cutoff,metric=metric,chain=chain,iteration=rep,delta=value))
     if rep%250==0:print(cohort,layer,cutoff,'chain',chain,'draw',rep,flush=True)
   for metric,obs,v,model in [('Jaccard similarity',obsj,np.array(nullj),'Fixed richness and city prevalence'),('Aitchison RMS',obsa,np.array(nulla),'Fixed incidence and sample abundance distribution')]:
    p=min(1.,2*min((1+(v<=obs).sum())/(B+1),(1+(v>=obs).sum())/(B+1)))
    lo,hi=np.quantile(v,[.025,.975])
    results.append(dict(cohort=cohort,layer=layer,cutoff=cutoff,metric=metric,observed=obs,null_mean=v.mean(),null_lo=lo,null_hi=hi,excess=obs-v.mean(),ses=(obs-v.mean())/v.std(ddof=1),p_two_sided=p,replicates=B,null_model=model))
   write(results,'null_summary');write(draws,'null_draws')
  # Identical participant bootstrap draws for the 20 sensitivity specifications.
  Y=np.column_stack(ys);fit=pred@np.linalg.lstsq(X,Y,rcond=None)[0];point=c@np.linalg.lstsq(X,Y,rcond=None)[0]
  xx=np.einsum('ij,ik->ijk',X,X).reshape(len(i),-1);xy=np.einsum('ij,ik->ijk',X,Y).reshape(len(i),-1)
  boot=[];cb=[]
  for rep in range(B):
   count=np.zeros(n)
   for ix in pools:count+=np.bincount(rng.choice(ix,len(ix),replace=True),minlength=n)
   w=count[i]*count[j];coef=np.linalg.lstsq((w@xx).reshape(X.shape[1],-1),(w@xy).reshape(X.shape[1],-1),rcond=None)[0]
   boot.append(c@coef);cb.append(pred@coef)
  boot=np.array(boot);cb=np.array(cb);lo,hi=np.quantile(boot,[.025,.975],axis=0);clo,chi=np.quantile(cb,[.025,.975],axis=0)
  se=boot.std(0,ddof=1);critical=np.quantile(np.max(abs((boot-point)/se),axis=1),.95)
  for k,(metric,cutoff,eps,features) in enumerate(keys):
   sens.append(dict(cohort=cohort,layer=layer,metric=metric,cutoff=cutoff,epsilon=eps,features=features,delta=point[k],lo=lo[k],hi=hi[k],simultaneous_lo=point[k]-critical*se[k],simultaneous_hi=point[k]+critical*se[k]))
   if cutoff==0 and eps in [0,1e-5]:
    for t,g in enumerate(grid):curves.append(dict(cohort=cohort,layer=layer,metric=metric,age=g,estimate=fit[t,k],lo=clo[t,k],hi=chi[t,k]))
  # Independent scipy checks, from the actual included matrices.
  bj=1-squareform(pdist(raw>0,'jaccard'))
  az=squareform(pdist(clr(raw,1e-5)))/np.sqrt(raw.shape[1])
  checks += [dict(cohort=cohort,layer=layer,metric='Jaccard similarity',max_error=float(np.max(abs(bj[i,j]-Y[:,0])))),dict(cohort=cohort,layer=layer,metric='Aitchison RMS',max_error=float(np.max(abs(az[i,j]-Y[:,2]))))]
  write(sens,'sensitivity');write(curves,'curves');write(checks,'distance_checks')
  print(cohort,layer,'bootstrap complete',flush=True)
# Correct across eight primary tests, separately across eight threshold sensitivity tests.
r=pd.DataFrame(results)
for cutoff in r.cutoff.unique():
 ix=r.cutoff==cutoff;r.loc[ix,'q_BH_family']=multipletests(r.loc[ix,'p_two_sided'],method='fdr_bh')[1]
write(r,'null_summary')
nd=pd.DataFrame(draws)
for key,g in nd.groupby(['cohort','layer','cutoff','metric','chain']):
 v=g.delta.to_numpy();diagnostics.append(dict(zip(['cohort','layer','cutoff','metric','chain'],key),n=len(v),mean=v.mean(),sd=v.std(ddof=1),lag1=float(np.corrcoef(v[:-1],v[1:])[0,1])))
write(diagnostics,'chain_diagnostics');write(audit,'cohort_audit')
(O/'methods.json').write_text(json.dumps(dict(seed=20261104,replicates=B,common_age_range=[22,63],contrast='age60 minus age30; spline adjusted for city and pair age gap, plus depth in MAM',one_per_woman=True,cutoffs_fraction=[0,1e-6,1e-5,1e-4,1e-3],epsilon_original_fraction=[1e-6,1e-5,1e-4],null_thresholds=[0,1e-4],null_chain='two independent chains; 50 trades/woman burn-in; 10 trades/woman between draws',uncertainty='999 city-stratified woman bootstraps; pointwise and simultaneous sensitivity intervals',limitations=['Primary SUN specification omits depth. Separate post-host sensitivity provided.','MAM supplied 335-species table versus SUN observed species table; shared-feature sensitivity previously performed','fixed-margin null is conditional, not a test of causal assembly','positive-value shuffle does not preserve each species abundance distribution','cross-sectional age contrasts, not longitudinal changes']),indent=2))
print(r.to_string(index=False),flush=True)
