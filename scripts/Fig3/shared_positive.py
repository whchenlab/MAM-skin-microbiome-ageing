"""Supplementary zero-handling diagnostics, not substitutes for Aitchison.
Shared-positive log-ratio RMS uses a different component set for each pair and
is NOT a metric on a fixed feature universe. Core sets are selected age-blind.
"""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[v]='1'
import sys
from pathlib import Path
import numpy as np,pandas as pd
from patsy import dmatrix,build_design_matrices
from numba import njit
INPUT=Path(os.environ['MAM_PAIR_INPUT'])
O=Path(__file__).resolve().parents[2]/'results/analysis_v0.20/Fig3/community'
O.mkdir(parents=True,exist_ok=True)
from types import SimpleNamespace
def ingest(co):
 z=dict(np.load(INPUT/(co+'.npz'),allow_pickle=True));m=pd.read_table(INPUT/(co+'_metadata.tsv'));m['one_per_code']=True
 return dict(**z,age=m.age.to_numpy(),city=m.city.to_numpy(),md=m)
m=SimpleNamespace(**ingest('MAM'));sun=ingest('SUN');sm=sun['md']
@njit
def shared(a,i,j):
 y=np.empty(len(i));nshared=np.empty(len(i))
 for q in range(len(i)):
  count=0;total=0.;total2=0.
  for k in range(a.shape[1]):
   if a[i[q],k]>0 and a[j[q],k]>0:
    v=np.log(a[i[q],k]/a[j[q],k]);total+=v;total2+=v*v;count+=1
  nshared[q]=count;y[q]=np.sqrt(max(0,total2/count-(total/count)**2)) if count>=3 else np.nan
 return y,nshared

def pairs_clr(a,i,j):
 z=np.log(a+1e-5);z-=z.mean(1,keepdims=True)
 return np.sqrt(np.mean((z[i]-z[j])**2,axis=1))

# Shared pathway IDs and age-blind core prevalence across both cohorts.
path_ids={'MAM':m.paths,'SUN':sun['paths']}
mk=m.md.one_per_code.to_numpy()&(m.age>=22)&(m.age<=63)
prevalence_tables={'MAM':pd.Series((m.P[mk]>0).mean(0),index=path_ids['MAM']),'SUN':pd.Series((sun['P']>0).mean(0),index=path_ids['SUN'])}
shared_prevalence=pd.concat(prevalence_tables,axis=1).dropna()
shared_prevalence.to_csv(O/'shared_pathway_prevalence.tsv',sep='\t',index_label='pathway_id')

rows=[];r=np.random.default_rng(20261105)
for cohort,S,P,age,city,unique,depth in [('MAM',m.S,m.P,m.age,m.city,m.md.one_per_code.to_numpy(),m.md.log10_reads.to_numpy()),('SUN',sun['S'],sun['P'],sun['age'],sun['city'],np.ones(len(sun['age']),bool),None)]:
 keep=unique&(age>=22)&(age<=63);S=S[keep];P=P[keep];age=age[keep];city=city[keep];depth=depth[keep] if depth is not None else None;n=len(age);cities=np.unique(city)
 i,j=np.triu_indices(n,1);valid=(city[i]==city[j])&(abs(age[i]-age[j])<=5);i=i[valid];j=j[valid]
 meanage=(age[i]+age[j])/2;gap=abs(age[i]-age[j]);basis=dmatrix('bs(age, knots=(30,45,60), degree=3, lower_bound=20, upper_bound=70, include_intercept=False)',{'age':meanage})
 X=np.column_stack([basis,gap,pd.get_dummies(city[i],drop_first=True,dtype=float)])
 if depth is not None:X=np.column_stack([X,(depth[i]+depth[j])/2,abs(depth[i]-depth[j])])
 c=np.r_[np.asarray(build_design_matrices([basis.design_info],{'age':[60]})[0])[0]-np.asarray(build_design_matrices([basis.design_info],{'age':[30]})[0])[0],np.zeros(X.shape[1]-basis.shape[1])]
 for layer,a in [('Taxonomic',S),('Functional',P)]:
  a=a[:,a.sum(0)>0];ys=[];names=[]
  for cutoff in [0,1e-5,1e-4]:
   v=np.where(a>=cutoff,a,0);y,ns=shared(v,i,j)
   ys.append(y);names.append(dict(test='Shared-positive log-ratio RMS (pair-specific)',cutoff=cutoff,prevalence=0,features=a.shape[1],median_shared=np.median(ns),min_shared=ns.min()))
  for prevalence in [.5,.8,.95,1.]:
   v=a[:,(a>0).mean(0)>=prevalence]
   if v.shape[1]<3:
    rows.append(dict(cohort=cohort,layer=layer,test='Core-feature Aitchison RMS',cutoff=0,prevalence=prevalence,features=v.shape[1],status='Not fitted: fewer than 3 features'));continue
   ys.append(pairs_clr(v,i,j));names.append(dict(test='Core-feature Aitchison RMS',cutoff=0,prevalence=prevalence,features=v.shape[1],median_shared=np.nan,min_shared=np.nan))
  if layer=='Functional':
   original_ids=path_ids[cohort][(P.sum(0)>0)]
   for prev in [.8,.95,1.]:
    common_ids=shared_prevalence.index[(shared_prevalence>=prev).all(axis=1)]
    fixed=a[:,np.isin(original_ids,common_ids)]
    if prev==1.:
     assert (fixed>0).all();z=np.log(fixed);z-=z.mean(1,keepdims=True)
     y=np.sqrt(np.mean((z[i]-z[j])**2,axis=1))
    else:y=pairs_clr(fixed,i,j)
    ys.append(y);names.append(dict(test='Shared cross-cohort core; exact log if universal',cutoff=0,prevalence=prev,features=fixed.shape[1],median_shared=np.nan,min_shared=np.nan))
  for y,meta in zip(ys,names):
   ok=np.isfinite(y);x=X[ok];yy=y[ok];ii=i[ok];jj=j[ok];point=c@np.linalg.lstsq(x,yy,rcond=None)[0]
   xx=np.einsum('ij,ik->ijk',x,x).reshape(len(ii),-1);xy=x*yy[:,None];boot_values=[]
   for rep in range(999):
    counts=np.zeros(n)
    for ct in cities:
     ix=np.flatnonzero(city==ct);counts+=np.bincount(r.choice(ix,len(ix),replace=True),minlength=n)
    w=counts[ii]*counts[jj];coef=np.linalg.lstsq((w@xx).reshape(x.shape[1],-1),w@xy,rcond=None)[0];boot_values.append(c@coef)
   lo,hi=np.quantile(boot_values,[.025,.975]);rows.append(dict(cohort=cohort,layer=layer,**meta,delta=point,lo=lo,hi=hi,pairs=int(ok.sum()),excluded_pairs=int((~ok).sum()),status='Fitted'))
  print(cohort,layer,'complete',flush=True)
  pd.DataFrame(rows).to_csv(O/'shared_positive_diagnostics.tsv',sep='\t',index=False)
