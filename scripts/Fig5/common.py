"""Shared inputs and auditable statistics; original data are read-only."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import os
BASE=Path(os.environ['MAM_INPUT_DIR'])
OUT=Path(__file__).resolve().parents[2]/'results/analysis_v0.20/Fig5'
OUT.mkdir(parents=True,exist_ok=True)
def read(f): return pd.read_csv(BASE/f,sep='\t')
def save(df,name): df.to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
def bh(p):
 p=np.asarray(p,float);out=np.full(len(p),np.nan);ix=np.flatnonzero(np.isfinite(p));order=ix[np.argsort(p[ix])]
 out[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(order)/np.arange(1,len(order)+1))[::-1])[::-1]);return out
md=read('hbn_samples_700.tsv').merge(read('hbn_pathway_meta_700.tsv')[['sample_id','log10_reads']],on='sample_id',validate='one_to_one')
ids=md.sample_id.tolist();N=len(md)
sp=read('hbn_species_335x700_renormalised.tsv').set_index('species')[ids]
def close(a):
 a=np.asarray(a,float);assert np.all(a>=0) and np.all(a.sum(1)>0)
 return a/a.sum(1,keepdims=True)
S=close(sp.to_numpy().T)
ca=np.array([s=='s__Cutibacterium_acnes' for s in sp.index]);assert ca.sum()==1
SN=close(S[:,~ca]);age=md.age.to_numpy();city=md.city.to_numpy();cities=sorted(set(city))
# Require sample-matched, measured non-human read pairs.
dep=read('posthost_pairs.tsv').set_index('sample_id').reads.reindex(ids).to_numpy()
md['depth_observed']=np.isfinite(dep)&(dep>0)
assert N==700 and md.unified_code.nunique()==685 and md.depth_observed.all()
assert np.allclose(md.log10_reads,np.log10(dep),rtol=0,atol=1e-10)
md['one_per_code']=~md.unified_code.duplicated(keep='first')
md['age_dec']=age/10
X=np.column_stack([np.ones(N),age/10,md.log10_reads,pd.get_dummies(md.city,drop_first=True,dtype=float)])
def diversity(a):
 return {'richness':(a>0).sum(1),'shannon':-(a*np.log(np.maximum(a,1e-300))).sum(1),'dominance':a.max(1)}
