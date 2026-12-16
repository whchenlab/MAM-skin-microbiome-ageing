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
PAIR=Path(os.environ['MAM_PAIR_INPUT'])
DEPTH=Path(os.environ['MAM_DEPTH_INPUT'])
O=Path(__file__).resolve().parents[2]/'results/analysis_v0.20/Supplementary'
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
