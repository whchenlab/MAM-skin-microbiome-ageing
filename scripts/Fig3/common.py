import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]=os.environ.get('ANALYSIS_THREADS','1')
import sys,json,time,socket,warnings
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm,chi2
from scipy.special import expit
import statsmodels.api as sm
O=Path(__file__).resolve().parent;R=O.parents[1]/'results/analysis_v0.20/Fig3';R.mkdir(parents=True,exist_ok=True)
def load(co):
 z=dict(np.load(Path(os.environ['MAM_SORTING_INPUT'])/f'{co}.npz',allow_pickle=True));m=pd.read_csv(Path(os.environ['MAM_SORTING_INPUT'])/f'{co}_metadata.tsv',sep='\t');ph=pd.read_csv(Path(os.environ['MAM_SORTING_INPUT'])/f'{co}_phenotypes.tsv',sep='\t');assert m.sample_id.equals(ph.sample_id) and m.subject.is_unique;assert np.all(z['S']>=0) and np.allclose(z['S'].sum(1),1);return z,m,ph

def bh(p):
 p=np.asarray(p,float);q=np.full(len(p),np.nan);ix=np.flatnonzero(np.isfinite(p));s=ix[np.argsort(p[ix])];q[s]=np.minimum(1,np.minimum.accumulate((p[s]*len(s)/np.arange(1,len(s)+1))[::-1])[::-1]);return q

def rcs(x):
 x=np.asarray(x)/10;k=np.array([22,32,42,52,63])/10
 def h(t):return (np.maximum(x-t,0)**3-np.maximum(x-k[-1],0)**3)/(k[-1]-t)
 return np.column_stack([x]+[h(t)-h(k[-2]) for t in k[:-2]])

def design(m,nonlinear=False,labels=None):
 if labels is None:labels=m.city.to_numpy()
 D=(np.asarray(labels)[:,None]==np.unique(labels)).astype(float);X=np.column_stack([D,rcs(m.age) if nonlinear else (m.age.to_numpy()-45)/10])
 if 'log10_reads' in m:X=np.column_stack([X,m.log10_reads.to_numpy()-m.log10_reads.median()])
 return X

def logistic(y,X,term):
 if min(np.sum(y),len(y)-np.sum(y))<10:return dict(eligible=False,n_present=int(np.sum(y)),n=len(y))
 try:
  with warnings.catch_warnings(record=True) as w:
   f=sm.GLM(y,X,family=sm.families.Binomial()).fit(maxiter=100,cov_type='HC0')
  stable=f.converged and np.isfinite(f.params).all() and abs(f.params[term])<12 and f.bse[term]<10
  if not stable:return dict(eligible=True,stable=False,n_present=int(sum(y)),n=len(y),error='Nonconvergent or separated/unstable slope')
  l,h=f.conf_int()[term];return dict(eligible=True,stable=True,n_present=int(sum(y)),n=len(y),effect=float(f.params[term]),lo=float(l),hi=float(h),p=float(f.pvalues[term]))
 except Exception as e:return dict(eligible=True,stable=False,n_present=int(sum(y)),n=len(y),error=str(e))

def lpm(Y,X,term):
 inv=np.linalg.inv(X.T@X);pinv=inv@X.T;b=pinv@Y;res=Y-X@b;lev=np.einsum('ij,ji->i',X,pinv);se=np.sqrt((pinv[term]**2)@((res/(1-lev[:,None]))**2));return b[term],se,pinv[term]
