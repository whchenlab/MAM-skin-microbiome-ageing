import os
from pathlib import Path
import pandas as pd,numpy as np
from patsy import dmatrix,build_design_matrices
from statsmodels.stats.multitest import multipletests
from scipy.spatial.distance import squareform,pdist
INPUT=Path(os.environ['MAM_PAIR_INPUT'])
OUT=Path(__file__).resolve().parents[2]/'results/analysis_v0.20/Fig1/community'
OUT.mkdir(parents=True,exist_ok=True)
def write(x,f):pd.DataFrame(x).to_csv(OUT/(f+'.tsv'),sep='\t',index=False)
def bh(g):return g.assign(q=multipletests(g.p,method='fdr_bh')[1])
def clr(a,eps):
 v=np.log(a+eps);return v-v.mean(1,keepdims=True)
def ai_pairs(a,i,j):return squareform(pdist(a))[i,j]/np.sqrt(a.shape[1])
data={}
for co in ['MAM','SUN']:
 d=dict(np.load(INPUT/(co+'.npz'),allow_pickle=True));d['md']=pd.read_table(INPUT/(co+'_metadata.tsv'));data[co]=d;d['ca']=d['species']=='Cutibacterium_acnes'
def subset(name):return data[name]
shared_species=sorted(set(data['MAM']['species'])&set(data['SUN']['species']))
shared_paths=sorted(set(data['MAM']['paths'])&set(data['SUN']['paths']))
