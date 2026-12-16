"""Partition pathway potential using the stratified HUMAnN table. Use trusted inputs only."""
import os
from pathlib import Path
import pandas as pd,numpy as np
from statsmodels.stats.multitest import multipletests
def qval(p):
 q=np.full(len(p),np.nan);ok=np.isfinite(p);q[ok]=multipletests(np.asarray(p)[ok],method='fdr_bh')[1];return q
ROOT=Path(__file__).resolve().parents[2]
d=Path(os.environ['MAM_INPUT_DIR'])
out=ROOT/'results/analysis_v0.20/Fig4/decomposition'
out.mkdir(parents=True,exist_ok=True)
source=ROOT/'data/plot_v0.20/Fig4'
def read(f):return pd.read_table(f,index_col=0)
from patsy import dmatrix,build_design_matrices
from scipy.stats import t as tdist
norm=tdist(684)
x=pd.read_table(source/'contributor_groups.tsv')
classes=x.functional_class.unique();sp=x.species.unique()
mp=pd.read_table(source/'category_map.tsv')
raw=pd.read_pickle(d/'hm.pkl')
p=raw.loc[~raw.index.str.contains(r'\|')].drop(['UNMAPPED','UNINTEGRATED'])
s=raw[raw.index.str.contains(r'\|')&~raw.index.str.startswith('UNINTEGRATED|')]
s.index=pd.MultiIndex.from_tuples([tuple(j.split('.t__')[0].split('|',1)) for j in s.index])
s=s.groupby(level=[0,1]).sum()
tot=s.groupby(level=0).sum()
print('CA share error on strat pool',abs(s.xs('s__Cutibacterium_acnes',level=1).sum()/tot.sum()*100-read(d/'hbn_pathway_meta_700.tsv').ca_functional_share).max())
print('unmatched',len(set(s.index.get_level_values(1))-set(sp)),len(mp),len(classes))
s.sum(axis=1).to_csv(out/'strat_totals.tsv',sep='\t')
meta=read(d/'hbn_samples_700.tsv').loc[p.columns]
V=np.zeros((len(classes),len(sp),700));Y=[]
for i,c in enumerate(classes):
 paths=mp[mp.functional_class==c].pathway
 Y.append((p.loc[paths].sum()/p.sum()*100).values)
 for path in paths:
  if path in tot.index:
   st=s.loc[path];factor=(p.loc[path]/st.sum().replace(0,np.nan)).clip(upper=1).fillna(0)
   vs=st.mul(factor,axis=1).reindex(sp,fill_value=0).to_numpy()
  else:vs=np.zeros((len(sp),700))
  vs[sp=='unattributed']=(p.loc[path].values-vs.sum(0)).clip(min=0)
  V[i]+=vs
V*=100/p.sum().values
print('closure',np.max(abs(V.sum(1)-Y)))
assert len(meta)==700
def fit():
 np.savez(out/'curated_class_abundance.npz',classes=np.array(classes,dtype=str),values=Y,sample=np.array(p.columns,dtype=str))
 meta['log10_reads']=read(d/'hbn_pathway_meta_700.tsv').log10_reads
 X=dmatrix('bs(age,knots=(30,45,60),lower_bound=16,upper_bound=72)+C(city)+log10_reads',meta)
 xx=lambda age:np.asarray(build_design_matrices([X.design_info],meta.assign(age=age))[0]).mean(0)
 h=(xx(60)-xx(30))@np.linalg.pinv(X);g=pd.get_dummies(meta.unified_code,dtype=float).values
 vs=V.reshape(-1,len(meta));delta=vs@h
 cov=(len(meta)-1)/(len(meta)-X.shape[1])*g.shape[1]/(g.shape[1]-1)
 se=[]
 for t in np.array_split(vs,30):se.extend(np.sqrt(cov*(((t-t@np.linalg.pinv(X).T@X.T)*h@g)**2).sum(1)))
 se=np.array(se);pv=2*norm.sf(abs(delta)/np.where(se>0,se,np.nan))
 y=pd.DataFrame(dict(functional_class=np.repeat(classes,len(sp)),species=np.tile(sp,len(classes)),delta_pp=delta,lo=delta-norm.ppf(.975)*se,hi=delta+norm.ppf(.975)*se,p=pv,mean_pool_share_pct=vs.mean(1),q_global=qval(pv)))
 y=y.merge(x[['functional_class','species','taxon_group']],validate='1:1')
 for c in [classes[2],classes[-1]]:
  v=y[y.functional_class==c].set_index('species').delta_pp;ca=v['s__Cutibacterium_acnes'];print(c,ca,v.sum()-ca,v.sum(),v[['unclassified','unattributed']].sum()/(v.sum()-ca))
 y.to_csv(out/'curated_species_contributions.tsv',index=False,sep='\t')

fit()
