"""Rebuild class-based panels with audited candidate sets; preserve original model specifications."""
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from patsy import dmatrix
from scipy.stats import rankdata
import os
ROOT=Path(__file__).resolve().parents[2]
E=ROOT/'data/plot_v0.20/Fig4'
B=Path(os.environ['MAM_INPUT_DIR'])
O=ROOT/'results/analysis_v0.20/Fig4/categories'
O.mkdir(parents=True,exist_ok=True)
rd=lambda f:pd.read_csv(B/f,sep='\t')
def save(d,n):pd.DataFrame(d).to_csv(O/(n+'.tsv'),sep='\t',index=False)
def bh(p):
 p=np.asarray(p);q=np.full(len(p),np.nan);i=np.flatnonzero(np.isfinite(p));i=i[np.argsort(p[i])];q[i]=np.minimum(1,np.minimum.accumulate((p[i]*len(i)/np.arange(1,len(i)+1))[::-1])[::-1]);return q
cache=np.load(B/'curated_class_abundance.npz');classes=list(cache['classes']);Y=cache['values'];ids=list(cache['sample']);md=rd('hbn_samples_700.tsv').set_index('sample_id').loc[ids];md['log10_reads']=rd('hbn_pathway_meta_700.tsv').set_index('sample_id').loc[ids,'log10_reads']
sp=rd('hbn_species_335x700_renormalised.tsv').set_index('species')[ids];ca=sp.loc['s__Cutibacterium_acnes'].values/100;rich=(sp>0).sum(0).values;city=pd.get_dummies(md.city,drop_first=True,dtype=float).values
X=np.column_stack([np.ones(len(md)),md.age/10,md.log10_reads,city]);pid=md.unified_code.values
z=lambda v:(v-np.nanmean(v))/np.nanstd(v,ddof=1)
def fit(y,xx,term):
 ok=np.isfinite(y)&np.isfinite(xx).all(1);f=sm.OLS(y[ok],xx[ok]).fit(cov_type='cluster',cov_kwds={'groups':pid[ok]});ci=f.conf_int()[term]
 return dict(beta=f.params[term],lo=ci[0],hi=ci[1],p=f.pvalues[term],n=int(ok.sum()))
age=[];heat=[]
for name,y in zip(classes,Y):
 for model,xx in [('City + depth',X),('+ C. acnes share',np.column_stack([X,np.log10(np.maximum(ca,1e-8))]))]:age.append(dict(label=name,model=model,**fit(z(y),xx,1)))
 for b,l,h in [('16–19',16,20),('20–29',20,30),('30–39',30,40),('40–49',40,50),('50–59',50,60),('60–72',60,73)]:
  mask=(md.age>=l)&(md.age<h);heat.append(dict(label=name,age_bin=b,zmean=z(y)[mask].mean(),n=int(mask.sum())))
a=pd.DataFrame(age);a['q']=bh(a.p);save(a,'class_age_effects');save(heat,'class_heatmap')
# Match the original two skin-link models and correct over the expanded 14×6×2 family.
ph=rd('hbn_phenotype_700.tsv').set_index('sample_id').loc[ids];phens=['sebum_forehead','hydration_face','tewl_face','elasticity_R2_face','visia_porphyrins_FractionalArea','visia_wrinkles_FractionalArea']
ab=np.asarray(dmatrix('bs(age, df=3, degree=3, include_intercept=False)-1',{'age':md.age}));cov=np.column_stack([np.ones(len(md)),ab,md.log10_reads,city]);skin=[]
for name,y in zip(classes,Y):
 for phen in phens:
  yy=pd.to_numeric(ph[phen],errors='coerce').values;ok=np.isfinite(yy);resp=np.full(len(md),np.nan);pred=resp.copy();resp[ok]=z(rankdata(yy[ok]));pred[ok]=z(rankdata(y[ok]))
  for model,xx in [('Age + city + depth',np.column_stack([cov,pred])),('+ Richness + C. acnes',np.column_stack([cov,pred,z(rich),z(ca)]))]:skin.append(dict(label=name,phenotype=phen,model=model,**fit(resp,xx,cov.shape[1])))
sk=pd.DataFrame(skin);sk['q']=bh(sk.p);save(sk,'class_skin_associations')
x=pd.read_csv(E/'curated_species_contributions.tsv',sep='\t')
meta=pd.read_table(ROOT/'data/plot_v0.20/Fig2/species_age.tsv')[['feature','figure2_pattern','ab_coef_A','ab_q_A','pv_coef_A','pv_q_A']]
meta.columns=['species','figure2_pattern','figure2_ab_coef','figure2_ab_q','figure2_pv_coef','figure2_pv_q']
x=x.merge(meta,on='species',how='left',validate='many_to_one');x.figure2_pattern=x.figure2_pattern.fillna('Not in Figure 2 tests')
x.loc[x.species=='s__Cutibacterium_acnes','figure2_pattern']='C. acnes reference'
x['gain']=x.delta_pp.clip(lower=0);x['loss']=-x.delta_pp.clip(upper=0);x['magnitude']=abs(x.delta_pp)
save(x,'all_species_class_changes')
g=x.groupby(['functional_class','taxon_group'])[['gain','loss']].sum().reset_index().rename(columns={'gain':'gain_pp','loss':'loss_pp'});save(g,'taxon_group_contributions')
n=x[x.species.str.startswith('s__')].copy();den=n.groupby('functional_class').magnitude.sum();n['signed_named_gross_pct']=n.delta_pp/n.functional_class.map(den)*100
# Retain the same 21-column capacity; rank all species without significance filtering.
selected=n.groupby('species').magnitude.sum().nlargest(21).index;n=n[n.species.isin(selected)];save(n,'selected_species_all_classes')
