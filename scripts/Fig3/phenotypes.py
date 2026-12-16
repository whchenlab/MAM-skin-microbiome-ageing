"""Association of measured skin conditions with species occurrence.
Primary habitat models control nonlinear age, city and MAM sequencing depth.
Additional richness/dominance adjustment is a sensitivity, not a causal analysis.
"""
from common import *
co=sys.argv[1];z,m,ph=load(co);Y=(z['S']>0).astype(float)
primary=['Sebum','Hydration','pH']+(['TEWL'] if co=='MAM' else [])
secondary=['Elasticity R2']+(['Porphyrins'] if co=='MAM' else [])
rich=Y.sum(1);ca=z['S'][:,z['species']=='Cutibacterium_acnes'].ravel();rows=[];audit=[]
for phen in primary+secondary:
 keep=np.isfinite(ph[phen]);mm=m.loc[keep].copy();yy=Y[keep];v=ph.loc[keep,phen].to_numpy();sd=v.std(ddof=1);v=(v-v.mean())/sd;X=design(mm,nonlinear=True)
 audit.append(dict(cohort=co,phenotype=phen,n=int(sum(keep)),raw_sd=sd,raw_min=ph.loc[keep,phen].min(),raw_max=ph.loc[keep,phen].max()))
 for adj in ['Age-city-depth','Plus richness and C.acnes']:
  for k,sp in enumerate(z['species']):
   xx=X
   if adj!='Age-city-depth':
    cov=np.column_stack([np.log1p(rich[keep]-yy[:,k]),np.log(ca[keep]+1e-6)])
    cov-=cov.mean(0);xx=np.column_stack([xx,cov])
   xx=np.column_stack([xx,v]);fit=logistic(yy[:,k],xx,xx.shape[1]-1)
   rows.append(dict(cohort=co,phenotype=phen,family='Primary habitat' if phen in primary else 'Secondary phenotype',adjustment=adj,species=sp,**fit))
  print(co,phen,adj,'done',flush=True)
d=pd.DataFrame(rows);d['q']=np.nan
for _,ix in d.groupby(['family','adjustment']).groups.items():d.loc[ix,'q']=bh(d.loc[ix,'p'])
d.to_csv(R/f'{co}_phenotype_associations.tsv',sep='\t',index=False);pd.DataFrame(audit).to_csv(R/f'{co}_phenotype_scales.tsv',sep='\t',index=False)
print('DONE phenotypes',co,flush=True)
