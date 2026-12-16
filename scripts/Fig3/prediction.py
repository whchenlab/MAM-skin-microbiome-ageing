"""Leave-one-city-out prediction of species occurrence, with no age-effect selection.
All preprocessing and response eligibility use training women only. Ridge lambda=1
on standardized continuous covariates; city intercepts unpenalized. An unseen city
gets the equal-weight mean of training-city intercepts. Fixed-prediction bootstrap
quantifies test-sample variation, not refitting/training uncertainty.
"""
from common import *
from scipy.optimize import minimize
co=sys.argv[1];z,m,ph=load(co);primary=['Sebum','Hydration','pH']+(['TEWL'] if co=='MAM' else [])
keep=np.isfinite(ph[primary]).all(axis=1);m=m.loc[keep].reset_index(drop=True);ph=ph.loc[keep].reset_index(drop=True);Y=(z['S'][keep]>0).astype(float)
variants=['Baseline']+primary+['Joint habitat'];pred={v:np.full_like(Y,np.nan) for v in variants};audit=[];folds=[]

def ridge(y,X,ncity):
 penalty=np.ones(X.shape[1]);penalty[:ncity]=0
 def fun(b):
  eta=X@b;val=np.sum(np.logaddexp(0,eta)-y*eta)+.5*np.sum(penalty*b*b);grad=X.T@(expit(eta)-y)+penalty*b
  return val,grad
 b=np.zeros(X.shape[1]);b[:ncity]=np.log((y.sum()+.5)/(len(y)-y.sum()+.5))
 f=minimize(fun,b,jac=True,method='L-BFGS-B',options={'maxiter':500,'ftol':1e-11,'gtol':1e-7})
 return f.x,bool(f.success and np.isfinite(f.x).all())

for city in sorted(m.city.unique()):
 tr=~m.city.eq(city).to_numpy();te=~tr;cities=np.sort(m.city[tr].unique());nc=len(cities)
 D=(m.city.to_numpy()[:,None]==cities).astype(float);D[te]=1/nc
 base=rcs(m.age)
 if 'log10_reads' in m:base=np.column_stack([base,m.log10_reads])
 extra=ph[primary].to_numpy();raw=np.column_stack([base,extra]);mu=raw[tr].mean(0);sd=raw[tr].std(0,ddof=1);assert (sd>0).all();raw=(raw-mu)/sd
 designs={}
 for v in variants:
  ix=list(range(base.shape[1]))
  if v=='Joint habitat':ix+=list(range(base.shape[1],raw.shape[1]))
  elif v!='Baseline':ix+=[base.shape[1]+primary.index(v)]
  designs[v]=np.column_stack([D,raw[:,ix]])
 eligible=(Y[tr].sum(0)>=10)&((tr.sum()-Y[tr].sum(0))>=10)
 for k in np.flatnonzero(eligible):
  for v in variants:
   X=designs[v];b,ok=ridge(Y[tr,k],X[tr],nc)
   if ok:pred[v][te,k]=expit(X[te]@b)
   else:audit.append(dict(city=city,species=z['species'][k],variant=v,issue='Optimizer did not converge'))
  if k%100==0:print(co,city,k,flush=True)
 folds.append(dict(cohort=co,held_out_city=city,n_train=int(tr.sum()),n_test=int(te.sum()),eligible_training_species=int(eligible.sum())))
 print('DONE fold',co,city,flush=True)

# Shared complete predictions across all variants avoid changing species sets.
valid=np.logical_and.reduce([np.isfinite(pred[v]) for v in variants]);assert valid.sum(1).min()>0
errs={v:np.where(valid,(Y-pred[v])**2,np.nan) for v in variants};rng=np.random.default_rng(2026111203);rows=[];srows=[];cities=sorted(m.city.unique())
# Stratified bootstrap indices, equal city weights in the pooled estimand.
boot={c:np.array([rng.choice(np.flatnonzero(m.city.eq(c)),int(m.city.eq(c).sum()),replace=True) for _ in range(999)]) for c in cities}
for v in variants[1:]:
 delta=errs['Baseline']-errs[v];dw=np.nanmean(delta,axis=1);bw=np.nanmean(errs['Baseline'],axis=1);aw=np.nanmean(errs[v],axis=1)
 boots=[]
 for city in cities:
  ix=np.flatnonzero(m.city.eq(city));bv=dw[boot[city]].mean(1);boots.append(bv);se=bv.std(ddof=1);obs=dw[ix].mean()
  rows.append(dict(cohort=co,variant=v,city=city,n=len(ix),baseline_brier=bw[ix].mean(),augmented_brier=aw[ix].mean(),improvement=obs,lo=np.quantile(bv,.025),hi=np.quantile(bv,.975),p=2*norm.sf(abs(obs/se)) if se else np.nan))
 b=np.mean(boots,axis=0);obs=np.mean([dw[m.city.eq(c)].mean() for c in cities]);se=b.std(ddof=1)
 rows.append(dict(cohort=co,variant=v,city='Equal-city mean',n=len(m),baseline_brier=np.mean([bw[m.city.eq(c)].mean() for c in cities]),augmented_brier=np.mean([aw[m.city.eq(c)].mean() for c in cities]),improvement=obs,lo=np.quantile(b,.025),hi=np.quantile(b,.975),p=2*norm.sf(abs(obs/se)) if se else np.nan))
 # Descriptive species improvements, no selection or significance claim.
 for k,sp in enumerate(z['species']):
  vals=[np.nanmean(delta[m.city.eq(c),k]) if np.isfinite(delta[m.city.eq(c),k]).any() else np.nan for c in cities]
  if np.isfinite(vals).any():srows.append(dict(cohort=co,variant=v,species=sp,cities_evaluable=int(np.isfinite(vals).sum()),cities_improved=int(np.sum(np.array(vals)>0)),improvement=float(np.nanmean(vals))))
d=pd.DataFrame(rows);d['q']=np.nan
for pooled,ix in d.groupby(d.city.eq('Equal-city mean')).groups.items():d.loc[ix,'q']=bh(d.loc[ix,'p'])
d.to_csv(R/f'{co}_held_city_prediction.tsv',sep='\t',index=False);pd.DataFrame(srows).to_csv(R/f'{co}_species_prediction.tsv',sep='\t',index=False);pd.DataFrame(folds).to_csv(R/f'{co}_prediction_folds.tsv',sep='\t',index=False);pd.DataFrame(audit,columns=['city','species','variant','issue']).to_csv(R/f'{co}_prediction_failures.tsv',sep='\t',index=False)
np.savez_compressed(R/f'{co}_held_city_predictions.npz',species=z['species'],city=m.city.to_numpy(),Y=Y,valid=valid,**pred)
print('DONE prediction',co,flush=True)
