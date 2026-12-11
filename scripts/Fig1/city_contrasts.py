"""Within/between-city age trajectories; computation restricted to scheduled nodes.
Pairwise outcomes are correlated: resample women within city, never pair rows.
Each city/city-pair has equal total fitting weight within its comparison type.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]=os.environ.get('ANALYSIS_THREADS','4')
import sys,json,time,socket
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import pdist,squareform
from scipy.stats import norm
from patsy import dmatrix,build_design_matrices
from statsmodels.stats.multitest import multipletests
O=Path(os.environ['MAM_PAIR_INPUT']); R=Path(__file__).resolve().parents[2]/'results/Fig1/refit';R.mkdir(parents=True,exist_ok=True)
B=999;GRID=np.arange(27,61);rng=np.random.default_rng(20261111)
def bh(p):
 p=np.array(p,float);q=p.copy();ok=np.isfinite(p);q[ok]=multipletests(p[ok],method='fdr_bh')[1];return q
def close(a):return a/a.sum(1,keepdims=True)
def dist(a,metric,eps=1e-5):
 a=a[:,a.sum(0)>0]
 if metric=='Jaccard':return 1-squareform(pdist(a>0,'jaccard'))
 if metric=='Aitchison':
  z=np.log(a+eps);z-=z.mean(1,keepdims=True);return squareform(pdist(z,'euclidean'))/np.sqrt(a.shape[1])
 return squareform(pdist(a,'braycurtis'))
def inputs(cohort):
 z=dict(np.load(O/f'{cohort}.npz',allow_pickle=True));m=pd.read_csv(O/f'{cohort}_metadata.tsv',sep='\t');assert m.subject.is_unique;return z,m

def pair_design(m,maxgap=5,rich=None):
 n=len(m);i,j=np.triu_indices(n,1);age=m.age.to_numpy(float);city=m.city.to_numpy();gap=abs(age[i]-age[j]);keep=gap<=maxgap;i=i[keep];j=j[keep];gap=gap[keep]
 t=(age[i]+age[j])/2;kind=np.where(city[i]==city[j],'Within','Between');strata=np.array([' | '.join(sorted([a,b])) for a,b in zip(city[i],city[j])]);
 # Restricted cubic spline: four age degrees of freedom with fixed knots.
 # Unlike the earlier unrestricted B-spline, it does not require a separately
 # supported upper-tail basis in every bootstrap draw of the smaller SUN cohort.
 def basis(x):
  x=np.asarray(x)/10;knots=np.array([22,32,42,52,63])/10
  def h(k):return (np.maximum(x-k,0)**3-np.maximum(x-knots[-1],0)**3)/(knots[-1]-k)
  return np.column_stack([x]+[h(k)-h(knots[-2]) for k in knots[:-2]])
 bs=np.column_stack([np.ones(len(t)),basis(t)]);bp=basis(GRID)
 cov=[gap];predcov=[0.0]
 if 'log10_reads' in m:
  d=m.log10_reads.to_numpy();cov += [(d[i]+d[j])/2,abs(d[i]-d[j])];predcov += [float(np.median(d)),0.0]
 if rich is not None:cov += [(rich[i]+rich[j])/2,abs(rich[i]-rich[j])];predcov += [float(np.median(rich)),0.0]
 out={}
 for typ in ['Within','Between']:
  ix=np.flatnonzero(kind==typ);lev=sorted(set(strata[ix]));D=(strata[ix,None]==np.array(lev)).astype(float);counts=D.sum(0);base=(D@(1/counts));X=np.column_stack([D,np.asarray(bs)[ix,1:]]+[v[ix] for v in cov]);pred=np.column_stack([np.full((len(GRID),len(lev)),1/len(lev)),bp,np.tile(predcov,(len(GRID),1))]);
  assert np.linalg.matrix_rank(X)==X.shape[1]
  out[typ]=dict(ix=ix,X=X,pred=pred,base=base,lev=lev,strata=strata[ix]);
 return i,j,out,strata,kind

def fit_boot(X,Y,base,pred,i,j,counts):
 p=X.shape[1];q=Y.shape[1];u,v=np.triu_indices(p)
 A=np.column_stack([X[:,u]*X[:,v],(X[:,:,None]*Y[:,None,:]).reshape(len(X),-1)])*base[:,None]
 def solve(stats):
  stats=np.atleast_2d(stats);xx=np.zeros((len(stats),p,p));xx[:,u,v]=stats[:,:len(u)];xx[:,v,u]=stats[:,:len(u)];xy=stats[:,len(u):].reshape(-1,p,q)
  return np.linalg.solve(xx,xy)
 point=solve(A.sum(0))[0];boot=[]
 for start in range(0,B,25):
  w=counts[start:start+25,i]*counts[start:start+25,j];b=solve(w@A);boot.append(np.einsum('gp,bpq->bgq',pred,b))
 boots=np.concatenate(boot);return pred@point,boots

def main(cohort):
 print('START',cohort,socket.gethostname(),flush=True);z,m=inputs(cohort);i,j,design,strata,kind=pair_design(m)
 zother,_=inputs('SUN' if cohort=='MAM' else 'MAM');shared=sorted(set(z['species'])&set(zother['species']));
 keys=[];Y=[]
 for layer,key in [('Taxonomic','S'),('Functional','P')]:
  a=close(z[key]);a=a[:,a.sum(0)>0] if layer=='Functional' else a
  ca=z['species']=='Cutibacterium_acnes'
  cases={'All':a,'Without C. acnes':close(a[:,~ca]) if key=='S' else close(z['PN']), 'Threshold 0.01%':close(np.where(a>=1e-4,a,0))}
  if key=='S':cases['Shared species']=close(z['S'][:,np.isin(z['species'],shared)])
  for case,x in cases.items():
   for metric in ['Jaccard','Aitchison','Bray-Curtis']:
    d=dist(x,metric);Y.append(d[i,j]);keys.append((layer,case,metric))
  for eps in [1e-6,1e-4]:
   d=dist(a,'Aitchison',eps);Y.append(d[i,j]);keys.append((layer,f'Pseudocount {eps:g}','Aitchison'))
 Y=np.column_stack(Y);counts=np.zeros((B,len(m)))
 for ct in sorted(m.city.unique()):
  k=np.flatnonzero(m.city.eq(ct));counts[:,k]=rng.multinomial(len(k),np.ones(len(k))/len(k),size=B)
 fitted={};boots={};rows=[];curves=[];audit=[]
 for typ,d in design.items():
  ix=d['ix'];f,b=fit_boot(d['X'],Y[ix],d['base'],d['pred'],i[ix],j[ix],counts);fitted[typ]=f;boots[typ]=b
  for s in d['lev']:
   kk=np.flatnonzero(strata==s);audit.append(dict(cohort=cohort,type=typ,city_pair=s,pairs=len(kk),mean_age_min=float(((m.age.to_numpy()[i[kk]]+m.age.to_numpy()[j[kk]])/2).min()),mean_age_max=float(((m.age.to_numpy()[i[kk]]+m.age.to_numpy()[j[kk]])/2).max())))
  print('BOOT complete',cohort,typ,len(ix),flush=True)
 # The excess geographic dissimilarity compares between-city with within-city distances.
 sign=np.array([-1 if key[2]=='Jaccard' else 1 for key in keys]);fitted['Geographic excess']=(fitted['Between']-fitted['Within'])*sign;boots['Geographic excess']=(boots['Between']-boots['Within'])*sign
 for typ,f in fitted.items():
  b=boots[typ]
  for q,(layer,case,metric) in enumerate(keys):
   lo,hi=np.quantile(b[:,:,q],[.025,.975],axis=0)
   for age,est,l,h in zip(GRID,f[:,q],lo,hi):curves.append(dict(cohort=cohort,type=typ,layer=layer,case=case,metric=metric,age=age,estimate=est,lo=l,hi=h))
   for young,old in [(30,60),(35,55)]:
    a0=np.flatnonzero(GRID==young)[0];a1=np.flatnonzero(GRID==old)[0];point=f[a1,q]-f[a0,q];bb=b[:,a1,q]-b[:,a0,q];se=bb.std(ddof=1);l,h=np.quantile(bb,[.025,.975]);p=2*norm.sf(abs(point/se)) if se>0 else np.nan
    rows.append(dict(cohort=cohort,type=typ,layer=layer,case=case,metric=metric,young=young,old=old,effect=point,lo=l,hi=h,se=se,p=p,young_value=f[a0,q],old_value=f[a1,q]))
 # Exact linear sensitivities per individual city/city pair, and <=2-year pairs.
 checks=[]
 for scope,mask in [('All age gaps',np.ones(len(i),bool)),('Gap <=2',abs(m.age.to_numpy()[i]-m.age.to_numpy()[j])<=2)]:
  for typ,d in design.items():
   ix=d['ix'][mask[d['ix']]];D=(strata[ix,None]==np.array(d['lev'])).astype(float);age=(m.age.to_numpy()[i[ix]]+m.age.to_numpy()[j[ix]])/20;X=np.column_stack([D,age,abs(m.age.to_numpy()[i[ix]]-m.age.to_numpy()[j[ix]])]);
   if 'log10_reads' in m:
    dp=m.log10_reads.to_numpy();X=np.column_stack([X,(dp[i[ix]]+dp[j[ix]])/2,abs(dp[i[ix]]-dp[j[ix]])])
   w=D@(1/D.sum(0));coef=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y[ix]*np.sqrt(w[:,None]),rcond=None)[0]
   for q,key in enumerate(keys):checks.append(dict(cohort=cohort,scope=scope,type=typ,city_pair='Pooled',layer=key[0],case=key[1],metric=key[2],change_per_decade=coef[len(d['lev']),q]))
 for st in sorted(set(strata)):
  ix=np.flatnonzero(strata==st);age=(m.age.to_numpy()[i[ix]]+m.age.to_numpy()[j[ix]])/20;X=np.column_stack([np.ones(len(ix)),age,abs(m.age.to_numpy()[i[ix]]-m.age.to_numpy()[j[ix]])]);
  if 'log10_reads' in m:
   dp=m.log10_reads.to_numpy();X=np.column_stack([X,(dp[i[ix]]+dp[j[ix]])/2,abs(dp[i[ix]]-dp[j[ix]])])
  b=np.linalg.lstsq(X,Y[ix],rcond=None)[0]
  for q,key in enumerate(keys):checks.append(dict(cohort=cohort,scope='Individual pair',type=kind[ix[0]],city_pair=st,layer=key[0],case=key[1],metric=key[2],change_per_decade=b[1,q]))
 pd.DataFrame(rows).to_csv(R/f'{cohort}_contrasts.tsv',sep='\t',index=False);pd.DataFrame(curves).to_csv(R/f'{cohort}_curves.tsv',sep='\t',index=False);pd.DataFrame(audit).to_csv(R/f'{cohort}_pair_audit.tsv',sep='\t',index=False);pd.DataFrame(checks).to_csv(R/f'{cohort}_linear_sensitivity.tsv',sep='\t',index=False)
 # Save compact draws for subsequent paired comparisons and QA, not the pair matrices.
 np.savez_compressed(R/f'{cohort}_bootstrap.npz',**boots,keys=np.array(keys),ages=GRID)
 print('DONE',cohort,flush=True)
if __name__=='__main__':main(sys.argv[1])
