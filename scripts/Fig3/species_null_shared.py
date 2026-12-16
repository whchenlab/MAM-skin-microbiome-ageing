"""Species-specific occupancy null; every woman richness and stratum prevalences fixed.
MAM primary strata=city x depth tertile; city-only is sensitivity. The primary SUN model uses city only.
Age statistic=partial linear probability slope per decade; null is conditional,
not a model of colonisation, fitness or absolute load.
"""
from common import *
import ctypes
co=sys.argv[1];mode=sys.argv[2];z,m,_=load(co)
other,_,_=load('SUN' if co=='MAM' else 'MAM')
shared=set(other['species'][(other['S']>0).any(0)]) & set(z['species'][(z['S']>0).any(0)])
keep=np.array([sp in shared for sp in z['species']]);z['S']=z['S'][:,keep];z['species']=z['species'][keep]
print('Shared observed species catalogue:',len(shared),flush=True)
A=(z['S']>0).astype(np.uint8);eligible=(A.sum(0)>=10)&((len(A)-A.sum(0))>=10);rng=np.random.default_rng(2026111201)
# Preserve the original within-city tertile sizes. pandas 3 changed quantile edge handling.
archive_sizes={'Beijing':[44,44,45],'Guangzhou':[44,44,44],'Hangzhou':[47,47,48],'Jinan':[26,25,26],'Xian':[36,36,37]}
assert mode in ('city','city_depth')
strata=m.city.astype(str).to_numpy().copy()
if mode=='city_depth':
 assert co=='MAM'
 for c in m.city.unique():
  ix=np.flatnonzero(m.city.eq(c));bins=np.repeat(np.arange(3), archive_sizes[c])[m.log10_reads.iloc[ix].rank(method='first').to_numpy(dtype=int)-1];strata[ix]=np.array([c+'_'+str(b) for b in bins])
D=(strata[:,None]==np.unique(strata)).astype(float);X=D
if co=='MAM':X=np.column_stack([X,m.log10_reads.to_numpy()-m.log10_reads.median()])
X=np.column_stack([X,(m.age.to_numpy()-45)/10]);beta,se,h=lpm(A.astype(float),X,X.shape[1]-1)
# Separate city slopes as a descriptive consistency check of excess over null.
Hs=[h];names=['Pooled']
for c in sorted(m.city.unique()):
 ix=np.flatnonzero(m.city.eq(c));subX=X[ix];subX=subX[:,np.any(abs(subX)>0,axis=0)];b,s,hh=lpm(A[ix].astype(float),subX,subX.shape[1]-1);v=np.zeros(len(m));v[ix]=hh;Hs.append(v);names.append(c)
H=np.array(Hs);obs=H@A.astype(float);lib=ctypes.CDLL(str(O/'curveball.so'));lib.trade.argtypes=[ctypes.POINTER(ctypes.c_ubyte),ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_uint]
def trade(a,ntrade):
 a=np.ascontiguousarray(a,dtype=np.uint8);lib.trade(a.ctypes.data_as(ctypes.POINTER(ctypes.c_ubyte)),len(a),a.shape[1],ntrade,int(rng.integers(1,2**31)));return a
pools=[np.flatnonzero(strata==s) for s in np.unique(strata)];draws=[];rich=A.sum(1);diag=[]
for chain,nrep in [(0,2500),(1,2499)]:
 state=A.copy()
 for ix in pools:state[ix]=trade(state[ix],50*len(ix))
 for b in range(nrep):
  for ix in pools:
   state[ix]=trade(state[ix],10*len(ix));assert np.array_equal(state[ix].sum(0),A[ix].sum(0))
  assert np.array_equal(state.sum(1),rich)
  draws.append(H@state.astype(float))
  if b%500==0:print(co,mode,chain,b,socket.gethostname(),flush=True)
V=np.array(draws);mu=V.mean(0);sd=V.std(0,ddof=1);p=np.minimum(1,2*np.minimum((1+(V<=obs).sum(0))/5000,(1+(V>=obs).sum(0))/5000));p[:,~eligible]=np.nan
# Non-variable conditional nulls cannot reject the exact constraints.
p[sd<1e-12]=1
p[:,~eligible]=np.nan
rows=[]
for k,sp in enumerate(z['species']):
 row=dict(cohort=co,mode=mode,species=sp,eligible=bool(eligible[k]),n_present=int(A[:,k].sum()),n=len(A),observed=beta[k],observed_se=se[k],observed_lo=beta[k]-1.96*se[k],observed_hi=beta[k]+1.96*se[k],p_age=2*norm.sf(abs(beta[k]/se[k])) if se[k]>0 and eligible[k] else np.nan,null_mean=mu[0,k],null_sd=sd[0,k],excess=beta[k]-mu[0,k],p_null=p[0,k],null_lo=np.quantile(V[:,0,k],.025),null_hi=np.quantile(V[:,0,k],.975),cities_excess_positive=int(np.sum((obs[1:,k]-mu[1:,k])>0)),cities=len(names)-1)
 rows.append(row)
d=pd.DataFrame(rows);d['q_age']=bh(d.p_age);d['q_null']=bh(d.p_null);d['p_conjunction']=np.maximum(d.p_age,d.p_null);d['q_conjunction']=bh(d.p_conjunction);d['preferential_increase']=d.observed.gt(0)&d.excess.gt(0)&d.q_conjunction.lt(.05);d['preferential_decrease']=d.observed.lt(0)&d.excess.lt(0)&d.q_conjunction.lt(.05);d.to_csv(R/f'{co}_shared_{mode}_species_null.tsv',sep='\t',index=False)
cs=[]
for c,cn in enumerate(names[1:],1):
 for k,sp in enumerate(z['species']):cs.append(dict(cohort=co,mode=mode,city=cn,species=sp,observed=obs[c,k],null_mean=mu[c,k],excess=obs[c,k]-mu[c,k],p=p[c,k]))
pd.DataFrame(cs).to_csv(R/f'{co}_shared_{mode}_city_null.tsv',sep='\t',index=False)
np.savez_compressed(R/f'{co}_shared_{mode}_null_draws.npz',draws=V,species=z['species'],cities=np.array(names));pd.DataFrame({'sample_id':m.sample_id,'stratum':strata,'age':m.age,'richness':rich}).to_csv(R/f'{co}_shared_{mode}_strata.tsv',sep='\t',index=False)
print('DONE',co,mode,'preferential increases',int(d.preferential_increase.sum()),'decreases',int(d.preferential_decrease.sum()),flush=True)
