"""Post-host component of the allocation sensitivity.

Retains the original random streams, positive-value shuffler and within-city
participant resampling. Restrict this entry point to the published covariate.
"""
from profiles import *
import argparse
from numba import njit
m=m0.copy()
m['post']=m.log10_reads
hi=ix
sp=z['species']
As={'all593':orig, 'full':A['full'], **{key+'M':A[key] for key in ['1.5','3','5','10']}}
ca=list(sp).index('Cutibacterium_acnes')
dom=[int(k) for k in np.argsort(-As['full'].mean(0)) if k!=ca and As['full'][:,k].mean()>=.01]
assert len(dom)==9
modes={'free':[],'remove_CA':[],'fix_CA':[ca],'fix_other9':dom,'fix_all10':[ca]+dom,**{'fix_'+str(j):[j] for j in dom}}
def cohort(k):
 x=m if k=='all593' else m.iloc[hi].reset_index(drop=True)
 age=x.age.to_numpy(float);city=x.city.to_numpy()
 i,j=np.triu_indices(len(x),1);ok=(city[i]==city[j])&(abs(age[i]-age[j])<=5);i,j=i[ok],j[ok]
 assert len(i)==(9771 if k=='all593' else 2341)
 return x,i,j
def design(x,i,j,cov='post',exclude=None):
 age=x.age.to_numpy(float);city=x.city.to_numpy()
 b=dmatrix('bs(age,knots=(30,45,60),degree=3,lower_bound=20,upper_bound=70,include_intercept=False)',{'age':(age[i]+age[j])/2})
 p=build_design_matrices([b.design_info],{'age':[30,60]})[0]
 terms=[b,pd.get_dummies(city[i],drop_first=True,dtype=float),abs(age[i]-age[j])]
 if cov!='none':
  d=x[cov].to_numpy();terms.extend([(d[i]+d[j])/2,abs(d[i]-d[j])])
 X=np.column_stack(terms);c=np.r_[p[1]-p[0],np.zeros(X.shape[1]-p.shape[1])]
 if exclude is None:assert np.linalg.matrix_rank(X)==X.shape[1]
 return X,c
def bootstrap(x,n=999):
 rng=np.random.default_rng(20261214);B=np.zeros((n,len(x)))
 for town in sorted(x.city.unique()):
  g=np.flatnonzero(x.city.eq(town));B[:,g]=rng.multinomial(len(g),np.ones(len(g))/len(g),size=n)
 return B
def bootH(X,c,V):
 k=X.shape[1];xx=(V@np.einsum('ij,ik->ijk',X,X).reshape(len(X),-1)).reshape(len(V),k,k)
 return (np.array([np.linalg.lstsq(t,c,rcond=None)[0] for t in xx])@X.T)*V
def pnull(o,q):
 return min(1.,2*(1+min(np.count_nonzero(q>=o),np.count_nonzero(q<=o)))/(1+len(q)))
def interval(q):return np.quantile(q,[.025,.975],axis=0)
@njit(nogil=True,fastmath=True,cache=True)
def many(z,free,ix,jx,h,seeds):
 n,p=z.shape
 idx=np.zeros((n,p),np.int32);cnt=np.zeros(n,np.int32)
 for u in range(n):
  for t in range(p):
   if free[u,t]:idx[u,cnt[u]]=t;cnt[u]+=1
 out=np.zeros((len(seeds),len(h)));s=np.zeros(len(ix));ss=s.copy()
 for b in range(len(seeds)):
  a=z.copy()
  if seeds[b]>0:
   np.random.seed(seeds[b])
   for u in range(n):
    for k in range(cnt[u]-1,0,-1):
     t=np.random.randint(k+1);v,w=idx[u,k],idx[u,t];a[u,v],a[u,w]=a[u,w],a[u,v]
  for q in range(len(ix)):
   v=0.;i=ix[q];j=jx[q]
   for k in range(p):v+=(a[i,k]-a[j,k])**2
   y=np.sqrt(v/p)
   s[q]+=y;ss[q]+=v/p
   for j in range(len(h)):out[b,j]+=y*h[j,q]
 return out,s,ss
def seeds(k):
 rng=np.random.default_rng(20261104 if k=='all593' else 20261215);s=[]
 for reps in (500,499):
  rng.integers(1,2**30,size=5)
  for _ in range(reps):
   rng.integers(1,2**30,size=5)
   s.append(rng.integers(1,2**30))
 r=np.random.default_rng(2026121508)
 seen=set(s)
 while len(s)<9999:
  a=r.integers(1,2**30)
  if a not in seen:seen.add(a);s.append(a)
 assert len(set(s))==9999
 return np.array(s)

def run(keys,controls):
 rows=[];contrasts=[]
 for k in keys:
  x,i,j=cohort(k)
  X,c=design(x,i,j)
  h=c@np.linalg.pinv(X)
  w=bootstrap(x)
  H=bootH(X,c,w[:,i]*w[:,j])
  draws=seeds(k)
  for mode in controls:
   a=As[k]
   if mode=='remove_CA':
    a=np.delete(a,ca,axis=1);a=a/a.sum(1,keepdims=True)
   l=np.log(a+1e-5)
   centered=np.ascontiguousarray(l-l.mean(1,keepdims=True))
   movable=np.ascontiguousarray(a>0)
   movable[:,modes[mode]]=False
   obs,y,_=many(centered,movable,i,j,h[None,:],np.array([0]))
   v,tot,_=many(centered,movable,i,j,h[None,:],draws)
   expected=tot/len(draws)
   observed=obs[0,0]
   null=v[:,0]
   assert np.allclose(h@expected,null.mean(),atol=1e-9)
   diff=observed-null.mean()
   boot=H@(y-expected)
   if mode=='free':ref=diff;refboot=boot
   rows.append([k,len(x),mode,len(draws),observed,null.mean(),diff,*interval(null),pnull(observed,null),*interval(boot),diff-ref,*interval(boot-refboot)])
   contrasts.append([k,mode,len(x),observed,*interval(H@y),null.mean(),*interval(H@expected)])
   print(k,mode,round(diff,5),flush=True)
 df=pd.DataFrame(rows,columns='set women mode B observed expected excess random_lo random_hi p_random boot_lo boot_hi change_from_free change_lo change_hi'.split())
 df.to_csv(O/'allocation.tsv',sep='\t',index=False)
 pd.DataFrame(contrasts,columns='set mode women observed obs_lo obs_hi expected null_boot_lo null_boot_hi'.split()).to_csv(O/'observed.tsv',sep='\t',index=False)

if __name__=='__main__':
 cli=argparse.ArgumentParser(description=__doc__)
 cli.add_argument('--series',action='store_true',help='Include all four read-subsampling levels')
 cli.add_argument('--controls',action='store_true',help='Add removal and the other dominant-species controls')
 opt=cli.parse_args()
 run(list(As) if opt.series else ['all593','full'],list(modes) if opt.controls else ['free','fix_CA'])
