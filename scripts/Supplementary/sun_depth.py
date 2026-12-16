"""Original SUN validation and its post-host depth sensitivity for the same profiles."""
from kernels import *
from scipy.stats import spearmanr
from scipy.special import entr
tag='sun';co='SUN'
z=dict(np.load(PAIR/'SUN.npz',allow_pickle=True))
m=pd.read_table(PAIR/'SUN_metadata.tsv')
n=len(m);age=m.age.to_numpy(float);city=m.city.to_numpy()
assert m.subject.nunique()==n==239 and age.min()==22 and age.max()==63
ids,counts,proc=zip(*(l.split() for l in open(DEPTH/'sun.counts')))
link=lambda x:x[:2]+str(int(x[2:]))
assert len(set(map(link,ids)))==n and list(map(link,ids))==list(map(link,m.s1_id))
reads=np.array(counts,int);assert np.all(2*reads>=np.array(proc,int))
depth=np.log10(reads)
rows=[];out=O
for ct in [*np.unique(city),'Overall']:
 mask=city==ct if ct!='Overall' else np.ones(n,bool)
 x=reads[mask];rho,p=spearmanr(x,age[mask])
 rows.append([co,ct,len(x),min(x),*np.percentile(x,[25,50,75]),max(x),rho,p])
pd.DataFrame(rows,columns='cohort city n minimum Q1 median Q3 maximum spearman_age p'.split()).to_csv(out/(co+'_pairs.tsv'),index=False,sep='\t')
print(rows[-1],flush=True)
i,j=np.triu_indices(n,1);sel=(city[i]==city[j])&(abs(age[i]-age[j])<=5);i=i[sel];j=j[sel]
assert len(i)==(9771 if co=='MAM' else 4135)
pools=[np.where(city==ct)[0] for ct in sorted(set(city))]
rng=np.random.default_rng(20261214)
counts=np.zeros((B,n))
for g in pools:counts[:,g]=rng.multinomial(len(g),np.ones(len(g))/len(g),size=B)
W=counts[:,i]*counts[:,j]
def design(t,ct,extras):
 base=dmatrix('bs(age, knots=(30,45,60), degree=3, lower_bound=20, upper_bound=70, include_intercept=False)',{'age':t})
 pred=build_design_matrices([base.design_info],{'age':[30,60]})[0]
 X=np.column_stack([base,pd.get_dummies(ct,drop_first=True,dtype=float)]+extras)
 assert np.linalg.matrix_rank(X)==X.shape[1]
 c=np.r_[pred[1]-pred[0],np.zeros(X.shape[1]-base.shape[1])]
 return X,c
def effects(X,c,Y,w):
 xx=np.einsum('ij,ik->ijk',X,X).reshape(len(X),-1)
 xy=np.einsum('ij,ik->ijk',X,Y).reshape(len(X),-1)
 k=X.shape[1];betas=[np.linalg.lstsq(a,b,rcond=None)[0] for a,b in zip((w@xx).reshape(B,k,k),(w@xy).reshape(B,k,-1))]
 return c@np.linalg.lstsq(X,Y,rcond=None)[0],np.array([c@b for b in betas])
a=z['S'];binary=a>0;rich=binary.sum(1);packed=np.packbits(binary,axis=1)
Y1=np.c_[rich,entr(a).sum(1)]
Y2=[];names=[]
def layer(a,desc):
 assert np.all(a.sum(1)>0)
 x=clr(a,1e-5);v=ai_pairs(x,i,j)
 assert np.allclose(v,squareform(pdist(x))[i,j]/np.sqrt(a.shape[1]))
 Y2.extend([1-squareform(pdist(a>0,'jaccard'))[i,j],v,squareform(pdist(a,'braycurtis'))[i,j]])
 names.extend([(desc,a.shape[1],var) for var in ('Jaccard similarity','Aitchison RMS','Bray-Curtis')])
layer(a,'Species')
if co=='SUN':
 mz=dict(np.load(PAIR/'MAM.npz',allow_pickle=True))
 for key,nm,desc in [('S','species','Shared species'),('P','paths','Shared pathways')]:
  ix=np.isin(z[nm],mz[nm])
  assert ix.sum()==(334 if key=='S' else 822)
  for drop in [False,True]:
   t=z['PN' if key=='P' and drop else key][:,ix & (z[nm]!='Cutibacterium_acnes' if drop else True)]
   layer(t/t.sum(1,keepdims=True),desc+(' excluding C. acnes' if drop else ''))
Y2=np.column_stack(Y2)
models=[False] if tag=='equal' else [False,True]
C=[];results=[];D=[];designs=[]
for adj in models:
 X,c=design((age[i]+age[j])/2,city[i],[abs(age[i]-age[j])]+([(depth[i]+depth[j])/2,abs(depth[i]-depth[j])] if adj else []))
 Z,b=design(age,city,[depth] if adj else [])
 C.append(c@np.linalg.pinv(X))
 y1,p1=effects(Z,b,Y1,counts);y2,p2=effects(X,c,Y2,W)
 d=np.r_[y1,y2];boot=np.c_[p1,p2];D.append((d,boot))
 for label,delta,l,u in zip([('Species',a.shape[1],name) for name in ['Richness','Shannon']]+names,d,*np.quantile(boot,[.025,.975],axis=0)):
  results.append([co,tag,adj,n,len(i) if label[2] not in ['Richness','Shannon'] else None,*label,delta,l,u])
 print(tag,adj,d[:5],flush=True)
cols='cohort analysis depth_adjusted women pairs layer features metric delta lower upper'.split()
pd.DataFrame(results,columns=cols).to_csv(out/'sun_contrasts.tsv',index=False,sep='\t')
