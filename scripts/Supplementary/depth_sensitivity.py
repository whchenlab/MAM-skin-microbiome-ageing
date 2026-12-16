"""Read-subsampling contrasts and paired changes in the same 287 women."""
from profiles import *
from scipy.special import entr
tag='full10'
out=O
n,npairs=287,2341
m=m0.iloc[ix].reset_index(drop=True)
age=m.age.to_numpy(float);city=m.city.to_numpy();depth=m.log10_reads.to_numpy()
i,j=np.triu_indices(n,1);sel=(city[i]==city[j])&(abs(age[i]-age[j])<=5);i=i[sel];j=j[sel]
assert len(i)==npairs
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
ans=[];ref={};nn=[];qc=[]
for key,a in A.items():
 print(tag,key,n,len(i),flush=True)
 binary=a>0;rich=binary.sum(1);assert rich.min()>0
 Y1=np.c_[rich,entr(a).sum(1)]
 Y2=np.c_[1-squareform(pdist(binary,'jaccard'))[i,j],ai_pairs(clr(a,1e-5),i,j),squareform(pdist(a,'braycurtis'))[i,j]]
 qc.append([tag,key,n,len(i),*np.percentile(rich,[25,50,75]),np.median((binary&(orig[ix]>0)).sum(1)/(orig[ix]>0).sum(1))])
 models=[False,True];C=[];D=[]
 for adj in models:
  X,c=design((age[i]+age[j])/2,city[i],[abs(age[i]-age[j])]+([(depth[i]+depth[j])/2,abs(depth[i]-depth[j])] if adj else []))
  Z,b=design(age,city,[depth] if adj else [])
  C.append(c@np.linalg.pinv(X))
  y1,p1=effects(Z,b,Y1,counts);y2,p2=effects(X,c,Y2,W)
  d=np.r_[y1,y2];boot=np.c_[p1,p2];D.append((d,boot))
  if key=='full':ref[adj]=(d,boot)
  for row in zip(['Richness','Shannon','Jaccard similarity','Aitchison RMS','Bray-Curtis'],d,*np.quantile(boot,[.025,.975],axis=0),d-ref[adj][0],*np.quantile(boot-ref[adj][1],[.025,.975],axis=0)):
   ans.append([tag,key,adj,n,len(i),*row])
 co='MAM'
 H=np.array(C);rng=np.random.default_rng(20261215);null=[]
 for reps in [500,499]:
  state=binary.copy()
  for cityidx in pools:state[cityidx]=trade(state[cityidx].copy(),50*len(cityidx),int(rng.integers(1,2**30)))
  for r in range(reps):
   for cityidx in pools:state[cityidx]=trade(state[cityidx].copy(),10*len(cityidx),int(rng.integers(1,2**30)))
   sh=shuffle_positive(a,int(rng.integers(1,2**30)))
   if r%100==0:
    for cityidx in pools:assert np.array_equal(state[cityidx].sum(0),binary[cityidx].sum(0))
    assert np.array_equal(state.sum(1),rich) and np.array_equal(sh>0,binary) and np.array_equal(np.sort(sh),np.sort(a))
   null.append(H@np.column_stack([binary_pairs(np.packbits(state,axis=1),rich,i,j),ai_pairs(clr(sh,1e-5),i,j)]))
 null=np.array(null);assert len(null)==999
 s=[]
 for k,adj in enumerate(models):
  for r,metric in enumerate(['Jaccard similarity','Aitchison RMS']):
   v=null[:,k,r];obs=D[k][0][2+r];p=min(1.,2*min(1+(v>=obs).sum(),1+(v<=obs).sum())/1000)
   s.append([co,key,adj,metric,obs,v.mean(),*np.quantile(v,[.025,.975]),obs-v.mean(),p,B])
 tab=pd.DataFrame(s,columns='cohort analysis depth_adjusted metric observed null_mean null_lower null_upper excess p_two_sided draws'.split())
 tab['q_within_analysis']=multipletests(tab.p_two_sided,method='fdr_bh')[1]
 tab['subset']=tag;nn.append(tab)
df=pd.DataFrame(ans,columns='subset depth_M adjust_original women within_pairs metric delta lo hi diff_from_full diff_lo diff_hi'.split())
df.to_csv(out/'paired.tsv',index=False,sep='\t')
pd.DataFrame(qc,columns='subset depth_M women within_pairs Q1 median Q3 retained_fraction_median'.split()).to_csv(out/'richness.tsv',index=False,sep='\t')
pd.concat(nn).to_csv(out/'nulls.tsv',index=False,sep='\t')
