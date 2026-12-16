"""Identical feature sets and common-age spline contrasts; woman-bootstrap inference."""
from shared_inputs import *
from scipy.spatial.distance import pdist,squareform
rng=np.random.default_rng(20261105);rows=[];curves=[];checks=[];paired=[]
for co in data:
 d=subset(co);md=d['md'];n=len(md);age=md.age.to_numpy();city=md.city.to_numpy();i,j=np.triu_indices(n,1);ok=(city[i]==city[j])&(abs(age[i]-age[j])<=5);i=i[ok];j=j[ok]
 basis=dmatrix('bs(age, knots=(30,45,60), degree=3, lower_bound=20, upper_bound=70, include_intercept=False)',{'age':(age[i]+age[j])/2});extra=[abs(age[i]-age[j]),pd.get_dummies(city[i],drop_first=True,dtype=float).to_numpy()]
 grid=np.arange(25,61);predbase=np.asarray(build_design_matrices([basis.design_info],{'age':grid})[0]);cbase=predbase[grid==60][0]-predbase[grid==30][0]
 Y=[];keys=[]
 for layer,key,names,shared in [('Taxonomic','S','species',shared_species),('Functional','P','paths',shared_paths)]:
  ix=[list(d[names]).index(s) for s in shared]
  for scenario in ['All contributions','C. acnes excluded']:
   a=d[key][:,ix].copy()
   if scenario!='All contributions':
    if key=='S':a=a[:,np.array(shared)!='Cutibacterium_acnes']
    else:a=d['PN'][:,ix].copy()
   a=a/a.sum(1,keepdims=True)
   for metric in ['Jaccard similarity','Aitchison RMS','Bray-Curtis']:
    if metric=='Jaccard similarity':y=1-squareform(pdist(a>0,'jaccard'))[i,j]
    elif metric=='Bray-Curtis':y=squareform(pdist(a,'braycurtis'))[i,j]
    else:
     cl=clr(a,1e-5);y=ai_pairs(cl,i,j);ref=squareform(pdist(cl))[i,j]/np.sqrt(a.shape[1]);checks.append(dict(cohort=co,layer=layer,scenario=scenario,error=max(abs(y-ref))))
    Y.append(y);keys.append((layer,metric,scenario,a.shape[1]))
 Y=np.column_stack(Y);counts=np.zeros((999,n));pools=[np.flatnonzero(city==c) for c in np.unique(city)]
 for b in range(999):
  for pool in pools:counts[b]+=np.bincount(rng.choice(pool,len(pool),replace=True),minlength=n)
 W=counts[:,i]*counts[:,j]
 for spec in ['City only']+(['City + depth'] if co=='MAM' else []):
  ex=extra.copy()
  if spec=='City + depth':dep=md.log10_reads.to_numpy();ex += [(dep[i]+dep[j])/2,abs(dep[i]-dep[j])]
  X=np.column_stack([basis]+ex);c=np.r_[cbase,np.zeros(X.shape[1]-basis.shape[1])];pr=np.column_stack([predbase,np.tile(np.mean(X[:,basis.shape[1]:],axis=0),(len(grid),1))]);beta=np.linalg.lstsq(X,Y,rcond=None)[0];est=c@beta
  xx=np.einsum('ij,ik->ijk',X,X).reshape(len(i),-1);xy=np.einsum('ij,ik->ijk',X,Y).reshape(len(i),-1);boot=[];bootcur=[]
  for b in range(999):
   bb=np.linalg.lstsq((W[b]@xx).reshape(X.shape[1],-1),(W[b]@xy).reshape(X.shape[1],-1),rcond=None)[0];boot.append(c@bb);bootcur.append(pr@bb)
  boot=np.array(boot);low,high=np.quantile(boot,[.025,.975],axis=0);bl,bhig=np.quantile(bootcur,[.025,.975],axis=0);pc=pr@beta
  for k,(layer,metric,scenario,nfeat) in enumerate(keys):
   rows.append(dict(cohort=co,layer=layer,metric=metric,scenario=scenario,adjustment=spec,n=n,features=nfeat,pairs=len(i),effect=est[k],lo=low[k],hi=high[k],p=(1+sum(abs(boot[:,k]-est[k])>=abs(est[k])))/1000))
   for t,ageval in enumerate(grid):curves.append(dict(cohort=co,layer=layer,metric=metric,scenario=scenario,adjustment=spec,age=ageval,estimate=pc[t,k],lo=bl[t,k],hi=bhig[t,k]))
  for layer in ['Taxonomic','Functional']:
   for metric in ['Jaccard similarity','Aitchison RMS','Bray-Curtis']:
    k=[q for q,v in enumerate(keys) if v[:3]==(layer,metric,'All contributions')][0];l=[q for q,v in enumerate(keys) if v[:3]==(layer,metric,'C. acnes excluded')][0];delta=est[l]-est[k];v=boot[:,l]-boot[:,k];lo,hi=np.quantile(v,[.025,.975]);paired.append(dict(cohort=co,layer=layer,metric=metric,adjustment=spec,delta_excluded_minus_all=delta,lo=lo,hi=hi,p=(1+sum(abs(v-delta)>=abs(delta)))/1000))
  print(co,spec,'completed',flush=True)
r=pd.DataFrame(rows);r['family']=np.where((r.adjustment=='City only')&(r.scenario=='All contributions'),'Primary shared-feature tests','Sensitivity tests');r=pd.concat([bh(g) for _,g in r.groupby('family')]);write(r,'community_effects');write(curves,'community_curves');write(bh(pd.DataFrame(paired)),'paired_Cacnes_contrasts');write(checks,'distance_verification')
