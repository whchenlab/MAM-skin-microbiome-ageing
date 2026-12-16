"""Reprofiled count matrices in frozen species order. Each row is an independent library."""
from kernels import *
m0=pd.read_table(PAIR/'MAM_metadata.tsv')
z=dict(np.load(PAIR/'MAM.npz',allow_pickle=True))
orig=z['S']
ids=m0.sample_id.str.removesuffix('_v202403')
assert ids.is_unique and m0.subject.is_unique and list(z['species'])==(DEPTH/'taxa.list').read_text().splitlines()
dep=np.rint(10**m0.log10_reads).astype(int)
def get(tag):
 f={'full':'full','1.5':'equal','3':'d3','5':'d5','10':'d10full'}[tag]
 d=pd.read_csv(DEPTH/(f+'.counts'),sep=' ',index_col=0,header=None)
 limit=0 if tag=='full' else int(float(tag)*1e6)
 assert d.index.is_unique and set(d.index)==set(ids[dep>=limit])
 t=d.iloc[:,1:].to_numpy()
 assert t.shape[1]==335 and np.all(t>=0) and np.all(t.sum(1)>0)
 return pd.DataFrame(t/t.sum(1,keepdims=True),index=d.index)
full=get('full').loc[ids].values
assert np.array_equal(full>0,orig>0) and np.max(abs(full-orig))<1e-7
ix=np.flatnonzero(dep>=10000000)
assert len(ix)==287
A={'full':orig[ix]}
for tag in ['1.5','3','5','10']:
 A[tag]=get(tag).loc[ids.iloc[ix]].values
