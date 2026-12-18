"""EX04: identical sampled candidate pairs and identical clustering settings."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import sparse
from reanalyze import labels,score,OLD
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
P=ROOT/'ablation/PXD023047'
meta=pd.read_csv(P/'preprocessed.csv');assert np.array_equal(meta.id,np.arange(len(meta)))
peaks=pd.read_csv(P/'peaks.tsv',sep='\t');members=pd.read_csv(P/'partition_members.csv');parts=pd.read_csv(P/'partitions.csv')
counts=parts.n.to_numpy(dtype=np.int64);npairs=counts*(counts-1)//2;cum=np.cumsum(npairs);total=int(cum[-1])
# Uniform independent draws with replacement from all co-partition unordered pairs.
# Preserve duplicates, so every candidate has equal sampling probability.
rng=np.random.default_rng(20261109);rank=rng.integers(0,total,size=200000);part_idx=np.searchsorted(cum,rank,side='right')
offsets=np.r_[0,cum[:-1]];starts=np.r_[0,np.cumsum(counts)[:-1]];ids=members.id.to_numpy();left=np.empty(len(rank),dtype=int);right=left.copy()
for p in np.unique(part_idx):
 mask=np.flatnonzero(part_idx==p);n=counts[p];local=rank[mask]-offsets[p];i=np.arange(n-1,dtype=np.int64);rowstart=i*(2*n-i-1)//2;rr=np.searchsorted(rowstart,local,side='right')-1;cc=rr+1+local-rowstart[rr]
 left[mask]=ids[starts[p]+rr];right[mask]=ids[starts[p]+cc]
np.savez_compressed(P/'sampled_pairs.npz',left=left,right=right)

def vectors(lookup):
    t=lookup.target.to_numpy(dtype=int);sgn=lookup.sign.to_numpy(dtype=np.float32)
    x=sparse.csr_matrix((peaks.intensity.to_numpy(dtype=np.float32)*sgn[peaks.bin],(peaks.id,t[peaks.bin])),shape=(len(meta),int(t.max())+1))
    norm=np.sqrt(np.asarray(x.multiply(x).sum(axis=1)).ravel());inv=np.zeros_like(norm);np.divide(1,norm,out=inv,where=norm>0)
    return sparse.diags(inv).dot(x).tocsr()
def dots(x):
    pieces=[]
    for start in range(0,len(left),10000):
        a=left[start:start+10000];b=right[start:start+10000];pieces.append(np.asarray(x[a].multiply(x[b]).sum(axis=1)).ravel())
    return np.concatenate(pieces)
reference=dots(vectors(pd.read_csv(next(P.glob('lookup_unhashed_*.csv')))))
rows=[];errors={}
for path in sorted(P.glob('lookup_*.csv')):
    _,mode,dim=path.stem.split('_');value=dots(vectors(pd.read_csv(path)));err=value-reference;errors[f'{mode}_{dim}']=err
    for eps in [.05,.1]:
        true=reference>=1-eps;pred=value>=1-eps
        rows.append(dict(mode=mode,dimension=int(dim),epsilon=eps,pairs=len(value),candidate_pairs_total=total,mean_error=float(err.mean()),mae=float(np.abs(err).mean()),rmse=float(np.sqrt((err**2).mean())),error_q01=float(np.quantile(err,.01)),error_q50=float(np.quantile(err,.5)),error_q99=float(np.quantile(err,.99)),false_edges=int((pred&~true).sum()),missed_true_neighbors=int((~pred&true).sum()),reference_neighbors=int(true.sum()),reference_nonneighbors=int((~true).sum()),false_edge_rate=float((pred&~true).sum()/(~true).sum()),missed_neighbor_rate=float((~pred&true).sum()/true.sum()) if true.any() else np.nan))
pd.DataFrame(rows).to_csv(P/'pair_error_summary.csv',index=False);np.savez_compressed(P/'cosine_errors.npz',reference=reference,**errors)
g=labels(OLD/'oxidems/tests/PXD023047/overall_spectrum_annotations.csv');quality=[]
for p in sorted(P.glob('clusters_*.csv')):
    _,mode,dim,eps=p.stem.split('_');c=pd.read_csv(p,comment='#',usecols=['identifier','cluster']);quality.append(dict(mode=mode,dimension=int(dim),epsilon=float(eps),**score(c,g,163927)))
pd.DataFrame(quality).to_csv(P/'quality.csv',index=False)
# Regression: native signed-800 harness must reproduce instrumented archived CLI.
a=pd.read_csv(P/'clusters_signed_800_0.05.csv',comment='#');b=pd.read_csv(ROOT/'timing/redshift_t1_r1/clusters.csv',comment='#')
def canonical(d):return set(frozenset(x.identifier) for _,x in d.groupby('cluster'))
assert canonical(a)==canonical(b),'Archived native and harness assignments differ'
# The collision-free control must have zero pair error.
u=pd.DataFrame(rows);assert (u[u['mode']=='unhashed'].mae==0).all()
(P/'checks.json').write_text(json.dumps({'signed_800_matches_archived_cli':True,'collision_free_control_zero_error':True,'pairs':len(left),'sampling':'uniform with replacement over co-partition pairs','seed':20261109,'candidate_generation':'dense all pairs within identical charge/mass chain partitions; ANN disabled','reference':'collision-free binned cosine, not sliding-tolerance peak matching'},indent=2))
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for mode in ['signed','unsigned']:
 for dim in [200,800]:
    e=np.sort(errors[f'{mode}_{dim}']);axes[0].plot(e,np.linspace(0,1,len(e)),label=f'{mode}, {dim}')
axes[0].set(xlabel='Cosine error relative to collision-free bins',ylabel='Cumulative fraction');axes[0].legend(fontsize=8)
q=pd.DataFrame(quality);q=q[q.epsilon==.05]
for mode,gq in q.groupby('mode'):axes[1].scatter(gq.identity_completeness,gq.purity,label=mode)
axes[1].set(xlabel='Identity completeness',ylabel='Annotated spectrum purity',ylim=(min(q.purity)-.002,1));axes[1].legend()
fig.savefig(P/'hashing_ablation.pdf');plt.close(fig)
print(pd.DataFrame(quality).to_string(index=False))
