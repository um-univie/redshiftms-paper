import pandas as pd,numpy as np,math,sys
from pathlib import Path
O=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109');N=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
B=int(sys.argv[1])
rows=[]
for name,path in [('PXD023047',O/'ablation/PXD023047'),('PXD021518',O/'audit/PXD021518'),('Astral',O/'audit/Astral'),('PXD000561',N/'audit/PXD000561')]:
    f=path/'preprocessed.csv'
    if not f.exists():f=path/'preprocessed.csv.gz'
    m=pd.read_csv(f,usecols=['charge','mass'])
    dense=W=win=0.;fb=0.;bp=0.;nb=0;cross=0
    for z,g in m.groupby('charge'):
        x=np.sort(g.mass.to_numpy());k=len(x)
        hi=np.searchsorted(x,x*(1+20e-6),side='right');W+=(hi-np.arange(k)-1).sum()
        # partitions = 20 ppm single linkage chains
        br=np.r_[0,np.nonzero(np.diff(x)>x[1:]*20e-6)[0]+1,k];n=np.diff(br).astype(float);dense+=(n*(n-1)/2).sum()
        # windowed path work if applied everywhere: per block, block x window (forward)
        win+=(n[n<=B]**2).sum()
        for s,e in zip(br[:-1],br[1:]):
            if e-s<=B:continue
            xs=x[s:e]
            for b0 in range(0,len(xs),B):
                b1=min(b0+B,len(xs));we=np.searchsorted(xs,xs[b1-1]*(1+20e-6),side='right');win+=(b1-b0)*(we-b0)
        # Falcon buckets (Falcon uses neutral mass from mz; same up to proton constant)
        bk=np.round(x/1.0005079).astype(np.int64);u,c=np.unique(bk,return_counts=True);nb+=len(u)
        nxt=np.searchsorted(bk,bk,side='right');cross+=np.clip(hi-np.maximum(nxt,np.arange(k)+1),0,None).sum()
        for c_ in c.astype(float):
            bp+=c_*(c_-1)/2
            if c_<100: fb+=c_*c_
            else:
                nl=2**math.floor(math.log2(c_/39));npb=min(math.ceil(nl/8),32);fb+=c_*(nl+npb*c_/nl)
    rows.append(dict(dataset=name,spectra=len(m),within_tol_pairs=W,dense_partition_pairs=dense,dense_over_tol=dense/W,windowed_dots=win,falcon_buckets=nb,falcon_bucket_allpairs=bp,falcon_query_dots=fb,falcon_over_dense=fb/dense,within_tol_pairs_split_by_falcon_buckets=cross))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(sys.argv[2],index=False)
