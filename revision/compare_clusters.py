"""How far apart two RedshiftMS cluster CSVs are: clusters present in only one, spectra in those clusters,
clustered-spectrum counts, and the adjusted Rand index over the spectra clustered in both.
usage: compare_clusters.py a.csv b.csv"""
import sys
import pandas as pd
from sklearn.metrics import adjusted_rand_score


def load(p):
    d = pd.read_csv(p, comment='#', usecols=lambda c: c in ('identifier', 'cluster'), dtype=str)
    d = d[d.cluster != '-1']
    key = d.groupby('cluster')['identifier'].agg(lambda s: '\x1f'.join(sorted(s)))
    return d, set(key)


(da, ka), (db, kb) = load(sys.argv[1]), load(sys.argv[2])
only_a, only_b = ka - kb, kb - ka
spec = lambda ks: sum(k.count('\x1f') + 1 for k in ks)
m = da.merge(db, on='identifier', suffixes=('_a', '_b'))
print(f'clusters a={len(ka)} b={len(kb)} only_a={len(only_a)} only_b={len(only_b)}')
print(f'clustered spectra a={len(da)} b={len(db)}; in clusters only in a={spec(only_a)} only in b={spec(only_b)}')
print(f'ARI over {len(m)} spectra clustered in both: {adjusted_rand_score(m.cluster_a, m.cluster_b):.6f}')
