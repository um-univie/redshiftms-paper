"""Order-independent hash of a RedshiftMS cluster CSV: the set of clusters as sets of row identifiers.
usage: canon_hash.py out.csv"""
import hashlib, sys
import pandas as pd
d = pd.read_csv(sys.argv[1], comment='#', usecols=lambda c: c in ('identifier', 'cluster'), dtype=str)
groups = sorted('\x1f'.join(sorted(g)) for g in d.groupby('cluster')['identifier'].agg(list))
print(hashlib.sha256('\x1e'.join(groups).encode()).hexdigest()[:16])
