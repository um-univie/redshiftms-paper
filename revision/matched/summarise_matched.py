"""Matched-settings comparison of Falcon 0.1.3 (defaults) and RedshiftMS 0.1.6 (-p default = Falcon's
preprocessing and clustering settings; single linkage, and complete linkage on the graph similarities).

Inputs: quality/<DS>_default.csv (run_matched.py), quality/falcon_default.csv (score_falcon.py),
timing/<job>/times.csv (timing.sbatch). Writes results/matched_20261212/{quality_eps0.1,matched_rate,timing}.csv.
Matched rate: each RedshiftMS curve (pair error, purity, completeness against clustering rate over epsilon)
is interpolated linearly at Falcon's clustering rate at epsilon 0.1.
usage: summarise_matched.py [timing job id]
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t

M = Path('/scr/kaldra/muhlir/artifacts/redshiftms-matched-20261212')
R = Path(__file__).resolve().parent.parent / 'results/matched_20261212'; R.mkdir(parents=True, exist_ok=True)
DS = ['PXD023047', 'PXD021518', 'PXD004452', 'PXD000865', 'PXD000561']
METRICS = ['clustering_rate', 'purity', 'pair_error', 'identity_completeness', 'max_cluster', 'mixed_cluster_fraction']
EPS = 0.1

fal = pd.read_csv(M / 'quality/falcon_default.csv')
rs = pd.concat([pd.read_csv(M / f'quality/{d}_default.csv').assign(dataset=d) for d in DS])
fal = fal.assign(config='falcon')
both = pd.concat([fal, rs[rs.config.isin(['single', 'complete_graph'])]], ignore_index=True)
both[both.epsilon == EPS][['dataset', 'config'] + METRICS].to_csv(R / 'quality_eps0.1.csv', index=False)
print(both[both.epsilon == EPS][['dataset', 'config'] + METRICS[:4]].round(4).to_string(index=False))

rows = []
for d in DS:
    f = fal[(fal.dataset == d) & (fal.epsilon == EPS)]
    if f.empty: continue
    rate = f.clustering_rate.iloc[0]
    rows.append(dict(dataset=d, config='falcon', clustering_rate=rate, **{m: f[m].iloc[0] for m in ['purity', 'pair_error', 'identity_completeness']}))
    for c in ['single', 'complete_graph']:
        g = rs[(rs.dataset == d) & (rs.config == c)].sort_values('clustering_rate')
        inside = g.clustering_rate.min() <= rate <= g.clustering_rate.max()
        rows.append(dict(dataset=d, config=c, clustering_rate=rate, interpolated=inside,
                         **{m: np.interp(rate, g.clustering_rate, g[m]) if inside else np.nan for m in ['purity', 'pair_error', 'identity_completeness']}))
mr = pd.DataFrame(rows); mr.to_csv(R / 'matched_rate.csv', index=False)
print('\nat Falcon eps 0.1 clustering rate'); print(mr.round(5).to_string(index=False))

if len(sys.argv) > 1:
    tm = pd.read_csv(M / f'timing/{sys.argv[1]}/times.csv')
    tm = tm[(tm.rep > 0) | (tm.groupby(['dataset', 'tool', 'threads']).rep.transform('max') == 1)]
    s = tm.groupby(['dataset', 'tool', 'threads']).wall_s.agg(['mean', 'std', 'count']).reset_index()
    s['ci95'] = [t.ppf(.975, n - 1) * sd / np.sqrt(n) if n > 1 else np.nan for sd, n in zip(s['std'], s['count'])]
    s.to_csv(R / 'timing.csv', index=False); print('\n', s.round(3).to_string(index=False))
