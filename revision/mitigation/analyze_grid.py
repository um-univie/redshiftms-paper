"""Summarise the RedshiftMS option grids against Falcon at matched purity floors.

For every dataset, configuration and purity floor, picks the epsilon (or alpha) with the highest
clustering rate among runs reaching the floor and reports its rate, identity completeness and pair
error, next to Falcon scored identically (archived sweep for PXD023047/PXD021518, falcon_large.sbatch
outputs for the 13 M-spectrum sets when present).
usage: analyze_grid.py ARTIFACT_DIR OUT_DIR
"""
import sys
from pathlib import Path
import pandas as pd

A, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
REPO = Path(__file__).resolve().parents[2]
g = pd.concat([pd.read_csv(p).assign(dataset=p.stem.split('_')[0]) for p in sorted((A / 'grid').glob('*.csv'))])
g = g.drop_duplicates(['dataset', 'config', 'epsilon'], keep='last')
g['tool'] = 'redshift'
f = pd.read_csv(REPO / 'experiments/results/revision_20261123/quality015_sweep.csv')
f = f[f.tool == 'falcon'].assign(config='falcon')
fl = A / 'falcon_scores.csv'
if fl.exists(): f = pd.concat([f, pd.read_csv(fl).assign(config='falcon', tool='falcon')])
cols = ['dataset', 'tool', 'config', 'epsilon', 'purity', 'pair_error', 'clustering_rate', 'identity_completeness']
allr = pd.concat([g[cols], f[cols]], ignore_index=True)
allr.to_csv(OUT / 'grid_all.csv', index=False)
rows = []
for (ds, cfg), d in allr.groupby(['dataset', 'config']):
    for floor in (0.99, 0.995, 0.998):
        v = d[d.purity >= floor]
        if len(v): b = v.loc[v.clustering_rate.idxmax()]; rows.append(dict(dataset=ds, config=cfg, floor=floor, **b[['epsilon', 'purity', 'pair_error', 'clustering_rate', 'identity_completeness']].to_dict()))
        else: rows.append(dict(dataset=ds, config=cfg, floor=floor))
s = pd.DataFrame(rows)
s.to_csv(OUT / 'grid_floors.csv', index=False)
for floor in (0.99, 0.995, 0.998):
    t = s[s.floor == floor].pivot(index='config', columns='dataset', values='clustering_rate')
    print(f'\nclustering rate at purity >= {floor}\n', (t * 100).round(1).sort_values(t.columns[0], ascending=False).to_string())
    t = s[s.floor == floor].pivot(index='config', columns='dataset', values='identity_completeness')
    print(f'identity completeness at purity >= {floor}\n', (t * 100).round(1).sort_values(t.columns[0], ascending=False).to_string())
