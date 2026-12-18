"""Summarize the windowed-default benchmark: timings (median over repeats) per dataset,
configuration and thread count; quality of each configuration's output with corrected
target labels (reanalyze.score); cluster-level agreement with the dense (archived) output."""
from pathlib import Path
import json, sys
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from reanalyze import score
from human_labels import read_clusters
ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
LABELS = {'PXD021518': Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/target_labels_v2/PXD021518.csv'),
          'PXD000561': ROOT / 'human_labels/PXD000561_corrected.csv'}
B = ROOT / 'window_bench'
recs = [json.loads(p.read_text()) for d in sorted(B.glob('*_*')) if (d / 'COMPLETE').exists() for p in d.glob('*/record.json')]
r = pd.DataFrame(recs)
stage_cols = [c for c in r if c.startswith('stage_')]
t = r.groupby(['dataset', 'threads', 'config'])[['wall', *stage_cols, 'max_rss_kb']].median()
t['runs'] = r.groupby(['dataset', 'threads', 'config']).size()
for (ds, th), g in t.groupby(level=[0, 1]):
    refname = 'dense' if 'dense' in g.index.get_level_values(2) else 'v013'
    dense = g.xs(refname, level=2).iloc[0]
    t.loc[g.index, 'reference'] = refname
    t.loc[g.index, 'clustering_speedup_vs_dense'] = dense.stage_clustering / g.stage_clustering
    t.loc[g.index, 'wall_speedup_vs_dense'] = dense.wall / g.wall
t.to_csv(B / 'window_bench_timing.csv')


def groups(c):
    c = c[c.cluster >= 0]
    return {frozenset(v) for v in c.groupby('cluster').identifier.agg(list).map(tuple)}


rows = []
for d in sorted(B.glob('*_*')):
    if not (d / 'COMPLETE').exists(): continue
    ds = d.name.split('_')[0]; g = pd.read_csv(LABELS[ds]); dense = None
    outs = sorted(d.glob('*/clusters.csv'))
    cfgs = {o: json.loads((o.parent / 'record.json').read_text())['config'] for o in outs}
    refname = 'dense' if 'dense' in cfgs.values() else 'v013'
    for o in sorted(outs, key=lambda p: (cfgs[p] != refname, p.parent.name)):
        cfg = cfgs[o]
        c, total = read_clusters(o); s = score(c, g, total); cl = groups(c)
        if cfg == refname: dense = cl
        rows.append(dict(dataset=ds, run=d.name, config=cfg, reference=refname, clusters=len(cl), identical_clusters_to_reference=len(cl & dense) / len(dense), **s))
q = pd.DataFrame(rows); q.to_csv(B / 'window_bench_quality.csv', index=False)
pd.set_option('display.width', 250)
print(t.to_string(float_format=lambda x: f'{x:.4g}')); print(q.to_string(float_format=lambda x: f'{x:.5g}'))
