"""Complete linkage (RedshiftMS 0.1.6 presets) against single linkage and Falcon.

Reads the scored grids (analyze_grid.py -> grid_all.csv, grid_floors.csv) and the Astral water-half
grid, and writes
  figures/revision_complete_linkage.pdf   purity against raw-input clustering rate, one panel per dataset
  revision/results/revision_20261127/mitigation/linkage_floors_table.tex   rows of the matched-floor table
  revision/results/revision_20261127/mitigation/linkage_preset_table.tex   rows of the proteomics preset table
usage: make_linkage_figure.py ARTIFACT_DIR
"""
import sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

A = Path(sys.argv[1])
REPO = Path(__file__).resolve().parents[2]
R = REPO / 'revision/results/revision_20261127/mitigation'
g = pd.read_csv(R / 'grid_all.csv').drop_duplicates(['dataset', 'config', 'epsilon'], keep='last')
fl = pd.read_csv(R / 'grid_floors.csv')
DS = [('PXD023047', 'PXD023047 (0.16 M)'), ('PXD021518', 'PXD021518 (3.1 M)'), ('PXD000561', 'PXD000561 (13.7 M)'),
      ('PXD000865', 'PXD000865 (13.8 M, held out)'), ('PXD004452', 'PXD004452 (12.9 M, held out)')]
STYLE = {'falcon': dict(color='#eb6834', ls='-', marker='s', label='Falcon 0.1.3'),
         'base': dict(color='#2a78d6', ls='--', marker='o', alpha=.55, label='RedshiftMS single linkage'),
         'complete_graph': dict(color='#2a78d6', ls='-', marker='o', label='RedshiftMS, complete linkage')}
for c in STYLE: assert set(g[g.config == c].dataset) >= {d for d, _ in DS}, (c, set(g[g.config == c].dataset))

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(2, 3, figsize=(7.5, 5.8), constrained_layout=True)
for ax, (ds, title) in zip(axes.flat, DS):
    for cfg, st in STYLE.items():
        d = g[(g.dataset == ds) & (g.config == cfg)].sort_values('epsilon')
        ax.plot(d.clustering_rate * 100, d.purity, lw=1.6, markersize=3.5, **st)
        if cfg == 'complete_graph':
            p = d[d.epsilon == 0.3].iloc[0]
            ax.plot(p.clustering_rate * 100, p.purity, marker='*', markersize=11, color='#2a78d6', ls='none', zorder=5)
    ax.set_title(title, fontsize=9); ax.set_ylim(0.98, 1.0); ax.set_xlim(0, 100); ax.grid(alpha=.2)
    if ax in axes[:, 0]: ax.set_ylabel('Peptide purity')
ax = axes.flat[5]
w = pd.concat([pd.read_csv(p) for p in (A / 'astral_grid').glob('*_water_*.csv')])
for cfg, tool, st in [('matched', 'falcon', STYLE['falcon']), ('base', 'redshift', STYLE['base']), ('complete_graph', 'redshift', STYLE['complete_graph'])]:
    d = w[(w.tool == tool) & (w.config == cfg)].drop_duplicates('epsilon', keep='last').sort_values('epsilon')
    assert len(d) >= 5, (tool, cfg)
    ax.plot(d.clustering_rate * 100, d.compound_purity, lw=1.6, markersize=3.5, **st)
    if cfg == 'complete_graph':
        p = d[d.epsilon == 0.3].iloc[0]
        ax.plot(p.clustering_rate * 100, p.compound_purity, marker='*', markersize=11, color='#2a78d6', ls='none', zorder=5)
ax.set_title('Astral, water half', fontsize=9); ax.set_ylim(0.95, 1.0); ax.set_xlim(0, 100); ax.grid(alpha=.2)
ax.set_ylabel('Compound purity', labelpad=1)
fig.supxlabel('Clustering rate (% of input spectra)', fontsize=9)
h, l = axes.flat[0].get_legend_handles_labels()
fig.legend(h, l, loc='outside upper center', ncol=3, fontsize=8, frameon=False)
fig.savefig(REPO / 'figures/revision_complete_linkage.pdf'); fig.savefig(R / 'revision_complete_linkage.png', dpi=150)

NAME = {'falcon': 'Falcon', 'base': 'Single linkage', 'complete_graph': '0.1.6 preset'}
rows = []
for ds, _ in DS:
    for floor in (0.995, 0.998):
        cells = []
        for cfg in ('falcon', 'base', 'complete_graph'):
            r = fl[(fl.dataset == ds) & (fl.config == cfg) & (fl.floor == floor)].iloc[0]
            cells.append('--- & --- & ---' if pd.isna(r.epsilon) else
                         f'{r.clustering_rate * 100:.1f} & {r.identity_completeness * 100:.1f} & {r.pair_error * 100:.2f}')
        rows.append(f'{ds} & {floor * 100:.1f} & ' + ' & '.join(cells) + r' \\')
(R / 'linkage_floors_table.tex').write_text('\n'.join(rows) + '\n\\bottomrule\n')

prow = []
for ds in ('PXD000561', 'PXD000865', 'PXD004452'):
    for cfg, eps in [('base', 0.05)] + [('complete_graph', e) for e in (0.1, 0.2, 0.3, 0.4, 0.5)]:
        r = g[(g.dataset == ds) & (g.config == cfg) & (g.epsilon == eps)].iloc[0]
        lab = 'single (previous preset)' if cfg == 'base' else ('complete (chosen)' if eps == 0.3 else 'complete')
        prow.append(f'{ds} & {lab} & {eps:.2f} & {r.purity * 100:.2f} & {r.identity_completeness * 100:.1f} & '
                    f'{r.clustering_rate * 100:.1f} & {r.pair_error * 100:.2f} \\\\')
    prow.append(r'\midrule')
(R / 'linkage_preset_table.tex').write_text('\n'.join(prow[:-1]) + '\n\\bottomrule\n')
print('\n'.join(rows)); print('\n'.join(prow))
