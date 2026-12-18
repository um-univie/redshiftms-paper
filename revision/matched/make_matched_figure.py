"""Figure: why exhaustive neighbour search needs complete linkage.
(a) schematic, (b) Falcon's neighbour recall by precursor bucket size (falcon_recall data),
(c, d) pair error against clustering rate at matched settings (Falcon defaults; RedshiftMS -p default with
single and complete linkage), PXD021518 and PXD000561, epsilon sweep.
Writes figures/revision_matched_linkage.pdf (+ png in results/matched_20261212).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent.parent
M = Path('/scr/kaldra/muhlir/artifacts/redshiftms-matched-20261212/quality')
REC = REPO / 'revision/results/revision_20261123'
OUT = REPO / 'revision/results/matched_20261212'; OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA, MUTED, INK, RED = '#2a78d6', '#eb6834', '#1baf7a', '#9a9a94', '#2b2b28', '#d23c3c'
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK,
                     'axes.grid': True, 'grid.color': '#e4e3df', 'grid.linewidth': 0.5, 'lines.linewidth': 1.8,
                     'lines.markersize': 4, 'legend.frameon': False, 'pdf.fonttype': 42})
SIZE_BINS = [0, 100, 1000, np.inf]
SIZE_LABELS = ['<100', '100–1,000', '≥1,000']

fig = plt.figure(figsize=(7.2, 5.0), constrained_layout=True)
gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1, 1])
ax = fig.add_subplot(gs[0, :2]); ax.set_axis_off(); ax.set_title('a', loc='left', fontweight='bold')
# two peptides (P1 left, P2 right) and one bridge spectrum between them
p1 = [(0.08, 0.55), (0.16, 0.75), (0.18, 0.38), (0.26, 0.6)]
p2 = [(0.74, 0.6), (0.82, 0.38), (0.84, 0.75), (0.92, 0.55)]
bridge = (0.5, 0.57)
def edges(pts):
    return [(a, b) for i, a in enumerate(pts) for b in pts[i + 1:]]
panels = [(0.0, 'Approximate index'), (1.05, 'Exhaustive search\nsingle linkage'), (2.1, 'Exhaustive search\ncomplete linkage')]
for k, (dx, title) in enumerate(panels):
    sx = lambda p: (dx + p[0] * 0.95, p[1])
    for a, b in edges(p1) + edges(p2):
        ax.plot(*zip(sx(a), sx(b)), color=MUTED, lw=0.8, zorder=1)
    bl, br = (p1[3], bridge), (bridge, p2[0])
    for a, b in (bl, br):
        if k == 0:
            ax.plot(*zip(sx(a), sx(b)), color=MUTED, lw=0.8, ls=(0, (2, 2)), zorder=1)
        else:
            ax.plot(*zip(sx(a), sx(b)), color=RED if k == 1 else MUTED, lw=1.4 if k == 1 else 0.8, zorder=1)
    if k == 2:
        ax.plot([dx + 0.62 * 0.95] * 2, [0.42, 0.72], color=INK, lw=1.2)
    groups = {0: [p1, p2], 1: [p1 + [bridge] + p2], 2: [p1 + [bridge], p2]}[k]
    for g, col in zip(groups, [BLUE, AQUA] if len(groups) == 2 else [RED]):
        for p in g:
            ax.scatter(*sx(p), s=34, color=col, edgecolor='white', linewidth=0.8, zorder=3)
    if k == 0:
        ax.scatter(*sx(bridge), s=34, color='white', edgecolor=INK, linewidth=0.8, zorder=3)
    ax.text(dx + 0.475, 0.12, title, ha='center', va='center', fontsize=7.5, color=INK)
ax.set_xlim(-0.05, 3.05); ax.set_ylim(0.0, 0.9)

# (b) Falcon recall by bucket size
ax = fig.add_subplot(gs[0, 2]); ax.set_title('b', loc='left', fontweight='bold')
w = 0.38
for i, (ds, col) in enumerate([('PXD023047', '#b9b8b1'), ('PXD021518', '#6f6f6a')]):
    b = pd.read_csv(REC / f'falcon_recall_buckets_{ds}.csv')
    b['size'] = pd.cut(b.n, SIZE_BINS, labels=SIZE_LABELS, right=False)
    g = b.groupby('size', observed=False)[['found_directed', 'valid_directed']].sum()
    rec = 100 * g.found_directed / g.valid_directed.replace(0, np.nan)
    ax.bar(np.arange(len(SIZE_LABELS)) + (i - 0.5) * w, rec.values, width=w - 0.04, color=col, label=ds)
ax.set_xticks(range(len(SIZE_LABELS)), SIZE_LABELS); ax.set_xlabel('precursor bucket size (spectra)')
ax.set_ylabel('neighbours found by Falcon (%)'); ax.set_ylim(0, 105)
ax.legend(fontsize=6.5, loc='upper right', handlelength=1)

# (c, d) pair error vs clustering rate
fal = pd.read_csv(M / 'falcon_default.csv')
for j, (ds, letter) in enumerate([('PXD021518', 'c'), ('PXD000561', 'd')]):
    ax = fig.add_subplot(gs[1, j])
    ax.set_title(f'{letter}  {ds}', loc='left', fontweight='bold')
    rs = pd.read_csv(M / f'{ds}_default.csv')
    series = [(fal[fal.dataset == ds], 'Falcon', ORANGE, 's'),
              (rs[rs.config == 'single'], 'RedshiftMS, single linkage', BLUE, 'o'),
              (rs[rs.config == 'complete_graph'], 'RedshiftMS, complete linkage', AQUA, 'o')]
    for d, lab, col, mk in series:
        d = d.sort_values('epsilon')
        ax.plot(100 * d.clustering_rate, 100 * d.pair_error, marker=mk, color=col, label=lab)
        e = d[d.epsilon == 0.1]
        ax.scatter(100 * e.clustering_rate, 100 * e.pair_error, s=60, facecolor='none', edgecolor=INK, linewidth=0.9, zorder=4)
    ax.set_yscale('log'); ax.set_xlabel('clustering rate (%)'); ax.set_ylabel('pair error (%)')
    if j == 0: handles = ax.get_legend_handles_labels()
fig.legend(*handles, loc='outside lower center', ncol=3, fontsize=7)
ax = fig.add_subplot(gs[1, 2]); ax.set_title('e', loc='left', fontweight='bold')
mr = pd.read_csv(REPO / 'revision/results/matched_20261212/matched_rate.csv')
dss = list(dict.fromkeys(mr.dataset))
for i, (c, col) in enumerate([('falcon', ORANGE), ('single', BLUE), ('complete_graph', AQUA)]):
    v = mr[mr.config == c].set_index('dataset').loc[dss, 'pair_error'] * 100
    ax.bar(np.arange(len(dss)) + (i - 1) * 0.27, v.values, width=0.25, color=col)
ax.set_yscale('log'); ax.set_xticks(range(len(dss)), [d.replace('PXD', '') for d in dss], rotation=30)
ax.set_ylabel('pair error at Falcon\'s rate (%)')
fig.savefig(REPO / 'figures/revision_matched_linkage.pdf'); fig.savefig(OUT / 'matched_linkage.png', dpi=200)
print('ok')
