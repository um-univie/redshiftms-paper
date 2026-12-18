"""SI figure: PXD021518 quality of Falcon 0.1.3, RedshiftMS 0.1.2 and 0.1.5 (figures/si_quality_coverage_versions.pdf).

Replots the version comparison of rescore015.py from its scored sweep (quality015_sweep.csv); the
cumulative cluster-size curves are recomputed from the same clustering outputs at epsilon 0.1.
usage: make_si_quality_versions.py
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OLDSWEEP = Path('/scr/kaldra/muhlir/projects_old/oxidems/manuscript/reproduce/results/sweep_falcon013_20260805_000821')
NEW = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/rerun015_quality/229475/sweep')
TOTAL = 3106616  # input spectra of PXD021518
CURVE_POINTS = 1500
OUTPUTS = {'falcon': (OLDSWEEP, 'falcon', 'falcon_out.csv'),
           'redshift_012': (OLDSWEEP, 'redshift', 'redshift_out.csv'),
           'redshift_015': (NEW, 'redshift', 'redshift_out.csv'),
           'redshift_exact_015': (NEW, 'redshift_exact', 'redshift_out_exact.csv')}
STYLE = {'falcon': ('Falcon 0.1.3', '#eb6834', '-', 's', 2),
         'redshift_015': ('RedshiftMS 0.1.5 hashed', '#2a78d6', '-', 'o', 2),
         'redshift_exact_015': ('RedshiftMS 0.1.5 CLI exact', '#1baf7a', '-', '^', 2),
         'redshift_012': ('RedshiftMS 0.1.2 hashed', '#9a9a94', '--', None, 1)}

q = pd.read_csv(REPO / 'revision/results/revision_20261123/quality015_sweep.csv')
d = q[q.dataset == 'PXD021518']
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.0), constrained_layout=True)
for tool, (lab, col, ls, mk, lw) in STYLE.items():
    root, sub, fn = OUTPUTS[tool]
    c = pd.read_csv(root / 'PXD021518/eps_0.1' / sub / fn, comment='#', usecols=['identifier', 'cluster'])
    sizes = c[c.cluster >= 0].groupby('cluster').size().sort_values(ascending=False).to_numpy()
    idx = np.unique(np.geomspace(1, len(sizes), min(CURVE_POINTS, len(sizes))).astype(int)) - 1
    axes[0].plot(idx + 1, sizes.cumsum()[idx] / TOTAL, label=lab, color=col, ls=ls, lw=lw)
    g = d[d.tool == tool].sort_values('epsilon')
    for ax, metric in zip(axes[1:], ['proxy_purity', 'purity']):
        ax.plot(g[metric], g.clustering_rate, marker=mk, markersize=3.5, color=col, ls=ls, lw=lw)
axes[0].set(xscale='log', xlabel='Cluster rank', ylabel='Cumulative input fraction', ylim=(0, 1))
axes[1].set(xlabel='MS-RT proxy purity', ylabel='Clustering rate', ylim=(0, 1), xlim=(.6, 1))
axes[2].set(xlabel='Peptide purity', ylabel='Clustering rate', ylim=(0, 1), xlim=(.8, 1))
for ax, letter in zip(axes, 'ABC'):
    ax.set_title(letter, loc='left', fontweight='bold')
    ax.grid(alpha=.2)
fig.legend(*axes[0].get_legend_handles_labels(), loc='outside lower center', ncol=2, fontsize=8.5, frameon=False)
fig.savefig(REPO / 'figures/si_quality_coverage_versions.pdf')
