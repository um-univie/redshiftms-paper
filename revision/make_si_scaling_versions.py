"""SI figure: PXD000561 scaling of RedshiftMS 0.1.2, 0.1.5 and 0.1.6 (figures/si_scaling_versions.pdf).

Same data and styling as the three-version plot of make_scaling016.py, sized for the SI text width.
usage: make_si_scaling_versions.py
"""
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
R = REPO / 'revision/results'
s = pd.read_csv(R / 'revision_20261210/scaling016_summary.csv')
p = pd.read_csv(R / 'revision_20261123/scaling015_summary.csv')
h = pd.read_csv(R / 'methods_metrics/scaling_summary.csv')

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.4), constrained_layout=True)
for mode, ing, color, ls, mk in [('approx', 'lowmem', '#2a78d6', '-', 'o'), ('approx', 'normal', '#2a78d6', '--', 's'),
                                ('exact', 'lowmem', '#eb6834', '-', 'o'), ('exact', 'normal', '#eb6834', '--', 's')]:
    lab = ('Hashed' if mode == 'approx' else 'CLI exact') + ', ' + ('streaming' if ing == 'lowmem' else 'in memory')
    for data, alpha, lw, suffix in [(h, .2, 1, ' (0.1.2)'), (p, .45, 1.2, ' (0.1.5)'), (s, 1, 2, ' (0.1.6)')]:
        d = data[(data['mode'] == mode) & (data.ingestion == ing)].sort_values('input_spectra')
        x = d.input_spectra / 1e6
        for ax, col in zip(axes, ['time_s', 'vmrss_gib']):
            ax.plot(x, d[col], marker=mk, ls=ls, color=color, alpha=alpha, lw=lw, markersize=4 if alpha == 1 else 3,
                    label=lab + suffix if ax is axes[0] else None)
            if alpha == 1:
                ax.fill_between(x, d[col] - d[col + '_ci95'], d[col] + d[col + '_ci95'], color=color, alpha=.12)
for ax, yl in zip(axes, ['Wall time (s)', 'Peak VmRSS (GiB)']):
    ax.set_xlabel('Input spectra (millions)')
    ax.set_ylabel(yl)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=.2)
    xs = sorted(s.input_spectra.unique() / 1e6)
    ax.set_xticks(xs, [f'{v:.1f}' for v in xs])
fig.legend(*axes[0].get_legend_handles_labels(), fontsize=8, loc='outside lower center', ncol=3, frameon=False)
fig.savefig(REPO / 'figures/si_scaling_versions.pdf')
