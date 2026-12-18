"""PXD000561 scaling with RedshiftMS 0.1.5 (rerun015_ds4.sbatch) next to the historical 0.1.2 series.

Writes results/revision_20261123/scaling015_{runs,summary}.csv, figures/revision_scaling_counts.pdf
(previous version kept as figures/revision_scaling_counts_v012.pdf) and the LaTeX rows of the main-text
scaling table (results/revision_20261123/scaling015_table.tex).
usage: make_scaling015.py <ds4 job id>
"""
from pathlib import Path
import shutil, sys
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
R = REPO / 'experiments/results/revision_20261123'
SRC = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/rerun015_ds4') / sys.argv[1]
HIST = REPO / 'experiments/results/methods_metrics/scaling_summary.csv'
assert (SRC / 'COMPLETE').exists()
runs = pd.read_csv(SRC / 'scaling_runs.csv'); shutil.copyfile(SRC / 'scaling_runs.csv', R / 'scaling015_runs.csv')
assert len(runs) == 60 and (runs.groupby('fraction').n_spectra_ingested.nunique() == 1).all()
rows = []
for (f, m, lm), g in runs.groupby(['fraction', 'mode', 'lowmem']):
    r = dict(fraction=int(f), mode=m, ingestion=lm, input_spectra=int(g.n_spectra_ingested.iloc[0]), files=int(g.n_files.iloc[0]))
    for name, data in [('time_s', g.wall_seconds), ('vmrss_gib', g.peak_vmrss_kb / 1024**2), ('rssanon_gib', g.peak_rss_anon_kb / 1024**2)]:
        r[name] = data.mean(); r[name + '_ci95'] = t.ppf(.975, 2) * data.std(ddof=1) / np.sqrt(3)
    rows.append(r)
s = pd.DataFrame(rows); s.to_csv(R / 'scaling015_summary.csv', index=False)
h = pd.read_csv(HIST)
assert (s.sort_values(['fraction', 'mode', 'ingestion']).input_spectra.to_numpy() == h.sort_values(['fraction', 'mode', 'ingestion']).input_spectra.to_numpy()).all()

fig_path = REPO / 'figures/revision_scaling_counts.pdf'; keep = REPO / 'figures/revision_scaling_counts_v012.pdf'
if not keep.exists(): shutil.copyfile(fig_path, keep)
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9), constrained_layout=True)
for mode, ing, color, ls, mk in [('approx', 'lowmem', '#2a78d6', '-', 'o'), ('approx', 'normal', '#2a78d6', '--', 's'),
                                ('exact', 'lowmem', '#eb6834', '-', 'o'), ('exact', 'normal', '#eb6834', '--', 's')]:
    lab = ('Hashed' if mode == 'approx' else 'CLI exact') + ', ' + ('low-memory' if ing == 'lowmem' else 'in memory')
    for data, alpha, lw, suffix in [(h, .35, 1, ' (0.1.2)'), (s, 1, 2, ' (0.1.5)')]:
        d = data[(data['mode'] == mode) & (data.ingestion == ing)].sort_values('input_spectra'); x = d.input_spectra / 1e6
        for ax, col in zip(axes, ['time_s', 'vmrss_gib']):
            ax.plot(x, d[col], marker=mk, ls=ls, color=color, alpha=alpha, lw=lw, markersize=4 if alpha == 1 else 3,
                    label=lab + suffix if alpha == 1 or ax is axes[0] else None)
            if alpha == 1: ax.fill_between(x, d[col] - d[col + '_ci95'], d[col] + d[col + '_ci95'], color=color, alpha=.12)
for ax, yl in zip(axes, ['Wall time (s)', 'Peak VmRSS (GiB)']):
    ax.set_xlabel('Input spectra (millions)'); ax.set_ylabel(yl); ax.set_ylim(bottom=0); ax.grid(alpha=.2)
    xs = sorted(s.input_spectra.unique() / 1e6); ax.set_xticks(xs, [f'{v:.2f}' for v in xs])
axes[0].legend(fontsize=7, loc='upper left', ncol=2)
fig.savefig(fig_path); fig.savefig(R / 'scaling015_counts.png', dpi=150)

tab = []
for f in sorted(s.fraction.unique()):
    a = s[(s.fraction == f) & (s.ingestion == 'lowmem')].set_index('mode'); b = h[(h.fraction == f) & (h.ingestion == 'lowmem')].set_index('mode')
    tab.append(f"{int(a.loc['approx', 'input_spectra']):,} & {a.loc['approx', 'time_s']:.2f} & {a.loc['approx', 'vmrss_gib']:.2f} & "
               f"{a.loc['exact', 'time_s']:.2f} & {a.loc['exact', 'vmrss_gib']:.2f} & {b.loc['approx', 'time_s']:.2f} & {b.loc['exact', 'time_s']:.2f} \\\\")
(R / 'scaling015_table.tex').write_text('\n'.join(tab) + '\n')
print(s.to_string()); print('\n'.join(tab))
