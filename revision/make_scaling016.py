"""PXD000561 scaling with RedshiftMS 0.1.6 (scaling016_ds4-02.sbatch) next to 0.1.5 (rerun015_ds4.sbatch)
and the historical 0.1.2 series.

Writes results/revision_20261205/scaling016_{runs,summary}.csv, figures/revision_scaling_counts.pdf
(the 0.1.5 version kept as figures/revision_scaling_counts_v015.pdf) and the LaTeX rows of the main-text
scaling table (results/revision_20261205/scaling016_table.tex).
usage: make_scaling016.py <scaling016 job id> [results subdirectory, default revision_20261205]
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
R = REPO / 'experiments/results' / (sys.argv[2] if len(sys.argv) > 2 else 'revision_20261205'); R.mkdir(parents=True, exist_ok=True)
SRC = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/scaling016') / sys.argv[1]
V015 = REPO / 'experiments/results/revision_20261123/scaling015_summary.csv'
HIST = REPO / 'experiments/results/methods_metrics/scaling_summary.csv'
assert (SRC / 'COMPLETE').exists()
runs = pd.read_csv(SRC / 'scaling_runs.csv'); shutil.copyfile(SRC / 'scaling_runs.csv', R / 'scaling016_runs.csv')
assert len(runs) == 60 and (runs.groupby('fraction').n_spectra_ingested.nunique() == 1).all()


def summarise(runs):
    rows = []
    for (f, m, lm), g in runs.groupby(['fraction', 'mode', 'lowmem']):
        r = dict(fraction=int(f), mode=m, ingestion=lm, input_spectra=int(g.n_spectra_ingested.iloc[0]), files=int(g.n_files.iloc[0]))
        n = len(g)
        for name, data in [('time_s', g.wall_seconds), ('vmrss_gib', g.peak_vmrss_kb / 1024**2), ('rssanon_gib', g.peak_rss_anon_kb / 1024**2)]:
            r[name] = data.mean(); r[name + '_ci95'] = t.ppf(.975, n - 1) * data.std(ddof=1) / np.sqrt(n)
        rows.append(r)
    return pd.DataFrame(rows)


s = summarise(runs); s.to_csv(R / 'scaling016_summary.csv', index=False)
p = pd.read_csv(V015); h = pd.read_csv(HIST)
key = ['fraction', 'mode', 'ingestion']
for other in (p, h):
    assert (s.sort_values(key).input_spectra.to_numpy() == other.sort_values(key).input_spectra.to_numpy()).all()

fig_path = REPO / 'figures/revision_scaling_counts.pdf'; keep = REPO / 'figures/revision_scaling_counts_v015.pdf'
if not keep.exists(): shutil.copyfile(fig_path, keep)
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.9), constrained_layout=True)
for mode, ing, color, ls, mk in [('approx', 'lowmem', '#2a78d6', '-', 'o'), ('approx', 'normal', '#2a78d6', '--', 's'),
                                ('exact', 'lowmem', '#eb6834', '-', 'o'), ('exact', 'normal', '#eb6834', '--', 's')]:
    lab = ('Hashed' if mode == 'approx' else 'CLI exact') + ', ' + ('low-memory' if ing == 'lowmem' else 'in memory')
    for data, alpha, lw, suffix in [(h, .2, 1, ' (0.1.2)'), (p, .45, 1.2, ' (0.1.5)'), (s, 1, 2, ' (0.1.6)')]:
        d = data[(data['mode'] == mode) & (data.ingestion == ing)].sort_values('input_spectra'); x = d.input_spectra / 1e6
        for ax, col in zip(axes, ['time_s', 'vmrss_gib']):
            ax.plot(x, d[col], marker=mk, ls=ls, color=color, alpha=alpha, lw=lw, markersize=4 if alpha == 1 else 3,
                    label=lab + suffix if alpha == 1 or ax is axes[0] else None)
            if alpha == 1: ax.fill_between(x, d[col] - d[col + '_ci95'], d[col] + d[col + '_ci95'], color=color, alpha=.12)
for ax, yl in zip(axes, ['Wall time (s)', 'Peak VmRSS (GiB)']):
    ax.set_xlabel('Input spectra (millions)'); ax.set_ylabel(yl); ax.set_ylim(bottom=0); ax.grid(alpha=.2)
    xs = sorted(s.input_spectra.unique() / 1e6); ax.set_xticks(xs, [f'{v:.2f}' for v in xs])
fig.legend(*axes[0].get_legend_handles_labels(), fontsize=7, loc='outside lower center', ncol=4, frameon=False)
fig.savefig(fig_path); fig.savefig(R / 'scaling016_counts.png', dpi=150)

tab = []
for f in sorted(s.fraction.unique()):
    a, b, c = (d[(d.fraction == f) & (d.ingestion == 'lowmem')].set_index('mode') for d in (s, p, h))
    tab.append(f"{int(a.loc['approx', 'input_spectra']):,} & {a.loc['approx', 'time_s']:.2f} & {a.loc['approx', 'vmrss_gib']:.2f} & "
               f"{a.loc['exact', 'time_s']:.2f} & {a.loc['exact', 'vmrss_gib']:.2f} & {b.loc['approx', 'time_s']:.2f} & "
               f"{b.loc['exact', 'time_s']:.2f} & {c.loc['approx', 'time_s']:.2f} & {c.loc['exact', 'time_s']:.2f} \\\\")
(R / 'scaling016_table.tex').write_text('\n'.join(tab) + '\n')
print(s.to_string()); print('\n'.join(tab))
