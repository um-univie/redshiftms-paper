"""Main-text scaling and thread-scaling figures with RedshiftMS 0.1.6 only.

Inputs:
  results/revision_20261210/scaling016_summary.csv   PXD000561 subsets, release 0.1.6 (job 250380, ds4-02)
  results/revision_20261210/rerun016c_summary.csv    thread sweeps, release 0.1.6 (job 250379, ds4-02)
  results/revision_20261210/falcon016c_summary.csv   Falcon 0.1.3 and RedshiftMS 0.1.6 (job 250381, ds4-02)
  results/revision_20261123/ds4_scaling_times.csv    Falcon 0.1.3 thread sweep, PXD023047 (ds4-01)
Outputs: figures/revision_scaling_counts.pdf, figures/revision_thread_scaling.pdf
The three-version figures are kept as figures/si_{scaling,thread_scaling}_versions.pdf.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FuncFormatter, NullFormatter

REPO = Path(__file__).resolve().parent.parent
R = REPO / 'experiments/results'
BLUE, ORANGE, MUTED, INK = '#2a78d6', '#eb6834', '#9a9a94', '#2b2b28'
FMT = FuncFormatter(lambda v, _: f'{v:g}')

# ---------- PXD000561 scaling, 0.1.6 only ----------
s = pd.read_csv(R / 'revision_20261210/scaling016_summary.csv')
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), constrained_layout=True)
for mode, ing, color, ls, mk in [('approx', 'lowmem', BLUE, '-', 'o'), ('approx', 'normal', BLUE, '--', 's'),
                                ('exact', 'lowmem', ORANGE, '-', 'o'), ('exact', 'normal', ORANGE, '--', 's')]:
    lab = ('Hashed' if mode == 'approx' else 'CLI exact') + ', ' + ('streaming' if ing == 'lowmem' else 'in memory')
    d = s[(s['mode'] == mode) & (s.ingestion == ing)].sort_values('input_spectra'); x = d.input_spectra / 1e6
    for ax, col in zip(axes, ['time_s', 'vmrss_gib']):
        ax.plot(x, d[col], marker=mk, ls=ls, color=color, lw=2, markersize=4, label=lab if ax is axes[0] else None)
        ax.fill_between(x, d[col] - d[col + '_ci95'], d[col] + d[col + '_ci95'], color=color, alpha=.12)
for ax, yl in zip(axes, ['Wall time (s)', 'Peak VmRSS (GiB)']):
    ax.set_xlabel('Input spectra (millions)'); ax.set_ylabel(yl); ax.set_ylim(bottom=0); ax.grid(alpha=.2)
    xs = sorted(s.input_spectra.unique() / 1e6); ax.set_xticks(xs, [f'{v:.2f}' for v in xs])
fig.legend(*axes[0].get_legend_handles_labels(), fontsize=8, loc='outside lower center', ncol=4, frameon=False)
fig.savefig(REPO / 'figures/revision_scaling_counts.pdf'); fig.savefig(R / 'revision_20261210/scaling016_only.png', dpi=150)
plt.close(fig)

# ---------- thread scaling, 0.1.6 ----------
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': INK,
                     'ytick.color': INK, 'axes.grid': True, 'grid.color': '#e4e3df', 'grid.linewidth': 0.5,
                     'lines.linewidth': 2, 'lines.markersize': 5, 'legend.frameon': False})
fal = pd.read_csv(R / 'revision_20261123/ds4_scaling_times.csv').query("tool == 'falcon' and dataset == 'PXD023047'")
fal = fal.groupby('threads').wall_s.median().reset_index()
rr = pd.read_csv(R / 'revision_20261210/rerun016c_summary.csv').query("binary == 'v016' and mode == 'hashed'")
fc = pd.read_csv(R / 'revision_20261210/falcon016c_summary.csv')
rs023 = rr[rr.dataset == 'PXD023047'].sort_values('threads')
rs561 = rr[rr.dataset.str.contains('frac_100')].sort_values('threads')
rs518 = fc[(fc.dataset == 'PXD021518') & (fc.tool == 'redshift016')].sort_values('threads')
f518 = fc[(fc.dataset == 'PXD021518') & (fc.tool == 'falcon')]


def tidy(ax, title, threads):
    ax.set_xscale('log', base=2); ax.set_yscale('log')
    ax.set_xticks(threads); ax.set_xticklabels([str(t) for t in threads])
    ax.yaxis.set_major_formatter(FMT); ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('threads'); ax.set_ylabel('wall time (s)'); ax.set_title(title, loc='left', fontsize=8, fontweight='bold')
    ax.legend(fontsize=7)


def label(ax, df, col, fmt, dy):
    for _, r in df.iloc[[0, -1]].iterrows():
        ax.annotate(fmt.format(r[col]), (r.threads, r[col]), textcoords='offset points', xytext=(6, dy), ha='left', fontsize=7, color=INK)


fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
ax = axes[0]
ax.plot(fal.threads, fal.wall_s, marker='s', color=ORANGE, label='Falcon')
ax.plot(rs023.threads, rs023.wall_s, marker='o', color=BLUE, label='RedshiftMS')
label(ax, fal, 'wall_s', '{:.0f} s', -3); label(ax, rs023, 'wall_s', '{:.2f} s', 2)
tidy(ax, 'a  PXD023047', [1, 2, 4, 8, 16, 40, 80]); ax.set_xlim(0.8, 200)
ax = axes[1]
ax.plot(f518.threads, f518.wall_s, marker='s', color=ORANGE, ls='none', label='Falcon')
ax.plot(rs518.threads, rs518.wall_s, marker='o', color=BLUE, label='RedshiftMS')
label(ax, f518, 'wall_s', '{:.0f} s', -3); label(ax, rs518, 'wall_s', '{:.1f} s', 2)
tidy(ax, 'b  PXD021518', [1, 40, 80]); ax.set_xlim(0.8, 200)
ax = axes[2]
th = rs561.threads.tolist(); t0 = rs561.wall_s.iloc[0]
ax.plot(th, [t0 * th[0] / t for t in th], ls=':', lw=1, color=MUTED, label='linear scaling')
ax.plot(rs561.threads, rs561.wall_s, marker='o', color=BLUE, label='RedshiftMS')
tidy(ax, 'c  PXD000561', th); ax.set_yticks([50, 100, 200])
fig.savefig(REPO / 'figures/revision_thread_scaling.pdf'); fig.savefig(R / 'revision_20261210/thread016.png', dpi=200)
print(rs023[['threads', 'wall_s']].to_string(), rs518[['threads', 'wall_s']].to_string(), rs561[['threads', 'wall_s']].to_string(), fal.to_string(), sep='\n')
