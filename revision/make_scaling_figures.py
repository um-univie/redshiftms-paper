"""Revision figures: thread scaling (Falcon vs RedshiftMS, RedshiftMS 0.1.2 vs 0.1.5 low-mem
default) and Falcon IVF complexity / kNN crossover on synthetic single buckets.

Inputs (medians over timed repeats; warm-up rep 0 dropped where the run has one):
  results/revision_20261123/ds4_scaling_times.csv        Falcon thread sweep, PXD023047, ds4-01
  results/revision_20261123/ds4_regression_times.csv     RedshiftMS 1/80 threads, PXD023047, ds4-01
  results/revision_20261123/thread_bench2_*_227973_*.csv 0.1.2-style vs 0.1.5 low-mem, ds4-01
  artifacts .../falcon_complexity/227953/t{1,80}.csv     Falcon's own IVF on synthetic buckets
  artifacts .../knn_crossover/227928/t*_k64_s1.csv       exact windowed vs IVF kNN, same buckets
Outputs: results/revision_20261123/fig_thread_scaling.{pdf,png}, fig_falcon_complexity.{pdf,png}
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FuncFormatter, NullFormatter
FMT = FuncFormatter(lambda v, _: f'{v:g}')

R = Path(__file__).parent / 'results/revision_20261123'
A = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
BLUE, ORANGE, AQUA, MUTED, INK = '#2a78d6', '#eb6834', '#1baf7a', '#9a9a94', '#2b2b28'
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK,
                     'axes.grid': True, 'grid.color': '#e4e3df', 'grid.linewidth': 0.5, 'lines.linewidth': 2,
                     'lines.markersize': 5, 'legend.frameon': False, 'pdf.fonttype': 42})


def med(df, keys, val):
    return df.groupby(keys)[val].median().reset_index()


def ideal(ax, th, t1):
    ax.plot(th, [t1 / t for t in th], ls=':', lw=1, color=MUTED, label='linear scaling')


def tidy(ax, title, threads):
    ax.set_xscale('log', base=2); ax.set_yscale('log')
    ax.set_xticks(threads); ax.set_xticklabels([str(t) for t in threads])
    ax.yaxis.set_major_formatter(FMT); ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('threads'); ax.set_ylabel('wall time (s)'); ax.set_title(title, loc='left', fontsize=8, fontweight='bold')
    ax.legend(fontsize=7)


# ---------- thread scaling ----------
fal = med(pd.read_csv(R / 'ds4_scaling_times.csv').query("tool == 'falcon'"), ['threads'], 'wall_s')
import glob
_tt = sorted(glob.glob(str(A / 'rerun015_ds4/*/table_times.csv')))[-1]   # RedshiftMS 0.1.5 thread sweep (rerun015_ds4.sbatch)
reg = med(pd.read_csv(_tt).query("dataset == 'PXD023047' and binary == 'v015' and mode == 'hashed' and rep > 0"), ['threads'], 'wall_s')
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
ax = axes[0]
ax.plot(fal.threads, fal.wall_s, marker='s', color=ORANGE, label='Falcon 0.1.3')
ax.plot(reg.threads, reg.wall_s, marker='o', color=BLUE, label='RedshiftMS 0.1.5')
for _, r in fal.iloc[[0, -1]].iterrows():
    ax.annotate(f'{r.wall_s:.0f} s', (r.threads, r.wall_s), textcoords='offset points', xytext=(6, -3), ha='left', fontsize=7, color=INK)
for _, r in reg.iloc[[0, -1]].iterrows():
    ax.annotate(f'{r.wall_s:.2f} s', (r.threads, r.wall_s), textcoords='offset points', xytext=(6, 2), ha='left', fontsize=7, color=INK)
tidy(ax, 'a  PXD023047', [1, 2, 4, 8, 16, 40, 80]); ax.set_xlim(0.8, 200)
for ax, ds, letter in [(axes[1], 'PXD021518', 'b'), (axes[2], 'PXD000561', 'c')]:
    tb = pd.read_csv(R / f'thread_bench2_{ds}_227973_times.csv').query('repeat > 0')
    tb = med(tb, ['binary', 'threads'], 'wall')
    th = sorted(tb.threads.unique())
    for b, lab, c, m, ls in [('old', 'RedshiftMS 0.1.2 ingest', AQUA, '^', '--'), ('new', 'RedshiftMS 0.1.5', BLUE, 'o', '-')]:
        s = tb[tb.binary == b]
        ax.plot(s.threads, s.wall, marker=m, ls=ls, color=c, label=lab)
    s = tb[tb.binary == 'new']; ideal(ax, th, s.wall.iloc[0] * th[0])
    tidy(ax, f'{letter}  {ds}, low-mem', th)
    if ds == 'PXD000561': ax.set_yticks([30, 50, 100, 200, 300])
fig.savefig(R / 'fig_thread_scaling.pdf'); fig.savefig(R / 'fig_thread_scaling.png', dpi=200)

# ---------- Falcon IVF complexity vs exact ----------
fc = {t: pd.read_csv(A / f'falcon_complexity/227953/t{t}.csv') for t in (1, 80)}
kx = {t: pd.read_csv(A / f'knn_crossover/227928/t{t}_k64_s1.csv') for t in (1, 80)}
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7), constrained_layout=True)
ax = axes[0]
for t, ls in [(1, '--'), (80, '-')]:
    f = fc[t][fc[t].n >= 1000]; k = kx[t]
    ax.plot(f.n, f.total_s, marker='s', ls=ls, color=ORANGE, label=f'Falcon IVF, {t} thr')
    ax.plot(k.n, k.exact_s, marker='o', ls=ls, color=BLUE, label=f'exhaustive windowed, {t} thr')
f80 = fc[80][fc[80].n >= 1000]
for _, r in f80.iloc[[2, 4, -1]].iterrows():
    ax.annotate(f'recall {r.recall:.0%}', (r.n, r.total_s), textcoords='offset points', xytext=(-4, 6), ha='right', fontsize=7, color=INK)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('spectra in one bucket / window'); ax.set_ylabel('time (s)')
ax.set_title('A  Index cost', loc='left', fontsize=8, fontweight='bold'); ax.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)
ax = axes[1]
for t, ls in [(1, '--'), (80, '-')]:
    k = kx[t]
    ax.plot(k.n, k.exact_s / k.knn_s, marker='o', ls=ls, color=BLUE, label=f'{t} thread' + ('s' if t > 1 else ''))
ax.axhline(1, color=MUTED, lw=1, ls=':'); ax.text(2e4, 1.08, 'kNN faster above line', fontsize=7, color=INK)
ax.set_xscale('log'); ax.set_yscale('log'); ax.yaxis.set_major_formatter(FMT); ax.yaxis.set_minor_formatter(NullFormatter()); ax.set_yticks([0.1, 0.2, 0.5, 1, 2]); ax.set_xlabel('spectra in one window'); ax.set_ylabel('exhaustive / IVF-kNN time')
ax.set_title('B  IVF kNN (k = 64)', loc='left', fontsize=8, fontweight='bold'); ax.legend(fontsize=7)
fig.savefig(R / 'fig_falcon_complexity.pdf'); fig.savefig(R / 'fig_falcon_complexity.png', dpi=200)
print('ok')
