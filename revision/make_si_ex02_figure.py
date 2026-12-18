"""SI figure for EX02: RedshiftMS 0.1.2 on PXD023047 at fixed input size against the CPU budget
(figures/si_ex02_cpu_budget.pdf), from results/timing_summary.csv.
usage: make_si_ex02_figure.py
"""
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
t = pd.read_csv(REPO / 'revision/results/timing_summary.csv')
r = t[t.tool == 'redshift'].sort_values('cpus')

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)
for ax, col, label in zip(axes, ['mean_seconds', 'speedup_vs_redshift_one_cpu', 'mean_gnu_peak_rss_mb'],
                          ['Wall time (s)', 'Speedup over one CPU', 'Peak RSS (MB)']):
    ax.plot(r.cpus, r[col], marker='o', markersize=4, color='#2a78d6', lw=1.6)
    ax.set_xscale('log')
    ax.set_xticks(list(r.cpus))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.minorticks_off()
    ax.set_xlabel('Logical CPUs')
    ax.set_ylabel(label)
    ax.grid(alpha=.2)
fig.savefig(REPO / 'figures/si_ex02_cpu_budget.pdf')
