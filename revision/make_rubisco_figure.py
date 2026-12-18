"""Retention times of the largest PXD021518 cluster, one row per acquisition run (main-text Figure 6).

Replots results/methods_metrics/rubisco_members.csv, written by rescore_target_labels.py, with the
same run order (sorted run names). Writes figures/revision_rubisco_by_run.pdf.
usage: make_rubisco_figure.py
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
members = pd.read_csv(REPO / 'revision/results/methods_metrics/rubisco_members.csv')
runs = sorted(members.run.unique())

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, ax = plt.subplots(figsize=(6.5, 6.2), constrained_layout=True)
for i, run in enumerate(runs):
    g = members[members.run == run]
    for flag, color, label in [(False, '#94a3b8', 'Other or unlabelled'), (True, '#b91c1c', 'DLAVEGNEIIR (target-supported)')]:
        t = g[g.target == flag]
        ax.scatter(t.retention_time, np.full(len(t), i), s=11, color=color, alpha=.65, lw=0, label=label if i == 0 else None)
ax.set_yticks(range(len(runs)), [str(i + 1) for i in range(len(runs))], fontsize=8)
ax.set_ylabel('Acquisition run')
ax.set_xlabel('Retention time (s)')
ax.set_ylim(-0.7, len(runs) - 0.3)
ax.legend(loc='upper left', fontsize=9, frameon=False, markerscale=1.6)
fig.savefig(REPO / 'figures/revision_rubisco_by_run.pdf')
