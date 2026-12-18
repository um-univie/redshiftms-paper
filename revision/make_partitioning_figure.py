"""Schematic of single-linkage partitioning and the windowed search (main-text Figure 2).

Synthetic precursor m/z values in units of the tolerance tau: consecutive gaps are below tau,
so all spectra form one partition. Writes figures/windowed_partitioning.pdf.
usage: make_partitioning_figure.py
"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SEED = 7
N_SPECTRA = 40
GAP_RANGE = (0.15, 0.95)  # consecutive gaps as fractions of tau, all below tau
BLOCK = slice(10, 17)  # members of the illustrated block (indices into the sorted values)
TAU = 1.0
GREY, BLUE, LIGHT = '#6b7280', '#2a78d6', '#cfe0f5'

rng = np.random.default_rng(SEED)
mz = np.concatenate([[0.0], np.cumsum(rng.uniform(*GAP_RANGE, N_SPECTRA - 1))])
y = rng.uniform(-0.25, 0.25, N_SPECTRA)

plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42})
fig, (a, b) = plt.subplots(2, 1, figsize=(7.0, 3.4), sharex=True, constrained_layout=True)
for ax in (a, b):
    ax.set_ylim(-1.0, 1.0)
    ax.set_yticks([])
    for side in ('left', 'right', 'top'):
        ax.spines[side].set_visible(False)

a.plot(mz, y, color='#c4c8cf', lw=0.8, zorder=1)
a.scatter(mz, y, s=14, color=GREY, zorder=2)
a.add_patch(plt.Rectangle((mz[0] - 0.3, -0.55), mz[-1] - mz[0] + 0.6, 1.1, fill=False, ec='#d62728', ls='--', lw=1.2))
a.set_title('A  One partition from chained gaps below $\\tau$', loc='left', fontsize=9)

lo, hi = mz[BLOCK][0], mz[BLOCK][-1]
b.axvspan(lo, hi + TAU, color=LIGHT, zorder=0)
b.axvspan(lo, hi, color=BLUE, alpha=0.25, zorder=0)
in_block = np.zeros(N_SPECTRA, bool)
in_block[BLOCK] = True
b.scatter(mz[~in_block], y[~in_block], s=14, color=GREY, zorder=2)
b.scatter(mz[in_block], y[in_block], s=18, color=BLUE, ec='black', lw=0.5, zorder=3)
b.annotate('', xy=(hi + TAU, 0.75), xytext=(hi, 0.75), arrowprops=dict(arrowstyle='<->', lw=0.9))
b.text(hi + TAU / 2, 0.82, '$\\tau$', ha='center', va='bottom')
b.text((lo + hi) / 2, 0.82, 'block', ha='center', va='bottom')
b.set_title('B  Windowed search: block against block + $\\tau$', loc='left', fontsize=9)

b.set_xticks([])
b.set_xlabel('Precursor $m/z$')
b.plot([mz[-1] - TAU, mz[-1]], [-0.85, -0.85], color='black', lw=1.5)
b.text(mz[-1] - TAU / 2, -0.78, '$\\tau$', ha='center', va='bottom')
fig.savefig(REPO / 'figures/windowed_partitioning.pdf')
