"""Table-of-contents graphic: unsorted MS/MS spectra are grouped into clusters of similar spectra.

Left: a stack of unsorted tandem spectra drawn from a few underlying fragment patterns.
Right: the same spectra grouped by pattern, each cluster overlaid in one color.
The spectra are synthetic (seeded) and only illustrate the idea.
ACS TOC size: 3.25 x 1.75 in.

Usage: uv run --no-project --with matplotlib --with numpy python experiments/make_toc_graphic.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / 'figures'
SEED = 7
N_PATTERNS = 4
SPECTRA_PER_PATTERN = 5
PEAKS_PER_PATTERN = 7
MIN_PEAK_GAP = 0.08
INK = '#333333'
GREY = '#9a9a9a'
COLORS = ['#3274A1', '#E1812C', '#3A923A', '#9372B2']
RS_BLUE = '#3274A1'
WIDTH_IN, HEIGHT_IN = 3.25, 1.75
DPI = 300

rng = np.random.default_rng(SEED)
patterns = []
for _ in range(N_PATTERNS):
    while True:
        mz = np.sort(rng.uniform(0.05, 0.95, PEAKS_PER_PATTERN))
        if np.diff(mz).min() >= MIN_PEAK_GAP:
            break
    inten = rng.uniform(0.25, 1.0, PEAKS_PER_PATTERN)
    inten[rng.integers(PEAKS_PER_PATTERN)] = 1.0
    patterns.append((mz, inten))


def noisy(pattern):
    """One replicate spectrum of a pattern: jittered intensities, a dropped peak, one noise peak."""
    mz, inten = pattern
    keep = rng.random(mz.size) > 0.12
    m = mz[keep] + rng.normal(0, 0.004, keep.sum())
    i = inten[keep] * rng.uniform(0.75, 1.15, keep.sum())
    m = np.append(m, rng.uniform(0.05, 0.95))
    i = np.append(i, rng.uniform(0.05, 0.2))
    return m, i / i.max()


spectra = [(p, noisy(patterns[p])) for p in range(N_PATTERNS) for _ in range(SPECTRA_PER_PATTERN)]
order = rng.permutation(len(spectra))

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
fig = plt.figure(figsize=(WIDTH_IN, HEIGHT_IN), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, WIDTH_IN); ax.set_ylim(0, HEIGHT_IN); ax.axis('off')

# Left: shuffled stack of grey spectra, each offset up and right like a deck of cards.
left_x0, left_w, left_h = 0.10, 0.95, 0.30
for k, idx in enumerate(order[:14]):
    _, (m, i) = spectra[idx]
    x0 = left_x0 + 0.012 * k; y0 = 0.22 + 0.075 * k
    ax.add_patch(plt.Rectangle((x0, y0), left_w, left_h, facecolor='white', edgecolor='#cfcfcf', lw=0.4, zorder=k))
    ax.vlines(x0 + m * left_w, y0 + 0.02, y0 + 0.02 + i * (left_h - 0.05), color=GREY, lw=0.6, zorder=k + 0.5)
ax.text(left_x0 + 0.55, 0.08, 'millions of MS/MS spectra', ha='center', va='center', fontsize=6.5, color=INK)

# Middle: arrow with the tool name.
ax.annotate('', xy=(1.78, 0.98), xytext=(1.36, 0.98),
            arrowprops=dict(arrowstyle='-|>', color=RS_BLUE, lw=1.6, mutation_scale=9))
ax.text(1.57, 1.12, 'RedshiftMS', ha='center', va='bottom', fontsize=7.5, fontweight='bold', color=RS_BLUE)
ax.text(1.57, 0.84, 'up to 300$\\times$\nfaster than Falcon', ha='center', va='top', fontsize=5.5, color=INK, linespacing=1.1)

# Right: one panel per cluster with its spectra overlaid in the cluster color.
panel_w, panel_h = 0.62, 0.62
spots = [(1.88, 1.00), (2.56, 1.00), (1.88, 0.26), (2.56, 0.26)]
for p, (x0, y0) in enumerate(spots):
    ax.add_patch(plt.Rectangle((x0, y0), panel_w, panel_h, facecolor=COLORS[p], alpha=0.08,
                               edgecolor=COLORS[p], lw=0.6))
    for idx, (q, (m, i)) in enumerate(spectra):
        if q != p:
            continue
        ax.vlines(x0 + 0.04 + m * (panel_w - 0.08), y0 + 0.05, y0 + 0.05 + i * (panel_h - 0.12),
                  color=COLORS[p], lw=0.7, alpha=0.55)
ax.text(2.53, 0.08, 'clusters of similar spectra', ha='center', va='center', fontsize=6.5, color=INK)

for ext in ('png', 'pdf', 'tif'):
    fig.savefig(OUT / f'toc_graphic.{ext}', dpi=DPI)
