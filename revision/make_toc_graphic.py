"""Table-of-contents graphic: a stack of MS/MS spectra is grouped into clusters.

Left: a stack of tandem spectra. Right: the clusters as point clouds of different sizes, with
grey points for spectra that stay unclustered. All shapes are synthetic (seeded) and only
illustrate the idea. ACS TOC size: 3.25 x 1.75 in.

Usage: uv run --no-project --with matplotlib --with numpy python experiments/make_toc_graphic.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / 'figures'
SEED = 11
WIDTH_IN, HEIGHT_IN = 3.25, 1.75
DPI = 300
INK = '#333333'
GREY = '#a6a6a6'
CARD_EDGE = '#c8c8c8'
# RedshiftMS logo colors (oxidems/redshift_logo.py): blue-to-red gradient and the word-mark red.
LOGO_GRADIENT = ['#00ccff', '#00ffff', '#aa44ff', '#ff44aa', '#ff3366', '#ff2200']
RS_RED = '#ff3366'
CMAP = LinearSegmentedColormap.from_list('redshift', LOGO_GRADIENT)
CLUSTER_STOPS = [0.0, 0.42, 0.62, 0.80, 1.0]
COLORS = [CMAP(t) for t in CLUSTER_STOPS]

# Layout in inches: one label row at the bottom, two equal content blocks and an arrow between.
LABEL_Y = 0.13
CONTENT_Y0, CONTENT_Y1 = 0.30, 1.62
LEFT_X0, LEFT_X1 = 0.10, 1.18
RIGHT_X0, RIGHT_X1 = 2.02, 3.17
ARROW_X0, ARROW_X1 = 1.34, 1.88
MID_Y = 0.5 * (CONTENT_Y0 + CONTENT_Y1)

N_CARDS = 12
PEAKS = 8
MIN_PEAK_GAP = 0.07

rng = np.random.default_rng(SEED)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig = plt.figure(figsize=(WIDTH_IN, HEIGHT_IN), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, WIDTH_IN); ax.set_ylim(0, HEIGHT_IN); ax.axis('off')


def spectrum():
    """Peak positions (0-1) with a minimum spacing and intensities with one base peak."""
    while True:
        mz = np.sort(rng.uniform(0.06, 0.94, PEAKS))
        if np.diff(mz).min() >= MIN_PEAK_GAP:
            break
    inten = rng.uniform(0.2, 0.9, PEAKS)
    inten[rng.integers(PEAKS)] = 1.0
    return mz, inten


# Left: stack of spectrum cards, each shifted up and to the right; only the front card shows its peaks.
dx, dy = 0.02, 0.075
card_w = (LEFT_X1 - LEFT_X0) - dx * (N_CARDS - 1)
card_h = (CONTENT_Y1 - CONTENT_Y0) - dy * (N_CARDS - 1)
for k in range(N_CARDS):
    x0 = LEFT_X0 + dx * (N_CARDS - 1 - k)
    y0 = CONTENT_Y0 + dy * (N_CARDS - 1 - k)
    z = 2 * k
    ax.add_patch(plt.Rectangle((x0, y0), card_w, card_h, facecolor='white', edgecolor=CARD_EDGE, lw=0.5, zorder=z))
    if k < N_CARDS - 1:
        continue
    mz, inten = spectrum()
    base = y0 + 0.03
    ax.vlines(x0 + 0.04 + mz * (card_w - 0.08), base, base + inten * (card_h - 0.07),
              color=CMAP(mz), lw=1.0, zorder=z + 1)
    ax.hlines(base, x0 + 0.03, x0 + card_w - 0.03, color=CARD_EDGE, lw=0.4, zorder=z + 1)

# Middle: arrow and tool name.
ax.annotate('', xy=(ARROW_X1, MID_Y), xytext=(ARROW_X0, MID_Y),
            arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.8, mutation_scale=10))
ax.text(0.5 * (ARROW_X0 + ARROW_X1), MID_Y + 0.09, 'RedshiftMS', ha='center', va='bottom',
        fontsize=7.5, fontweight='bold', fontstyle='italic', color=RS_RED)

# Right: clusters as point clouds of different sizes and shapes, plus unclustered spectra in grey.
w, h = RIGHT_X1 - RIGHT_X0, CONTENT_Y1 - CONTENT_Y0
centers = [(0.24, 0.70), (0.70, 0.78), (0.50, 0.40), (0.84, 0.30), (0.16, 0.20)]
sizes = [170, 120, 90, 60, 45]
spreads = [(0.085, 0.07), (0.075, 0.055), (0.06, 0.07), (0.05, 0.045), (0.045, 0.04)]
for (cx, cy), n, (sx, sy), color in zip(centers, sizes, spreads, COLORS):
    angle = rng.uniform(0, np.pi)
    rot = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    pts = rng.normal(size=(n, 2)) * [sx, sy] @ rot.T + [cx, cy]
    ax.scatter(RIGHT_X0 + pts[:, 0] * w, CONTENT_Y0 + pts[:, 1] * h, s=2.2, color=color,
               alpha=0.85, linewidths=0)
noise = rng.uniform([0.03, 0.03], [0.97, 0.97], size=(45, 2))
ax.scatter(RIGHT_X0 + noise[:, 0] * w, CONTENT_Y0 + noise[:, 1] * h, s=2.2, color=GREY, alpha=0.8, linewidths=0)

ax.text(0.5 * (LEFT_X0 + LEFT_X1), LABEL_Y, 'MS/MS spectra', ha='center', va='center', fontsize=7, color=INK)
ax.text(0.5 * (RIGHT_X0 + RIGHT_X1), LABEL_Y, 'clusters', ha='center', va='center', fontsize=7, color=INK)

for ext in ('png', 'pdf', 'tif'):
    fig.savefig(OUT / f'toc_graphic.{ext}', dpi=DPI)
