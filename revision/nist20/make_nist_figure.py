"""Figure: RedshiftMS and Falcon on the NIST20 tandem library (aggregate results from the licensee).
(a) purity against identity completeness, intact precursor ions, both polarities pooled: RedshiftMS single and
    complete linkage over epsilon 0.01-0.8, Falcon 0.1.3 with matched and default filters over epsilon 0.1-0.7.
(b) share of same-compound, same-instrument pairs whose exact cosine reaches 0.9, 0.7 and 0.5, by collision-energy
    difference.
(c) median collision-energy span of each compound's largest cluster against epsilon, with the span of a random
    subset of the same size and the compounds' full span.
Writes figures/revision_nist20.pdf (+ png in revision/results/nist20_20261214).
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent.parent
R = REPO / 'revision/results/nist20_20261214'
BLUE, ORANGE, AQUA, MUTED, INK = '#2a78d6', '#eb6834', '#1baf7a', '#9a9a94', '#2b2b28'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK,
                     'axes.grid': True, 'grid.color': '#e4e3df', 'grid.linewidth': 0.5, 'lines.linewidth': 1.8,
                     'lines.markersize': 4, 'legend.frameon': False, 'pdf.fonttype': 42})
PRESET_EPS = 0.3

a = pd.read_csv(R / 'all_metrics.csv')
plain = (a.polarity == 'pooled') & (a.stratum == 'all') & (a.label_definition == 'intact') \
    & a.design_family.isin(['linkage', 'loweps']) & a['transform'].isna() & a.min_shared_peaks.isna() \
    & a.rep_min_cosine.isna() & a.min_neighbor_overlap.isna() & (a.linkage_similarity.fillna('graph') == 'graph')
curves = a[plain].dropna(subset=['linkage']).drop_duplicates(['linkage', 'epsilon']).sort_values('epsilon')
curves[['linkage', 'epsilon', 'clustering_rate', 'purity', 'identity_completeness', 'pair_error']].to_csv(
    R / 'linkage_curves_intact.csv', index=False)
b = pd.read_csv(R / 'base_metrics.csv')
b = b[(b.definition == 'intact') & (b.polarity == 'pooled') & (b.instrument == 'all')]

fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.9), constrained_layout=True)

ax = axes[0]; ax.set_title('a', loc='left', fontweight='bold')
for link, col, lab in [('single', BLUE, 'RedshiftMS, single'), ('complete', AQUA, 'RedshiftMS, complete')]:
    d = curves[curves.linkage == link]
    ax.plot(d.identity_completeness, d.purity, '-o', color=col, label=lab, markersize=2.6, zorder=3)
pre = curves[(curves.linkage == 'complete') & (curves.epsilon == PRESET_EPS)].iloc[0]
ax.scatter(pre.identity_completeness, pre.purity, s=110, facecolor='none', edgecolor=INK, linewidth=0.9, zorder=4)
for cfg, face, lab in [('matched', ORANGE, 'Falcon, matched filters'), ('defaults', 'white', 'Falcon, default filters')]:
    d = b[b.run.str.startswith(f'falcon_{cfg}_')].copy()
    d['eps'] = d.run.str.rsplit('_', n=1).str[1].astype(float); d = d.sort_values('eps')
    ax.plot(d.identity_completeness, d.purity, '-s', color=ORANGE, markerfacecolor=face, lw=1.0, label=lab, zorder=3)
ax.set_xlabel('identity completeness'); ax.set_ylabel('purity'); ax.set_xlim(0, 0.92)
ax.legend(fontsize=7.8, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=1, handlelength=1.6)

ax = axes[1]; ax.set_title('b', loc='left', fontweight='bold')
s = pd.read_csv(R / 'similarity_vs_energy.csv')
s = s[(s.definition == 'intact') & (s.polarity == 'pooled') & (s.instrument == 'all')]
order = ['0', '1-10', '11-20', '21-40', '>40']
s = s.set_index('energy_difference').loc[order]
for colname, shade, lab in [('share_cosine_ge_0_9', '#2b2b28', 'cosine ≥ 0.9'),
                            ('share_cosine_ge_0_7', '#6f6f6a', 'cosine ≥ 0.7'),
                            ('share_cosine_ge_0_5', '#b9b8b1', 'cosine ≥ 0.5')]:
    ax.plot(range(len(order)), 100 * s[colname], '-o', color=shade, label=lab, markeredgecolor='white')
ax.set_xticks(range(len(order)), ['0', '1–10', '11–20', '21–40', '>40'], rotation=35)
ax.set_xlabel('collision-energy difference'); ax.set_ylabel('same-compound pairs (%)'); ax.set_ylim(0, 103)
ax.legend(fontsize=7.8, loc='upper center', bbox_to_anchor=(0.5, -0.36), ncol=1, handlelength=1.6)

ax = axes[2]; ax.set_title('c', loc='left', fontweight='bold')
e = pd.read_csv(R / 'energy_span.csv')
e = e[(e.definition == 'intact') & (e.polarity == 'pooled') & (e.instrument == 'all') & e.run.str.startswith('rs_')
      & ~e.run.str.contains('rank')].copy()
e['linkage'] = e.run.str.split('_').str[1]; e['eps'] = e.run.str.rsplit('_', n=1).str[1].astype(float)
for link, col, lab in [('single', BLUE, 'single'), ('complete', AQUA, 'complete')]:
    d = e[e.linkage == link].sort_values('eps')
    ax.plot(d.eps, d.span_cluster_median, '-o', color=col, label=f'{lab}, largest cluster', markeredgecolor='white')
    ax.plot(d.eps, d.span_random_median, '--', color=col, lw=1.0, label=f'{lab}, random subset')
full = e.span_full_median.iloc[0]
ax.axhline(full, color=MUTED, lw=1.0, ls=':')
ax.text(0.505, full + 1.5, 'all spectra', ha='right', va='bottom', fontsize=7, color=INK)
ax.set_xlabel('ε'); ax.set_ylabel('collision-energy span (median)'); ax.set_ylim(0, 62); ax.set_xlim(0, 0.52)
ax.legend(fontsize=7.8, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=1, handlelength=1.8)

fig.savefig(REPO / 'figures/revision_nist20.pdf', bbox_inches='tight', pad_inches=0.03)
fig.savefig(R / 'nist20.png', dpi=200)
print(curves[['linkage', 'epsilon', 'purity', 'identity_completeness']].to_string(index=False))
