"""Score RedshiftMS 0.1.5 sweep outputs with the corrected target-supported peptide labels, next to the
archived Falcon 0.1.3 and RedshiftMS 0.1.2 outputs scored the same way (rescore_target_labels.py policy).

Inputs: archived sweep (sweep_falcon013_20260805_000821), the 0.1.5 sweep from rerun015_quality.sbatch,
target_labels_v2. Output: experiments/results/revision_20261123/quality015_*.csv and the regenerated
main-text quality figure (figures/revision_quality_coverage.pdf, previous version kept as
figures/revision_quality_coverage_v012.pdf).
usage (SLURM): rescore015.py <quality job id>
"""
from pathlib import Path
import os, re, subprocess, sys, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reanalyze import score

assert os.environ.get('SLURM_JOB_ID')
REPO = Path(__file__).resolve().parent.parent
OLD = Path('/scr/kaldra/muhlir/projects_old/oxidems')
LABELS = Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/target_labels_v2')
A = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
NEW = A / 'rerun015_quality' / sys.argv[1] / 'sweep'
OLDSWEEP = OLD / 'manuscript/reproduce/results/sweep_falcon013_20260805_000821'
MSRT = OLD / 'baseline-427eb43/bin/msrt_purity_from_csv'
R = REPO / 'experiments/results/revision_20261123'
assert (A / 'rerun015_quality' / sys.argv[1] / 'COMPLETE').exists()

TOOLS = {  # name -> (sweep root, subdir, file)
    'falcon': (OLDSWEEP, 'falcon', 'falcon_out.csv'),
    'redshift_012': (OLDSWEEP, 'redshift', 'redshift_out.csv'),
    'redshift_exact_012': (OLDSWEEP, 'redshift_exact', 'redshift_out_exact.csv'),
    'redshift_015': (NEW, 'redshift', 'redshift_out.csv'),
    'redshift_exact_015': (NEW, 'redshift_exact', 'redshift_out_exact.csv'),
}
rows, curves = [], {}
for ds, total in [('PXD023047', 163927), ('PXD021518', 3106616)]:
    truth = pd.read_csv(LABELS / f'{ds}.csv')
    assert not truth.USI.duplicated().any()
    for tool, (root, sub, fn) in TOOLS.items():
        for eps in [.02, .05, .1, .2, .3, .5]:
            p = root / ds / f'eps_{eps}' / sub / fn
            c = pd.read_csv(p, comment='#', usecols=['identifier', 'cluster'])
            sizes = c[c.cluster >= 0].groupby('cluster').size().sort_values(ascending=False).to_numpy()
            rt = None
            if ds == 'PXD021518':
                o = subprocess.check_output([str(MSRT), str(p), '.01', '65'], text=True)
                rt = float(re.search(r'weighted_purity=([\d.]+)', o).group(1))
                if eps == .1:
                    idx = np.unique(np.geomspace(1, len(sizes), min(1500, len(sizes))).astype(int)) - 1
                    curves[tool] = ((idx + 1), sizes.cumsum()[idx] / total)
            rows.append(dict(dataset=ds, tool=tool, epsilon=eps, clusters=len(sizes), proxy_purity=rt, **score(c, truth, total)))
            print(ds, tool, eps, rows[-1]['purity'], rows[-1]['clustering_rate'], flush=True)
q = pd.DataFrame(rows); q.to_csv(R / 'quality015_sweep.csv', index=False)
floors = []
for (ds, tool), g in q.groupby(['dataset', 'tool']):
    for floor in [.95, .975, .99, .995]:
        v = g[g.purity >= floor]
        floors.append(dict(purity_floor=floor, **v.loc[v.clustering_rate.idxmax()].to_dict()) if len(v)
                      else dict(dataset=ds, tool=tool, purity_floor=floor, status='not_reached'))
pd.DataFrame(floors).to_csv(R / 'quality015_matched_purity_floors.csv', index=False)

# Main-text figure: Falcon, RedshiftMS 0.1.5 hashed and CLI exact; 0.1.2 hashed as a thin reference.
fig_path = REPO / 'figures/revision_quality_coverage.pdf'
keep = REPO / 'figures/revision_quality_coverage_v012.pdf'
if not keep.exists(): shutil.copyfile(fig_path, keep)
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
style = {'falcon': ('Falcon 0.1.3', '#eb6834', '-', 's', 2),
         'redshift_015': ('RedshiftMS 0.1.5 hashed', '#2a78d6', '-', 'o', 2),
         'redshift_exact_015': ('RedshiftMS 0.1.5 CLI exact', '#1baf7a', '-', '^', 2),
         'redshift_012': ('RedshiftMS 0.1.2 hashed', '#9a9a94', '--', None, 1)}
fig, axes = plt.subplots(1, 3, figsize=(12, 3.7), constrained_layout=True)
d = q[q.dataset == 'PXD021518']
for tool, (lab, col, ls, mk, lw) in style.items():
    g = d[d.tool == tool].sort_values('epsilon'); rk, cum = curves[tool]
    axes[0].plot(rk, cum, label=lab, color=col, ls=ls, lw=lw)
    for ax, metric in zip(axes[1:], ['proxy_purity', 'purity']):
        ax.plot(g[metric], g.clustering_rate, marker=mk, markersize=4, label=lab, color=col, ls=ls, lw=lw)
axes[0].set(xscale='log', xlabel='Cluster rank (largest first)', ylabel='Cumulative input fraction', title='PXD021518, epsilon 0.1', ylim=(0, 1))
axes[1].set(xlabel='MS-RT proxy purity', ylabel='Clustering rate', title='Within-run mass/RT consistency', ylim=(0, 1), xlim=(.8, 1))
axes[2].set(xlabel='Annotated spectrum purity', ylabel='Clustering rate', title='Target-supported peptide labels', ylim=(0, 1), xlim=(.9, 1))
for ax in axes: ax.legend(fontsize=7); ax.grid(alpha=.2)
fig.savefig(fig_path); fig.savefig(R / 'quality015_coverage.png', dpi=150)
print('done')
