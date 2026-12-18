"""Readable two-row layout for the corrected purity/coverage comparison."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111')
REPO=Path(__file__).resolve().parent.parent
source=ROOT/'target_rescoring/sweep_quality.csv'
d=pd.read_csv(source);d=d[(d.label_policy=='target_unambiguous')&(d.dataset=='PXD021518')]
sweep=Path('/scr/kaldra/muhlir/projects_old/oxidems/manuscript/reproduce/results/sweep_falcon013_20260805_000821/PXD021518/eps_0.1')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig=plt.figure(figsize=(7,6.2),constrained_layout=True);grid=fig.add_gridspec(2,2)
axes=[fig.add_subplot(grid[0,:]),fig.add_subplot(grid[1,0]),fig.add_subplot(grid[1,1])]
curves={}
for tool,label,color,filename in [('falcon','Falcon','#2563eb','falcon_out.csv'),('redshift','RedshiftMS hashed','#c2410c','redshift_out.csv'),('redshift_exact','RedshiftMS CLI exact','#047857','redshift_out_exact.csv')]:
    c=pd.read_csv(sweep/tool/filename,comment='#',usecols=['cluster'])
    sizes=c[c.cluster>=0].groupby('cluster').size().sort_values(ascending=False).to_numpy()
    idx=np.unique(np.geomspace(1,len(sizes),min(1500,len(sizes))).astype(int))-1
    curves[tool]=dict(rank=(idx+1).tolist(),cumulative=(sizes.cumsum()[idx]/3106616).tolist())
    axes[0].plot(curves[tool]['rank'],curves[tool]['cumulative'],label=label,color=color)
    g=d[d.tool==tool].sort_values('epsilon')
    for ax,col in zip(axes[1:],['proxy_purity','purity']):
        assert g[col].between(0,1).all()
        ax.plot(g[col],g.clustering_rate,'o-',markersize=4,label=label,color=color)
axes[0].set(xscale='log',xlabel='Cluster rank (largest first)',ylabel='Cumulative input fraction',title='A. PXD021518, epsilon 0.1',ylim=(0,1))
axes[0].legend(fontsize=8,loc='upper left')
axes[1].set(xlabel='MS-RT proxy purity',ylabel='Clustering rate',title='B. Within-run consistency',xlim=(max(0,d.proxy_purity.min()-.02),1),ylim=(0,1))
axes[2].set(xlabel='Annotated spectrum purity',ylabel='Clustering rate',title='C. Target-supported labels',xlim=(max(0,d.purity.min()-.02),1),ylim=(0,1))
for ax in axes:ax.grid(alpha=.2)
fig.savefig(REPO/'figures/revision_quality_coverage.pdf');fig.savefig(ROOT/'quality_coverage.png',dpi=150);plt.close(fig)
(ROOT/'target_rescoring/comparison_plot_data.json').write_text(json.dumps(dict(score_csv_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),curves=curves,note='CDF display sampled at up to 1500 logarithmic ranks; all metrics use full assignments. Two-row layout preserves readable fonts at manuscript width.'),indent=2)+'\n')
