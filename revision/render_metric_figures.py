"""Regenerate figures from pinned scaling measurements and archived Astral output."""
from pathlib import Path
import argparse,csv,hashlib,json,re,shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import t

ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111')
REPO=Path(__file__).resolve().parent.parent
OUT=REPO/'experiments/results/methods_metrics'
OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def scaling():
    source=Path('/scr/kaldra/muhlir/projects_old/oxidems/redshiftms-paper/data/pxd000561_scaling_results.csv')
    shutil.copy2(source,OUT/'scaling_runs.csv');df=pd.read_csv(source)
    assert len(df)==60 and not df.duplicated(['fraction','mode','lowmem','rep']).any()
    assert (df.groupby('fraction').n_spectra_ingested.nunique()==1).all()
    summaries=[]
    for (fraction,mode,lowmem),g in df.groupby(['fraction','mode','lowmem']):
        assert len(g)==3
        row=dict(fraction=int(fraction),mode=mode,ingestion=lowmem,input_spectra=int(g.n_spectra_ingested.iloc[0]),files=int(g.n_files.iloc[0]))
        for name,data in [('time_s',g.wall_seconds),('vmrss_gib',g.peak_vmrss_kb/1024**2)]:
            row[name]=data.mean();row[name+'_ci95']=t.ppf(.975,2)*data.std(ddof=1)/np.sqrt(3)
        summaries.append(row)
    summary=pd.DataFrame(summaries);summary.to_csv(OUT/'scaling_summary.csv',index=False)
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.7),constrained_layout=True)
    for mode,ingestion,color,style in [('approx','lowmem','#2563eb','-'),('approx','normal','#2563eb','--'),('exact','lowmem','#b91c1c','-'),('exact','normal','#b91c1c','--')]:
        s=summary[(summary['mode']==mode)&(summary.ingestion==ingestion)].sort_values('input_spectra')
        x=s.input_spectra.to_numpy()/1e6
        label=('Hashed' if mode=='approx' else 'CLI --exact')+', '+('streaming' if ingestion=='lowmem' else 'in memory')
        for ax,col in zip(axes,['time_s','vmrss_gib']):
            y=s[col].to_numpy();ci=s[col+'_ci95'].to_numpy()
            ax.plot(x,y,'o',color=color,ls=style,label=label,markersize=4)
            ax.fill_between(x,y-ci,y+ci,color=color,alpha=.12)
            ax.set_xlabel('Input spectra (millions)');ax.set_ylim(bottom=0)
            ax.set_xticks(x,[f'{n:.2f}' for n in x]);ax.grid(alpha=.2)
    axes[0].set_ylabel('Wall time (s)');axes[1].set_ylabel('Peak VmRSS (GiB)')
    for ax,col in zip(axes,['time_s','vmrss_gib']):
        ax.set_ylim(0,float((summary[col]+summary[col+'_ci95']).max())*1.05)
    axes[0].legend(fontsize=8,loc='upper left')
    fig.savefig(REPO/'figures/revision_scaling_counts.pdf');fig.savefig(ROOT/'scaling_counts.png',dpi=150);plt.close(fig)
    (OUT/'scaling_provenance.json').write_text(json.dumps(dict(source=str(source),sha256=sha(source),rows=60,note='Historical measurements unchanged; x-axis uses recorded input counts. KiB / 1024^2 is GiB. CI is Student t with 2 df.'),indent=2)+'\n')


def astral():
    log=ROOT/'logs/astral_figure_raw.log'
    pattern=re.compile(r'eps=([\d.]+): weighted_purity=([\d.]+) n10=(\d+) n_clusters=(\d+) n_clustered=(\d+) completeness=([\d.]+) total_spectra=(\d+)')
    rows=[]
    for m in pattern.finditer(log.read_text()):
        e,p,n10,nc,n,r,total=m.groups();p=float(p);r=float(r);n=int(n);total=int(total)
        assert abs(n/total-r)<=.00005
        rows.append(dict(epsilon=float(e),proxy_purity=p,clustering_rate=n/total,printed_rate=r,
            ratio_score=r/(1-p),clustered=n,raw_input=total,clusters=int(nc),n10=int(n10)))
    rows.sort(key=lambda r:r['epsilon'])
    assert [r['epsilon'] for r in rows]==[.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.]
    assert all(r['raw_input']==3341154 for r in rows)
    assert max(rows,key=lambda r:r['ratio_score'])['epsilon']==.5
    with (OUT/'astral_sweep.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    fig=plt.figure(figsize=(7,5.7),constrained_layout=True)
    grid=fig.add_gridspec(2,2)
    axes=[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])]
    x=[r['epsilon'] for r in rows]
    for ax,col,label,color in zip(axes,['proxy_purity','clustering_rate','ratio_score'],['MS-RT proxy purity','Clustering rate','Ratio score: R / (1 − proxy purity)'],['#2563eb','#c2410c','#047857']):
        ax.plot(x,[r[col] for r in rows],marker='o',markersize=4,color=color)
        ax.set_xlabel('Epsilon');ax.set_ylabel(label);ax.axvline(.5,color='gray',lw=1,ls='--');ax.grid(alpha=.2)
    axes[0].set_ylim(.85,1);axes[1].set_ylim(0,.25);axes[2].set_ylim(0,2.5)
    axes[2].set_title('Historical selection: epsilon 0.5',fontsize=10)
    fig.savefig(REPO/'figures/revision_astral_metrics.pdf');fig.savefig(ROOT/'astral_metrics.png',dpi=150);plt.close(fig)
    (OUT/'astral_provenance.json').write_text(json.dumps(dict(log=str(log),log_sha256=sha(log),binary_sha256=sha(ROOT/'sources/astral_figures'),archived_source_commit='427eb433dbf48e89dc0ce6f623826c67b26dcdd9',note='Reproduction of existing figure, not new independent validation or timing evidence. Purity printed to 4 decimals; ratio reproduces historical printed-precision calculation; clustering rate also retained exactly from counts.'),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('figure',choices=['scaling','astral']);args=p.parse_args()
    {'scaling':scaling,'astral':astral}[args.figure]()
