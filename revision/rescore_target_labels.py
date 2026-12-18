"""Measure annotation-correction effects without changing clustering assignments."""
from pathlib import Path
import json,hashlib,re,subprocess,os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reanalyze import score,labels as archived_labels

ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111')
OLD=Path('/scr/kaldra/muhlir/projects_old/oxidems')
PREV=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
REPO=Path(__file__).resolve().parent.parent
OUT=ROOT/'target_rescoring'
LABELS=ROOT/'target_labels_v2'
sources=[]


def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()


def read(p,**kw):
    sources.append(dict(path=str(p),sha256=digest(p)))
    return pd.read_csv(p,**kw)


def main():
    assert os.environ.get('SLURM_JOB_ID')
    OUT.mkdir(exist_ok=False)
    truth={};old={};label_counts=[]
    for ds in ['PXD023047','PXD021518']:
        truth[ds]=read(LABELS/(ds+'.csv'))
        assert not truth[ds].USI.duplicated().any()
        old[ds]=archived_labels(OLD/f'oxidems/tests/{ds}/overall_spectrum_annotations.csv')
        j=truth[ds].merge(old[ds],on='USI',validate='one_to_one',suffixes=('_new','_old'))
        assert len(j)==len(truth[ds]) and (j.PeptideSequence_new==j.PeptideSequence_old).all()
        label_counts.append(dict(dataset=ds,old_scans=len(old[ds]),target_unambiguous_scans=len(truth[ds]),
            removed_scans=len(old[ds])-len(truth[ds]),peptide_sequences=truth[ds].PeptideSequence.nunique()))
    (OUT/'label_counts.json').write_text(json.dumps(label_counts,indent=2)+'\n')
    rows=[];curves={}
    sweep=OLD/'manuscript/reproduce/results/sweep_falcon013_20260805_000821'
    msrt=OLD/'baseline-427eb43/bin/msrt_purity_from_csv'
    sources.append(dict(path=str(msrt),sha256=digest(msrt)))
    for ds,total in [('PXD023047',163927),('PXD021518',3106616)]:
        for tool,fn in [('falcon','falcon_out.csv'),('redshift','redshift_out.csv'),('redshift_exact','redshift_out_exact.csv')]:
            for eps in [.02,.05,.1,.2,.3,.5]:
                p=sweep/ds/f'eps_{eps}'/tool/fn;c=read(p,comment='#',usecols=['identifier','cluster'])
                sizes=c[c.cluster>=0].groupby('cluster').size().sort_values(ascending=False).to_numpy()
                rt=None
                if ds=='PXD021518':
                    output=subprocess.check_output([str(msrt),str(p),'.01','65'],text=True)
                    rt=float(re.search(r'weighted_purity=([\d.]+)',output).group(1))
                    if eps==.1:
                        idx=np.unique(np.geomspace(1,len(sizes),min(1500,len(sizes))).astype(int))-1
                        curves[tool]=dict(rank=(idx+1).tolist(),cumulative=(sizes.cumsum()[idx]/total).tolist())
                for version,g in [('archived',old[ds]),('target_unambiguous',truth[ds])]:
                    rows.append(dict(dataset=ds,tool=tool,epsilon=eps,label_policy=version,
                        clusters=len(sizes),proxy_purity=rt,**score(c,g,total)))
                print('Rescored',ds,tool,eps,flush=True)
    frame=pd.DataFrame(rows);frame.to_csv(OUT/'sweep_quality.csv',index=False)
    new=frame[frame.label_policy=='target_unambiguous'];floors=[]
    for (ds,tool),g in new.groupby(['dataset','tool']):
        for floor in [.95,.975,.99,.995]:
            valid=g[g.purity>=floor]
            if len(valid):floors.append(dict(purity_floor=floor,**valid.loc[valid.clustering_rate.idxmax()].to_dict()))
            else:floors.append(dict(dataset=ds,tool=tool,purity_floor=floor,status='not_reached'))
    pd.DataFrame(floors).to_csv(OUT/'matched_purity_floors.csv',index=False)
    quality=[]
    for p in sorted((PREV/'ablation/PXD023047').glob('clusters_*.csv')):
        _,mode,dim,eps=p.stem.split('_');c=read(p,comment='#',usecols=['identifier','cluster'])
        for version,g in [('archived',old['PXD023047']),('target_unambiguous',truth['PXD023047'])]:
            quality.append(dict(mode=mode,dimension=int(dim),epsilon=float(eps),label_policy=version,**score(c,g,163927)))
    pd.DataFrame(quality).to_csv(OUT/'hashing_quality.csv',index=False)
    # Quantify the change at every fixed assignment; do not choose new settings.
    key=['dataset','tool','epsilon'];both=frame.pivot(index=key,columns='label_policy',values=['purity','identity_completeness','pair_error'])
    deltas=pd.DataFrame({metric:both[metric]['target_unambiguous']-both[metric]['archived'] for metric in ['purity','identity_completeness','pair_error']})
    deltas.to_csv(OUT/'annotation_correction_deltas.csv')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    labels={'falcon':'Falcon','redshift':'RedshiftMS hashed','redshift_exact':'RedshiftMS CLI exact'}
    colors={'falcon':'#2563eb','redshift':'#c2410c','redshift_exact':'#047857'}
    fig,axes=plt.subplots(1,3,figsize=(12,3.7),constrained_layout=True)
    d=new[new.dataset=='PXD021518']
    for tool in labels:
        g=d[d.tool==tool].sort_values('epsilon');curve=curves[tool]
        axes[0].plot(curve['rank'],curve['cumulative'],label=labels[tool],color=colors[tool])
        for ax,metric in zip(axes[1:],['proxy_purity','purity']):
            ax.plot(g[metric],g.clustering_rate,marker='o',markersize=4,label=labels[tool],color=colors[tool])
    axes[0].set(xscale='log',xlabel='Cluster rank (largest first)',ylabel='Cumulative input fraction',title='PXD021518, epsilon 0.1',ylim=(0,1))
    axes[1].set(xlabel='MS-RT proxy purity',ylabel='Clustering rate',title='Within-run mass/RT consistency',ylim=(0,1),xlim=(.8,1))
    axes[2].set(xlabel='Annotated spectrum purity',ylabel='Clustering rate',title='Target-supported peptide labels',ylim=(0,1),xlim=(.9,1))
    for ax in axes:ax.legend(fontsize=7);ax.grid(alpha=.2)
    fig.savefig(REPO/'figures/revision_quality_coverage.pdf');fig.savefig(ROOT/'quality_coverage.png',dpi=150);plt.close(fig)
    si=new[(new.dataset=='PXD023047')&(new.tool=='redshift')].sort_values('epsilon')
    fig,axes=plt.subplots(1,2,figsize=(8,3),constrained_layout=True)
    axes[0].plot(si.epsilon,si.purity,'o-');axes[0].set(xlabel='Epsilon',ylabel='Annotated spectrum purity',ylim=(.97,1))
    axes[1].plot(si.epsilon,si.identity_completeness,'o-');axes[1].set(xlabel='Epsilon',ylabel='Identity completeness',ylim=(0,1))
    fig.savefig(REPO/'figures/revision_si_target_quality.pdf');plt.close(fig)
    errors=np.load(PREV/'ablation/PXD023047/cosine_errors.npz')
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for mode in ['signed','unsigned']:
        for dim in [200,800]:
            e=np.sort(errors[f'{mode}_{dim}']);axes[0].plot(e,np.linspace(0,1,len(e)),label=f'{mode}, {dim}')
    axes[0].set(xlabel='Cosine error relative to collision-free bins',ylabel='Cumulative fraction');axes[0].legend(fontsize=8)
    q=pd.DataFrame(quality);q=q[(q.epsilon==.05)&(q.label_policy=='target_unambiguous')]
    for mode,g in q.groupby('mode'):axes[1].scatter(g.identity_completeness,g.purity,label=mode)
    axes[1].set(xlabel='Identity completeness',ylabel='Target-supported spectrum purity',ylim=(min(q.purity)-.002,1));axes[1].legend()
    fig.savefig(REPO/'figures/revision_hashing_target_labels.pdf');plt.close(fig)
    # Recheck the peptide case study using corrected annotations and keep runs
    # separate: pooled retention times cannot diagnose chromatographic tailing.
    p=sweep/'PXD021518/eps_0.05/redshift/redshift_out.csv'
    c=read(p,comment='#');c=c[c.cluster>=0]
    largest=c.groupby('cluster').size().idxmax();members=c[c.cluster==largest].copy()
    members=members.merge(truth['PXD021518'],left_on='identifier',right_on='USI',how='left',validate='one_to_one')
    members['run']=members.identifier.str.split(':').str[2]
    target='DLAVEGNEIIR'.replace('I','L')
    members['target']=members.PeptideSequence.eq(target)
    stats=members.groupby('run').agg(spectra=('identifier','size'),rt_min=('retention_time','min'),rt_max=('retention_time','max'),target_labels=('target','sum'))
    stats['rt_span']=stats.rt_max-stats.rt_min
    stats.to_csv(OUT/'rubisco_by_run.csv');members.to_csv(OUT/'rubisco_members.csv',index=False)
    case=dict(cluster=int(largest),spectra=len(members),runs=len(stats),target_peptide=target,
              target_supported_scans=int(members.target.sum()),annotated_scans=int(members.PeptideSequence.notna().sum()),
              max_within_run_rt_span=float(stats.rt_span.max()),min_rt=float(members.retention_time.min()),max_rt=float(members.retention_time.max()))
    (OUT/'rubisco_summary.json').write_text(json.dumps(case,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(9,max(3,len(stats)*.25)),constrained_layout=True)
    for i,run in enumerate(stats.index):
        g=members[members.run==run]
        for flag,color in [(False,'#94a3b8'),(True,'#b91c1c')]:
            t=g[g.target==flag];ax.scatter(t.retention_time,np.full(len(t),i),s=10,color=color,alpha=.6,
                label=('Target-supported peptide' if flag else 'Other or unlabelled') if i==0 else None)
    ax.set_yticks(range(len(stats)),[f'Run {i+1}' for i in range(len(stats))]);ax.set_xlabel('Retention time (s)')
    ax.set_title('Largest PXD021518 cluster; runs shown separately');ax.legend(fontsize=8)
    fig.savefig(REPO/'figures/revision_rubisco_by_run.pdf');plt.close(fig)
    (OUT/'execution.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],script_sha256=digest(Path(__file__)),sources=sources,
        annotation_policy_sha256=digest(LABELS/'policy.json'),note='Fixed clustering assignments. No epsilon or preprocessing changes. Historical labels and corrected target-supported labels both retained.'),indent=2)+'\n')


if __name__=='__main__':main()
