"""Reanalyze archived results; never treats a plan or a proxy as measured identity."""
from pathlib import Path
import hashlib,itertools,json,re
import numpy as np
import pandas as pd
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
OLD=Path('/scr/kaldra/muhlir/projects_old/oxidems')
OUT=ROOT/'reanalysis';OUT.mkdir(exist_ok=True)
provenance=[]
def read(path,**kw):
    path=Path(path);provenance.append({'path':str(path),'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    return pd.read_csv(path,**kw)

def labels(path):
    g=read(path);g=g[g['MS-GF:QValue']<=.01].copy() if 'MS-GF:QValue' in g else g
    # Preserve the archived evaluator's isoleucine/leucine equivalence.
    g['PeptideSequence']=g.PeptideSequence.str.replace('I','L',regex=False)
    assert (g.groupby('USI').PeptideSequence.nunique()<=1).all(),'Conflicting peptide labels'
    return g[['USI','PeptideSequence']].drop_duplicates('USI')

def identity_table(path):
    """Per labelled spectrum: peptide+charge group, peptide+charge+precursor-mass group and
    the second peptides whose own fragment ions it carries. Written by OxideMS
    `examples/cluster_rules_eval.rs`; spectra the preprocessing dropped are absent."""
    t=read(path,dtype={'second_peptides':str});t['second_peptides']=t.second_peptides.fillna('')
    assert not t.USI.duplicated().any(),'Duplicate identity rows'
    return t[['USI','charge_group','mass_group','second_peptides']]

def _purity_pairs(j):
    counts=j.groupby(['cluster','PeptideSequence']).size()
    cluster_n=j.groupby('cluster').size();pair_total=(cluster_n*(cluster_n-1)/2).sum();pair_correct=(counts*(counts-1)/2).sum()
    return counts,counts.groupby(level=0).max().sum(),pair_total,pair_correct

def _completeness(j,g,key):
    full=g.groupby(key).size();full=full[full>=2]
    return j.groupby(['cluster',key]).size().groupby(level=1).max().reindex(full.index,fill_value=0).sum()/full.sum()

def score(c,g,total,identity=None):
    assert not c.identifier.duplicated().any(),'Duplicate spectrum keys'
    if identity is not None:g=g.merge(identity,on='USI',how='left',validate='one_to_one')
    c=c[c.cluster>=0];j=c.merge(g,left_on='identifier',right_on='USI',validate='one_to_one')
    counts,majority,pair_total,pair_correct=_purity_pairs(j)
    # Only real multi-member output clusters qualify; annotated singleton members
    # can contribute one recovered identity spectrum, matching manuscript definition.
    r=dict(purity=majority/len(j) if len(j) else np.nan,identity_completeness=_completeness(j,g,'PeptideSequence'),clustering_rate=len(c)/total,annotated_coverage=len(j)/len(g),pair_error=1-pair_correct/pair_total if pair_total else np.nan,annotated_clustered=len(j),clustered=len(c),raw_total=total)
    if identity is None:return r
    # Spectra are compared only within one charge state and precursor tolerance, so
    # completeness is also reported against identities a method could in principle recover.
    r['identity_completeness_charge']=_completeness(j,g,'charge_group');r['identity_completeness_mass']=_completeness(j,g,'mass_group')
    flagged=j.second_peptides.fillna('')!='';clean=j[~flagged];_,m,pt,pc=_purity_pairs(clean)
    r['flagged_clustered']=int(flagged.sum());r['purity_unflagged']=m/len(clean) if len(clean) else np.nan;r['pair_error_unflagged']=1-pc/pt if pt else np.nan
    # A differently labelled pair is allowed when one spectrum carries the other's peptide
    # as a second peptide; a pair qualifying from both sides is counted once.
    allowed=0
    if flagged.any():
        s=j.loc[flagged,['cluster','PeptideSequence','second_peptides']].copy();s['second']=s.second_peptides.str.split(';');s=s.explode('second')
        carries=s.groupby(['cluster','PeptideSequence','second']).size();cl,own,second=(carries.index.get_level_values(i) for i in range(3))
        allowed=(carries.to_numpy()*counts.reindex(pd.MultiIndex.from_arrays([cl,second]),fill_value=0).to_numpy()).sum()
        both=carries.to_numpy()*carries.reindex(pd.MultiIndex.from_arrays([cl,second,own]),fill_value=0).to_numpy()
        allowed-=both[np.asarray(own<second)].sum()
    r['pair_error_second_allowed']=1-(pair_correct+allowed)/pair_total if pair_total else np.nan
    return r

def matched():
    sweep=OLD/'manuscript/reproduce/results/sweep_falcon013_20260805_000821'
    rows=[]
    for ds,total in [('PXD023047',163927),('PXD021518',3106616)]:
        g=labels(OLD/f'oxidems/tests/{ds}/overall_spectrum_annotations.csv')
        for tool,fn in [('falcon','falcon_out.csv'),('redshift','redshift_out.csv'),('redshift_exact','redshift_out_exact.csv')]:
            for eps in [.02,.05,.1,.2,.3,.5]:
                p=sweep/ds/f'eps_{eps}'/tool/fn
                if not p.exists():continue
                c=read(p,comment='#',usecols=['identifier','cluster']);rows.append(dict(dataset=ds,tool=tool,epsilon=eps,**score(c,g,total)));print('Scored',ds,tool,eps,flush=True)
    frame=pd.DataFrame(rows);frame.to_csv(OUT/'matched_quality_points.csv',index=False)
    # Avoid fabricated interpolation: maximum observed coverage meeting common purity floors.
    controls=[]
    for ds,df in frame.groupby('dataset'):
        for floor in [.95,.975,.99,.995]:
            for tool,tt in df.groupby('tool'):
                ok=tt[tt.purity>=floor]
                if ok.empty:controls.append(dict(dataset=ds,purity_floor=floor,tool=tool,status='not_reached'));continue
                r=ok.loc[ok.clustering_rate.idxmax()].to_dict();controls.append(dict(purity_floor=floor,status='observed_at_or_above_floor',**r))
    pd.DataFrame(controls).to_csv(OUT/'matched_purity_floors.csv',index=False)
    # GNPS domain intersection check; no extrapolation when domains do not overlap.
    grows=[]
    for tool in ['falcon','redshift']:
        for p in (OLD/f'redshiftms-paper/data/gnps_metrics/{tool}').glob('*.csv'):grows.append(read(p))
    gnps=pd.concat(grows,ignore_index=True);gnps.to_csv(OUT/'gnps_existing_points.csv',index=False)
    ranges=gnps.groupby('tool').agg(purity_min=('weighted_purity','min'),purity_max=('weighted_purity','max'),completeness_min=('weighted_completeness','min'),completeness_max=('weighted_completeness','max'))
    ranges.to_csv(OUT/'gnps_domains.csv')

def stability():
    # These exact 18 rows generate the six-epsilon manuscript table.
    d=read(OLD/'redshiftms-paper/data/epsilon_sweep_results.csv')
    ratios=[]
    for ds,g in d.groupby('accession'):
        a=g.set_index('epsilon');ratios.append(dict(dataset=ds,purity_eps005=a.loc[.05,'purity'],purity_eps03=a.loc[.3,'purity'],error_ratio=(1-a.loc[.3,'purity'])/(1-a.loc[.05,'purity'])))
    pd.DataFrame(ratios).to_csv(OUT/'unrounded_error_ratios.csv',index=False)
    rows=[]
    # Deterministic perturbation bounds, not a bootstrap/CI: independent +/- delta
    # purity changes per candidate; record whether the winner is guaranteed stable.
    for ds,g in d.groupby('accession'):
        g=g.copy();g['ratio']=g.completeness/(1-g.purity);winner=g.loc[g.ratio.idxmax()]
        for delta in [0.,.0001,.0005,.001,.002]:
            low=g.completeness/(1-np.maximum(0,g.purity-delta))
            high=g.completeness/np.maximum(0,1-np.minimum(1,g.purity+delta))
            rivals=high.drop(winner.name)
            rows.append(dict(dataset=ds,delta_purity=delta,selected_epsilon=winner.epsilon,winner_worst=low.loc[winner.name],best_rival_upper=rivals.max(),selection_guaranteed=bool(low.loc[winner.name]>rivals.max()),singular_possible=bool((g.purity+delta>=1).any())))
    pd.DataFrame(rows).to_csv(OUT/'score_sensitivity_bounds.csv',index=False)

def factorial():
    factors=['epsilon','fragment_tolerance','precursor_tolerance','transform','top_n_peaks','min_peaks','min_mz_range','min_relative_intensity'];effects=[];audit=[];levels=[]
    specs=[('Astral',Path('/scr/kaldra/muhlir/projects/oxidems/publication/astral_doe_screen_results.csv'))]
    for ds in ['PXD000561','PXD000865','PXD004452']:
        specs.append((ds,OLD/f'dataset_manifests/doe_{ds.lower()}_local/metrics'))
    for ds,path in specs:
        d=read(path) if path.is_file() else pd.concat([read(p) for p in sorted(path.glob('*.csv'))],ignore_index=True)
        valid=d['weighted_purity'].notna(); d=d[valid].copy();unique=d[factors].drop_duplicates();complete=len(d)==256 and len(unique)==256 and all(d[f].nunique()==2 for f in factors)
        audit.append(dict(dataset=ds,rows=len(d),unique_cells=len(unique),complete_2power8=complete))
        for f in factors:levels.append(dict(dataset=ds,factor=f,levels=json.dumps(sorted(d[f].unique().tolist(),key=str))))
        if not complete:continue
        x={f:np.where(d[f]==sorted(d[f].unique())[1],1.,-1.) for f in factors}
        # Old proteomics screen completeness was conditional on retained labels.
        # Only analyze purity there until corrected metrics have been regenerated.
        outcomes=['weighted_purity'] if ds!='Astral' else ['weighted_purity','completeness']
        for outcome in outcomes:
            y=d[outcome].to_numpy()
            for order in [1,2]:
                for terms in itertools.combinations(factors,order):
                    contrast=np.prod([x[f] for f in terms],axis=0);effects.append(dict(dataset=ds,outcome='clustering_rate' if outcome=='completeness' else outcome,term=':'.join(terms),order=order,effect=2*np.mean(y*contrast),definition='2*mean(y*product(coded_levels)); descriptive, no replication-based p-value'))
    pd.DataFrame(audit).to_csv(OUT/'factorial_grid_audit.csv',index=False);pd.DataFrame(levels).to_csv(OUT/'factorial_levels.csv',index=False);pd.DataFrame(effects).to_csv(OUT/'factorial_effects.csv',index=False)

def astral():
    path=OLD/'bench-runs/baseline/astral_clusters.csv';d=read(path,comment='#')
    assert len(d)==692820, 'Unexpected archived Astral output'
    d['run']=d.identifier.str.split(':').str[2];largest=d.groupby('cluster').size().nlargest(20).index
    sub=d[d.cluster.isin(largest)];rows=[]
    for cid,g in sub.groupby('cluster'):
        within=g.groupby('run').retention_time.agg(['min','max']);spans=within['max']-within['min']
        rows.append(dict(cluster=cid,n=len(g),runs=g.run.nunique(),charges=';'.join(map(str,sorted(g.precursor_charge.unique()))),mz_min=g.precursor_mz.min(),mz_max=g.precursor_mz.max(),mz_span_ppm=(g.precursor_mz.max()-g.precursor_mz.min())/g.precursor_mz.median()*1e6,rt_min=g.retention_time.min(),rt_max=g.retention_time.max(),max_within_run_rt_span_seconds=spans.max(),runs_spanning_over_65s=int((spans>65).sum()),feature_assignment_status='unavailable: no validated run-specific mapping',compound_annotation_status='unavailable'))
    pd.DataFrame(rows).sort_values('n',ascending=False).to_csv(OUT/'astral_top20_clusters.csv',index=False)
    sub.groupby(['cluster','run']).agg(n=('identifier','size'),mz_min=('precursor_mz','min'),mz_max=('precursor_mz','max'),rt_min=('retention_time','min'),rt_max=('retention_time','max')).to_csv(OUT/'astral_top20_by_run.csv')
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    for ax,cid in zip(axes.flat,largest[:4]):
        g=sub[sub.cluster==cid];runs={r:i for i,r in enumerate(sorted(g.run.unique()))};ax.scatter(g.retention_time,g.run.map(runs),s=3,alpha=.3);ax.set(title=f'Cluster {cid}: {len(g):,} spectra',xlabel='Retention time (s)',ylabel='Acquisition run')
    fig.savefig(OUT/'astral_largest_rt.pdf');plt.close(fig)

if __name__=='__main__':
    import sys
    for task in (sys.argv[1:] or ['stability','factorial','astral','matched']):
        print('START',task,flush=True);globals()[task]();print('DONE',task,flush=True)
    (OUT/'source_manifest.json').write_text(json.dumps(provenance,indent=2))
