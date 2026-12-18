"""EX08/EX09 completion: target-evidence and ambiguity correction of the human tuning labels.

Applies exactly the 12 November Arabidopsis policy (curate_target_labels.audit: q<=0.01,
at least one target protein, I/L equivalence, drop scans with competing I/L-distinct
target sequences among ALL q-filtered PSMs) to the three human preset-selection
datasets, then re-scores the archived clustering outputs with reanalyze.score.
No clustering is rerun here except the six-epsilon sweep when its node-local outputs
are gone (see epsfill_rerun.sbatch).

Stages (each idempotent per task; outputs never overwritten):
  plan                 write curation task manifest
  plan_score           write scoring task manifest (after epsfill reruns)
  curate TASK          audit one chunk of mzIdentML files
  merge                combine chunks per dataset, check uniqueness
  rescore TASK         score one chunk of clustering outputs, old and corrected labels
  analyze              factorial effects, ratio-score selection, comparison with history
"""
from pathlib import Path
from collections import Counter
import csv,json,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))

NEW=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
OLD=Path('/scr/kaldra/muhlir/projects_old/oxidems')
M=OLD/'dataset_manifests'
H=NEW/'human_labels'
DATASETS=['PXD000561','PXD000865','PXD004452']
CHUNK_MZID=30
CHUNK_SCORE=8


def mzid_index():
    idx={}
    for d in ['msgf_full_run','pxd004452_doe_sample']:
        for p in (OLD/d).rglob('*.mzid'):idx.setdefault(p.stem,[]).append(p)
    return idx


def selected_stems(ds):
    return [Path(l).stem for l in (M/f'{ds}_doe_sample.txt').read_text().split()]


def plan():
    H.mkdir(parents=True,exist_ok=False)
    idx=mzid_index();curate=[];score=[]
    for ds in DATASETS:
        stems=selected_stems(ds);files=[]
        for s in stems:
            c=idx.get(s,[]);assert len(c)==1,(ds,s,c);files.append(str(c[0]))
        for i in range(0,len(files),CHUNK_MZID):curate.append(dict(dataset=ds,chunk=len(curate),files=files[i:i+CHUNK_MZID]))
    (H/'curate_tasks.json').write_text(json.dumps(curate,indent=1))
    print('curate tasks',len(curate))


def plan_score():
    score=[]
    for ds in DATASETS:
        res=M/f'doe_{ds.lower()}_local/cluster_results'
        outs=sorted(p for p in res.glob(f'{ds}_screen_*.csv') if not p.stem.endswith(('_completeness','_purity')))
        assert len(outs)==256,(ds,len(outs))
        for p in outs:score.append(dict(dataset=ds,design='screen',run=p.stem,path=str(p)))
        eps=sorted(p for p in (NEW/'epsfill'/ds).glob(f'{ds}_epsfill_*.csv'))
        assert len(eps)==6 and (NEW/'epsfill'/ds/'COMPLETE').exists(),(ds,len(eps))
        for p in eps:score.append(dict(dataset=ds,design='epsfill',run=p.stem,path=str(p)))
    chunks=[score[i:i+CHUNK_SCORE] for i in range(0,len(score),CHUNK_SCORE)]
    dest=H/'score_tasks.json';assert not dest.exists()
    dest.write_text(json.dumps(chunks,indent=1))
    print('score tasks',len(chunks),'outputs',len(score))


def old_labels(ds,runs=None):
    """Archived human labels exactly as the DOE evaluator saw them (q<=0.01)."""
    keep=[]
    with open(M/f'{ds}_doe_annotations.csv') as f:
        for r in csv.DictReader(f):
            if float(r['MS-GF:QValue'])>.01:continue
            if runs is not None and r['USI'].split(':')[2] not in runs:continue
            keep.append((r['USI'],r['PeptideSequence']))
    return keep


def curate(task):
    from curate_target_labels import audit
    t=json.loads((H/'curate_tasks.json').read_text())[task]
    out=H/'chunks';out.mkdir(exist_ok=True)
    dest=out/f'{t["dataset"]}_{task:03d}.csv'
    assert not dest.exists()
    runs={Path(p).stem for p in t['files']}
    labels=set(old_labels(t['dataset'],runs))
    reports=[];clean=[]
    for p in t['files']:
        r,sel=audit(Path(p),labels);reports.append(dict(dataset=t['dataset'],**r));clean.extend(sel)
        print(t['dataset'],Path(p).name,r.get('in_annotation_decoy_only',0),'decoy-only labels',len(sel),'kept',flush=True)
    tmp=dest.with_suffix('.tmp')
    with tmp.open('w') as f:
        w=csv.DictWriter(f,fieldnames=['USI','PeptideSequence'],lineterminator='\n');w.writeheader();w.writerows(clean)
    (out/f'{t["dataset"]}_{task:03d}.json').write_text(json.dumps(reports,indent=1))
    tmp.rename(dest)


def merge():
    tasks=json.loads((H/'curate_tasks.json').read_text())
    summary=[]
    for ds in DATASETS:
        ids=[i for i,t in enumerate(tasks) if t['dataset']==ds]
        parts=[H/'chunks'/f'{ds}_{i:03d}.csv' for i in ids]
        missing=[str(p) for p in parts if not p.exists()];assert not missing,missing
        d=pd.concat([pd.read_csv(p) for p in parts],ignore_index=True)
        assert not d.USI.duplicated().any(),ds
        d.to_csv(H/f'{ds}_corrected.csv',index=False)
        counts=Counter()
        for i in ids:
            for r in json.loads((H/'chunks'/f'{ds}_{i:03d}.json').read_text()):counts.update({k:v for k,v in r.items() if isinstance(v,int)})
        old=pd.DataFrame(old_labels(ds),columns=['USI','PeptideSequence'])
        summary.append(dict(dataset=ds,mzid_files=sum(len(tasks[i]['files']) for i in ids),old_q_filtered_rows=len(old),old_unique_scans=old.USI.nunique(),corrected_scans=len(d),retained_fraction=len(d)/old.USI.nunique(),**counts))
    (H/'corrected_summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))


def read_clusters(path):
    total=None
    with open(path) as f:
        for line in f:
            if not line.startswith('#'):break
            if 'total_spectra_parsed' in line:total=int(line.split('=')[1])
    assert total,path
    c=pd.read_csv(path,comment='#',usecols=['identifier','cluster'])
    return c,total


def label_frame(rows):
    g=pd.DataFrame(rows,columns=['USI','PeptideSequence'])
    g['PeptideSequence']=g.PeptideSequence.str.replace('I','L',regex=False)
    g=g.drop_duplicates()
    conflicted=g.USI.duplicated(keep=False)
    return g[~conflicted].reset_index(drop=True),int(g[conflicted].USI.nunique())


def rescore(task):
    from reanalyze import score
    chunk=json.loads((H/'score_tasks.json').read_text())[task]
    out=H/'scores';out.mkdir(exist_ok=True)
    dest=out/f'{task:03d}.csv';assert not dest.exists()
    cache={};rows=[]
    for item in chunk:
        ds=item['dataset']
        if ds not in cache:
            old,conf=label_frame(old_labels(ds))
            new=pd.read_csv(H/f'{ds}_corrected.csv')
            cache={ds:(old,conf,new)}
        old,conf,new=cache[ds]
        c,total=read_clusters(item['path'])
        for name,g in [('archived',old),('corrected',new)]:
            r=score(c,g,total);rows.append(dict(**{k:v for k,v in item.items() if k!='path'},labels=name,old_conflicting_scans_dropped=conf if name=='archived' else 0,**r))
        print('scored',item['run'],flush=True)
    tmp=dest.with_suffix('.tmp');pd.DataFrame(rows).to_csv(tmp,index=False);tmp.rename(dest)


FACTORS=['epsilon','fragment_tolerance','precursor_tolerance','transform','top_n_peaks','min_peaks','min_mz_range','min_relative_intensity']


def analyze():
    import itertools
    chunks=json.loads((H/'score_tasks.json').read_text())
    parts=[H/'scores'/f'{i:03d}.csv' for i in range(len(chunks))]
    missing=[str(p) for p in parts if not p.exists()];assert not missing,missing
    s=pd.concat([pd.read_csv(p) for p in parts],ignore_index=True)
    A=H/'analysis';A.mkdir(exist_ok=True)
    # Attach factor levels and archived evaluator values.
    meta=[]
    for ds in DATASETS:
        for p in sorted((M/f'doe_{ds.lower()}_local/metrics').glob('*.csv')):meta.append(pd.read_csv(p))
        for p in sorted((OLD/'redshiftms-paper/data/eps_fill'/ds/'metrics').glob('*.csv')):meta.append(pd.read_csv(p))
    meta=pd.concat(meta,ignore_index=True).rename(columns={'run_name':'run'})
    keep=['run',*FACTORS,'weighted_purity','weighted_completeness','n_annotated_total']
    s=s.merge(meta[keep],on='run',how='left',validate='many_to_one')
    s.to_csv(A/'all_scores.csv',index=False)
    # Reproduction check: archived labels through the current scorer vs the archived evaluator.
    a=s[s.labels=='archived']
    repro=a.assign(purity_delta=a.purity-a.weighted_purity).groupby(['dataset','design']).purity_delta.agg(['count','min','max',lambda x:x.abs().max()]).rename(columns={'<lambda_0>':'abs_max'})
    repro.to_csv(A/'archived_reproduction.csv')
    # Effects (same contrast definition as reanalyze.factorial), corrected and archived labels.
    effects=[]
    for (ds,lab),d in s[s.design=='screen'].groupby(['dataset','labels']):
        assert len(d)==256 and len(d[FACTORS].drop_duplicates())==256,(ds,lab,len(d))
        x={f:np.where(d[f]==sorted(d[f].unique())[1],1.,-1.) for f in FACTORS}
        for outcome in ['purity','identity_completeness','clustering_rate','pair_error']:
            y=d[outcome].to_numpy()
            for order in [1,2]:
                for terms in itertools.combinations(FACTORS,order):
                    contrast=np.prod([x[f] for f in terms],axis=0)
                    effects.append(dict(dataset=ds,labels=lab,outcome=outcome,term=':'.join(terms),order=order,effect=2*np.mean(y*contrast)))
    eff=pd.DataFrame(effects);eff.to_csv(A/'factorial_effects_human.csv',index=False)
    # Ratio score C/(1-P) and its selected configuration, per dataset and label set.
    s['ratio_score']=s.identity_completeness/(1-s.purity).where(s.purity<1)
    sel=[]
    for (ds,design,lab),d in s.groupby(['dataset','design','labels']):
        w=d.loc[d.ratio_score.idxmax()]
        sel.append(dict(dataset=ds,design=design,labels=lab,selected_run=w.run,**{f:w[f] for f in FACTORS},purity=w.purity,identity_completeness=w.identity_completeness,ratio_score=w.ratio_score))
    sel=pd.DataFrame(sel);sel.to_csv(A/'ratio_selection.csv',index=False)
    eps=s[s.design=='epsfill'].sort_values(['dataset','labels','epsilon'])
    eps[['dataset','labels','epsilon','purity','identity_completeness','clustering_rate','annotated_coverage','pair_error','ratio_score','weighted_purity','weighted_completeness']].to_csv(A/'epsilon_table_corrected.csv',index=False)
    print(repro.to_string());print(sel.to_string());print(eps.to_string())


if __name__=='__main__':
    cmd=sys.argv[1]
    {'plan':plan,'plan_score':plan_score,'merge':merge,'analyze':analyze}.get(cmd,lambda:None)()
    if cmd in ('curate','rescore'):globals()[cmd](int(sys.argv[2]))
