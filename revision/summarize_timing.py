from pathlib import Path
import json,re
import pandas as pd
import numpy as np
from scipy.stats import t
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109');P=ROOT/'timing'
assert (P/'COMPLETE').exists()
rows=[json.loads(l) for l in (P/'records.jsonl').read_text().splitlines()]
records=[];stages=[];checks=[]
def canonical(path):
    d=pd.read_csv(path,comment='#',usecols=['identifier','cluster']);d=d[d.cluster>=0]
    assert not d.identifier.duplicated().any()
    return frozenset(frozenset(g.identifier) for _,g in d.groupby('cluster'))
base={}
for row in rows:
    assert row['exit_code']==0
    d=Path(row['directory']);stderr=(d/'stderr.log').read_text()
    r={k:v for k,v in row.items() if k not in ['stages','command']}
    for key,pattern in [('gnu_peak_rss_kib',r'Maximum resident set size \(kbytes\): (\d+)'),('user_seconds',r'User time \(seconds\): ([0-9.]+)'),('system_seconds',r'System time \(seconds\): ([0-9.]+)')]:
        r[key]=float(re.search(pattern,stderr).group(1))
    r['mean_busy_cpus']=(r['user_seconds']+r['system_seconds'])/r['wall_seconds'];records.append(r)
    for stage,seconds in row['stages'].items():stages.append(dict(tool=row['tool'],cpus=row['cpus'],repeat=row['repeat'],warmup=row['warmup'],stage=stage,seconds=seconds))
    signature=canonical(d/'clusters.csv')
    if row['tool'] not in base:base[row['tool']]=signature
    checks.append(dict(tool=row['tool'],cpus=row['cpus'],repeat=row['repeat'],matches_first_run=signature==base[row['tool']],clustered=sum(map(len,signature)),clusters=len(signature)))
df=pd.DataFrame(records);df.to_csv(P/'timing_runs.csv',index=False);pd.DataFrame(stages).to_csv(P/'stage_runs.csv',index=False);pd.DataFrame(checks).to_csv(P/'assignment_checks.csv',index=False)
assert all(x['matches_first_run'] for x in checks),'Thread/repetition changed assignments'
summary=[]
for (tool,n),g in df[~df.warmup].groupby(['tool','cpus']):
    m=g.wall_seconds.mean();sd=g.wall_seconds.std();summary.append(dict(tool=tool,cpus=n,repeats=len(g),mean_seconds=m,sd_seconds=sd,ci95_halfwidth=t.ppf(.975,len(g)-1)*sd/np.sqrt(len(g)),mean_gnu_peak_rss_mb=g.gnu_peak_rss_kib.mean()*1024/1e6,mean_sampled_tree_peak_rss_mb=g.sampled_process_tree_peak_rss_bytes.mean()/1e6,mean_busy_cpus=g.mean_busy_cpus.mean()))
s=pd.DataFrame(summary);one=s[(s.tool=='redshift')&(s.cpus==1)].mean_seconds.iloc[0];s['speedup_vs_redshift_one_cpu']=one/s.mean_seconds;s['parallel_efficiency']=np.where(s.tool=='redshift',s.speedup_vs_redshift_one_cpu/s.cpus,np.nan);s.to_csv(P/'timing_summary.csv',index=False)
st=pd.DataFrame(stages);st[~st.warmup].groupby(['tool','cpus','stage']).seconds.agg(['mean','std','count']).to_csv(P/'stage_summary.csv')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,3,figsize=(12,3.5),layout='constrained');r=s[s.tool=='redshift']
axes[0].errorbar(r.cpus,r.mean_seconds,yerr=r.ci95_halfwidth,marker='o',capsize=3);axes[0].set(xlabel='Allowed logical CPUs',ylabel='Wall time (s)',xscale='log',title='PXD023047: 18 files')
axes[1].plot(r.cpus,r.speedup_vs_redshift_one_cpu,'o-');axes[1].set(xlabel='Allowed logical CPUs',ylabel='Speedup vs one CPU',xscale='log')
axes[2].plot(r.cpus,r.mean_gnu_peak_rss_mb,'o-',label='GNU time maximum RSS');axes[2].set(xlabel='Allowed logical CPUs',ylabel='Peak RSS (MB)',xscale='log');fig.savefig(P/'thread_scaling.pdf');plt.close(fig)
(P/'checks.json').write_text(json.dumps({'all_exit_codes_zero':True,'all_assignments_stable_within_tool':True,'measured_redshift_runs':35,'measured_falcon_runs':3,'redshift_warmups':7,'timing_note':'wall time from monitored subprocess includes wrappers; GNU max RSS and sampled summed RSS are separate quantities; sums may double-count shared pages'},indent=2))
print(s.to_string(index=False))
