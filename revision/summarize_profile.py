from pathlib import Path
import json,re
import numpy as np
import pandas as pd
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109');P=ROOT/'profile'
assert (P/'COMPLETE').exists()
rows=[];unavailable=set()
for dest in sorted(P.glob('*_r*')):
    record=json.loads((dest/'record.json').read_text());assert record['exit_code']==0
    s=(dest/'stderr.log').read_text();stages={}
    for stage,val in re.findall(r'REVISION_STAGE (\S+) ([0-9.]+)',s):stages.setdefault(stage,{}).setdefault('wall',[]).append(float(val))
    for stage,val in re.findall(r'REVISION_CPU (\S+) ([0-9.]+)',s):stages.setdefault(stage,{}).setdefault('cpu',[]).append(float(val))
    for stage,event,count,enabled,running in re.findall(r'REVISION_PERF (\S+) (\S+) ([0-9.]+) (\d+) (\d+)',s):
        if int(running)>0:
            stages.setdefault(stage,{}).setdefault(event,[]).append(float(count));stages[stage].setdefault('running_fraction',[]).append(int(running)/int(enabled))
    unavailable.update(re.findall(r'REVISION_PERF_UNAVAILABLE (.+)',s))
    for stage,values in stages.items():
        if stage in ['setup','other']:continue
        v={k:sum(x) for k,x in values.items() if k!='running_fraction'}
        rows.append(dict(tool=record['tool'],repeat=record['repeat'],stage=stage,**v,minimum_running_fraction=min(values.get('running_fraction',[np.nan]))))
r=pd.DataFrame(rows);r['ipc']=r.instructions/r.cycles;r['cpu_utilization']=r.cpu/r.wall;r['L1D_miss_rate']=r.L1D_read_misses/r.L1D_reads
r.to_csv(P/'stage_profile_runs.csv',index=False)
r.groupby(['tool','stage']).agg(wall_seconds=('wall','mean'),cpu_seconds=('cpu','mean'),cpu_utilization=('cpu_utilization','mean'),ipc=('ipc','mean'),L1D_miss_rate=('L1D_miss_rate','mean'),min_counter_running_fraction=('minimum_running_fraction','min'),repeats=('repeat','count')).to_csv(P/'stage_profile_summary.csv')
(P/'counter_limits.json').write_text(json.dumps(dict(unavailable=sorted(unavailable),L2='No portable generic L2 event: model-specific event validation remains pending',scope='user-space counters; multiplex scaling by enabled/running; IPC and miss rates descriptive means across three runs'),indent=2))
print(pd.read_csv(P/'stage_profile_summary.csv').to_string(index=False))
