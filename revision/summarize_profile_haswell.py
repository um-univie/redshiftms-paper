"""Summarize the Haswell EX03 profile: per tool and stage, IPC, CPU utilization and
L1D/L2/LLC read-miss rates (A pass: L1D, L2; B pass: LLC; IPC from both passes)."""
from pathlib import Path
import json,re
import numpy as np
import pandas as pd
P=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/profile_haswell')
assert (P/'COMPLETE').exists()
rows=[]
for dest in sorted(P.glob('*_r*')):
    rec=json.loads((dest/'record.json').read_text());assert rec['exit_code']==0
    s=(dest/'stderr.log').read_text();stages={}
    for st,v in re.findall(r'REVISION_STAGE (\S+) ([0-9.]+)',s):stages.setdefault(st,{}).setdefault('wall',[]).append(float(v))
    for st,v in re.findall(r'REVISION_CPU (\S+) ([0-9.]+)',s):stages.setdefault(st,{}).setdefault('cpu',[]).append(float(v))
    for st,e,c,en,ru in re.findall(r'REVISION_PERF (\S+) (\S+) ([0-9.]+) (\d+) (\d+)',s):
        if int(ru)>0:stages.setdefault(st,{}).setdefault(e,[]).append(float(c));stages[st].setdefault('running_fraction',[]).append(int(ru)/int(en))
    for st,vals in stages.items():
        if st in ['setup','other']:continue
        rows.append(dict(tool=rec['tool'],counter_pass=rec['counter_pass'],repeat=rec['repeat'],stage=st,**{k:sum(x) for k,x in vals.items() if k!='running_fraction'},min_running_fraction=min(vals.get('running_fraction',[np.nan]))))
r=pd.DataFrame(rows)
r['ipc']=r.instructions/r.cycles;r['cpu_utilization']=r.cpu/r.wall
for a,b,name in [('L1D_read_misses','L1D_reads','L1D_miss_rate'),('L2_demand_read_misses','L2_demand_reads','L2_miss_rate'),('LLC_read_misses','LLC_reads','LLC_miss_rate')]:
    if a in r:r[name]=r[a]/r[b]
r['L2_misses_per_kilo_instr']=1e3*r.get('L2_demand_read_misses',np.nan)/r.instructions
r['LLC_misses_per_kilo_instr']=1e3*r.get('LLC_read_misses',np.nan)/r.instructions
r.to_csv(P/'stage_profile_haswell_runs.csv',index=False)
agg=dict(wall_seconds=('wall','mean'),cpu_utilization=('cpu_utilization','mean'),ipc=('ipc','mean'),ipc_sd=('ipc','std'),L1D_miss_rate=('L1D_miss_rate','mean'),L2_miss_rate=('L2_miss_rate','mean'),L2_miss_rate_sd=('L2_miss_rate','std'),LLC_miss_rate=('LLC_miss_rate','mean'),LLC_miss_rate_sd=('LLC_miss_rate','std'),L2_mpki=('L2_misses_per_kilo_instr','mean'),LLC_mpki=('LLC_misses_per_kilo_instr','mean'),min_running_fraction=('min_running_fraction','min'),runs=('repeat','count'))
summary=r.groupby(['tool','stage']).agg(**agg)
summary.to_csv(P/'stage_profile_haswell_summary.csv')
checks=dict(min_running_fraction=float(r.min_running_fraction.min()),l1_miss_le_access=bool((r.L1D_read_misses.dropna()<=r.L1D_reads.dropna()*1.001).all()),l2_miss_le_access=bool((r.L2_demand_read_misses.dropna()<=r.L2_demand_reads.dropna()*1.001).all()),llc_miss_le_access=bool((r.LLC_read_misses.dropna()<=r.LLC_reads.dropna()*1.001).all()))
(P/'checks.json').write_text(json.dumps(checks,indent=2))
print(summary.to_string());print(json.dumps(checks,indent=2))
