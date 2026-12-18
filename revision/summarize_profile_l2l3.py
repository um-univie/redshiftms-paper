"""Summarize EX03 Zen 2 L2/L3 counters per tool and stage, with internal consistency checks."""
from pathlib import Path
import json,re
import numpy as np
import pandas as pd
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123');P=ROOT/'profile_l2l3'
assert (P/'COMPLETE').exists()
rows=[]
for dest in sorted(P.glob('*_r*')):
    record=json.loads((dest/'record.json').read_text());assert record['exit_code']==0
    s=(dest/'stderr.log').read_text();stages={}
    for stage,val in re.findall(r'REVISION_STAGE (\S+) ([0-9.]+)',s):stages.setdefault(stage,{}).setdefault('wall',[]).append(float(val))
    for stage,val in re.findall(r'REVISION_CPU (\S+) ([0-9.]+)',s):stages.setdefault(stage,{}).setdefault('cpu',[]).append(float(val))
    for stage,event,count,enabled,running in re.findall(r'REVISION_PERF (\S+) (\S+) ([0-9.]+) (\d+) (\d+)',s):
        if int(running)>0:
            stages.setdefault(stage,{}).setdefault(event,[]).append(float(count));stages[stage].setdefault('running_fraction',[]).append(int(running)/int(enabled))
    for stage,values in stages.items():
        if stage in ['setup','other']:continue
        v={k:sum(x) for k,x in values.items() if k!='running_fraction'}
        rows.append(dict(tool=record['tool'],repeat=record['repeat'],stage=stage,**v,minimum_running_fraction=min(values.get('running_fraction',[np.nan]))))
r=pd.DataFrame(rows)
r['ipc']=r.instructions/r.cycles
r['cpu_utilization']=r.cpu/r.wall
r['L2_dc_miss_rate']=r.L2_dc_misses/r.L2_dc_accesses
fills=r.L1D_fill_from_L3+r.L1D_fill_beyond_L3
r['L3_miss_rate_of_L3_fills']=r.L1D_fill_beyond_L3/fills
r['L2_dc_misses_per_kilo_instr']=1e3*r.L2_dc_misses/r.instructions
r['beyond_L3_fills_per_kilo_instr']=1e3*r.L1D_fill_beyond_L3/r.instructions
# Consistency: an L2 miss cannot exceed its access count, and every demand fill that
# missed L2 must be served from L3 or beyond, so the two sides should roughly agree.
checks=dict(l2_miss_le_access=bool((r.L2_dc_misses<=r.L2_dc_accesses*1.001).all()),
            fills_vs_l2_misses_ratio_min=float((fills/r.L2_dc_misses).min()),
            fills_vs_l2_misses_ratio_max=float((fills/r.L2_dc_misses).max()),
            min_running_fraction=float(r.minimum_running_fraction.min()))
r.to_csv(P/'stage_l2l3_runs.csv',index=False)
summary=r.groupby(['tool','stage']).agg(wall_seconds=('wall','mean'),cpu_utilization=('cpu_utilization','mean'),ipc=('ipc','mean'),L2_dc_miss_rate=('L2_dc_miss_rate','mean'),L2_dc_miss_rate_sd=('L2_dc_miss_rate','std'),L3_miss_rate_of_L3_fills=('L3_miss_rate_of_L3_fills','mean'),L3_miss_rate_sd=('L3_miss_rate_of_L3_fills','std'),L2_dc_misses_per_kilo_instr=('L2_dc_misses_per_kilo_instr','mean'),beyond_L3_fills_per_kilo_instr=('beyond_L3_fills_per_kilo_instr','mean'),min_counter_running_fraction=('minimum_running_fraction','min'),repeats=('repeat','count'))
summary.to_csv(P/'stage_l2l3_summary.csv')
(P/'checks.json').write_text(json.dumps(checks,indent=2))
print(summary.to_string());print(json.dumps(checks,indent=2))
