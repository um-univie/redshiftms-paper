"""Summarize the EX03 sub-stage profile (profile_fine): per tool and sub-stage, CPU seconds,
instructions, cycles, IPC, L1D/L2/LLC read-miss rates and share of the tool's total
instructions. Counters are user-space, inherited threads, scaled for multiplexing."""
from pathlib import Path
import json, re
import numpy as np
import pandas as pd
P = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/profile_fine')
assert (P / 'COMPLETE').exists()
rows = []
for dest in sorted(P.glob('*_r*')):
    rec = json.loads((dest / 'record.json').read_text()); assert rec['exit_code'] == 0
    s = (dest / 'stderr.log').read_text(); st = {}
    for k, v in re.findall(r'REVISION_CPU (\S+) ([0-9.]+)', s): st.setdefault(k, {})['cpu'] = float(v)
    for k, v in re.findall(r'REVISION_MARKS (\S+) (\d+)', s): st.setdefault(k, {})['marks'] = int(v)
    for k, e, c, en, ru in re.findall(r'REVISION_PERF (\S+) (\S+) ([0-9.]+) (\d+) (\d+)', s):
        d = st.setdefault(k, {}); d[e] = float(c)
        if int(en): d['running_fraction'] = min(d.get('running_fraction', 1.0), int(ru) / int(en))
    for k, d in st.items():
        rows.append(dict(tool=rec['tool'], counter_pass=rec['counter_pass'], repeat=rec['repeat'], stage=k, **d))
r = pd.DataFrame(rows)
tot = r.groupby(['tool', 'counter_pass', 'repeat']).instructions.transform('sum')
r['instruction_share'] = r.instructions / tot
r['ipc'] = r.instructions / r.cycles
for a, b, name in [('L1D_read_misses', 'L1D_reads', 'L1D_miss_rate'), ('L2_demand_read_misses', 'L2_demand_reads', 'L2_miss_rate'), ('LLC_read_misses', 'LLC_reads', 'LLC_miss_rate')]:
    if a in r: r[name] = r[a] / r[b]
r.to_csv(P / 'stage_profile_fine_runs.csv', index=False)
num = ['cpu', 'marks', 'instructions', 'cycles', 'instruction_share', 'ipc', 'L1D_miss_rate', 'L2_miss_rate', 'LLC_miss_rate']
summary = r.groupby(['tool', 'stage'])[[c for c in num if c in r]].mean()
summary['instructions_sd'] = r.groupby(['tool', 'stage']).instructions.std()
summary['min_running_fraction'] = r.groupby(['tool', 'stage']).running_fraction.min()
summary = summary.sort_values(['tool', 'instructions'], ascending=[True, False])
summary.to_csv(P / 'stage_profile_fine_summary.csv')
totals = r.groupby(['tool', 'counter_pass', 'repeat'])[['instructions', 'cycles', 'cpu']].sum().groupby('tool').mean()
totals.to_csv(P / 'stage_profile_fine_totals.csv')
pd.set_option('display.width', 250)
print(summary.to_string(float_format=lambda x: f'{x:.4g}')); print(totals.to_string())
