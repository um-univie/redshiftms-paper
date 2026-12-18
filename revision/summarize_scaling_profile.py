"""Per-stage scaling: wall, CPU utilisation (process CPU / wall / threads), user instructions,
cycles and IPC at each thread count; in-memory vs low-memory ingest (scaling_profile job)."""
import json, re, sys
from pathlib import Path
import pandas as pd
D = Path(sys.argv[1]); rows = []
for d in sorted(D.glob('*_t*_r*')):
    rec = json.loads((d / 'record.json').read_text())
    if rec['repeat'] == 0: continue
    s = (d / 'stderr.log').read_text(); st = {}
    for k, v in re.findall(r'REVISION_STAGE (\S+) ([0-9.]+)', s): st.setdefault(k, {})['wall'] = float(v)
    for k, v in re.findall(r'REVISION_CPU (\S+) ([0-9.]+)', s): st.setdefault(k, {})['cpu'] = float(v)
    for k, e, c, en, ru in re.findall(r'REVISION_PERF (\S+) (\S+) ([0-9.]+) (\d+) (\d+)', s): st.setdefault(k, {})[e] = float(c)
    m = re.search(r'Percent of CPU this job got: (\d+)%', s); u = re.search(r'User time \(seconds\): ([0-9.]+)', s); y = re.search(r'System time \(seconds\): ([0-9.]+)', s)
    minor = re.search(r'Minor \(reclaiming a frame\) page faults: (\d+)', s); vcs = re.search(r'Involuntary context switches: (\d+)', s)
    rows.append(dict(mode=rec['mode'], threads=rec['threads'], repeat=rec['repeat'], stage='TOTAL', wall=rec['wall'], user=float(u.group(1)), sys=float(y.group(1)),
                     minor_faults=int(minor.group(1)), invol_cs=int(vcs.group(1))))
    for k, v in st.items():
        if k in ('setup', 'other'): continue
        rows.append(dict(mode=rec['mode'], threads=rec['threads'], repeat=rec['repeat'], stage=k, **v))
r = pd.DataFrame(rows)
g = r.groupby(['mode', 'stage', 'threads']).median(numeric_only=True).reset_index()
g['cpu_util'] = (g.cpu / g.wall / g.threads).where(g.stage != 'TOTAL', (g.user + g.sys) / g.wall / g.threads)
g['ipc'] = g.instructions / g.cycles
base = g[g.threads == 1].set_index(['mode', 'stage'])
g['speedup'] = [base.loc[(m, s), 'wall'] / w if (m, s) in base.index else float('nan') for m, s, w in zip(g['mode'], g.stage, g.wall)]
g['instr_vs_1t'] = [i / base.loc[(m, s), 'instructions'] if (m, s) in base.index and base.loc[(m, s), 'instructions'] == base.loc[(m, s), 'instructions'] else float('nan') for m, s, i in zip(g['mode'], g.stage, g.instructions)]
g.to_csv(D / 'scaling_profile_summary.csv', index=False)
pd.set_option('display.width', 250)
cols = ['mode', 'stage', 'threads', 'wall', 'speedup', 'cpu_util', 'ipc', 'instr_vs_1t', 'sys', 'minor_faults']
print(g[[c for c in cols if c in g]].to_string(index=False, float_format=lambda v: f'{v:.3g}'))
