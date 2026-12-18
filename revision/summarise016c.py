"""Timings of the tagged RedshiftMS 0.1.6 (CLI a74736a, oxidems 0.3.2) from rerun016c (job 250379),
falcon016c (250381) and scaling016c (250380), all on ds4-02 exclusive on 2026-12-09/10.
Mean and 95% t interval over measured runs (rep 0 is the warm-up and is dropped).
Writes results/revision_20261210/{rerun016c,falcon016c}_summary.csv and copies the raw tables.
usage: summarise016c.py
"""
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
from scipy.stats import t

REPO = Path(__file__).resolve().parent.parent
R = REPO / 'experiments/results/revision_20261210'; R.mkdir(parents=True, exist_ok=True)
A3 = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
A7 = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127')
SRC = {'rerun016c': A3 / 'rerun016b/250379/table_times.csv', 'falcon016c': A7 / 'falcon016/250381/times.csv'}


def summarise(df, keys):
    df = df[df.rep > 0]
    rows = []
    for k, g in df.groupby(keys):
        n = len(g); m = g.wall_s.mean()
        ci = t.ppf(.975, n - 1) * g.wall_s.std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
        rows.append(dict(zip(keys, k), n=n, wall_s=round(m, 3), ci95=round(ci, 3), max_rss_gb=round(g.max_rss_kb.max() / 1e6, 2)))
    return pd.DataFrame(rows)


for name, src in SRC.items():
    assert (src.parent / 'COMPLETE').exists()
    shutil.copyfile(src, R / f'{name}_times.csv')
    for f in ('provenance.txt',):
        shutil.copyfile(src.parent / f, R / f'{name}_{f}')
    df = pd.read_csv(src)
    keys = ['dataset', 'binary', 'mode', 'threads'] if 'binary' in df else ['dataset', 'tool', 'threads']
    s = summarise(df, keys); s.to_csv(R / f'{name}_summary.csv', index=False)
    print(f'== {name}'); print(s.to_string(index=False))
