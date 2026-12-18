"""Score falcon_large.sbatch outputs with experiments/reanalyze.score -> ARTIFACT_DIR/falcon_scores.csv.

Total input spectra per dataset (clustering-rate denominator) is read from the grid.sbatch staging
lines ("<host> <DS> files=... spectra=N"), so both tools share one denominator.
usage: score_falcon_large.py ARTIFACT_DIR
"""
import re, sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from reanalyze import score

A = Path(sys.argv[1])
H = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/human_labels')
totals = {}
for log in (A / 'logs').glob('grid-*.log'):
    m = re.search(r'^\S+ (PXD\d+) files=\d+ bytes=\d+ spectra=(\d+)', log.read_text(errors='replace'), re.M)
    if m: totals.setdefault(m.group(1), set()).add(int(m.group(2)))
rows = []
for d in sorted((A / 'falcon').iterdir()):
    ds = d.name
    if ds not in totals: print("skip", ds, "(no grid log total yet)"); continue
    assert len(totals[ds]) == 1, (ds, totals[ds]); total = totals[ds].pop()
    lab = H / f'{ds}_corrected.csv'
    if not lab.exists(): lab = Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/target_labels_v2') / f'{ds}.csv'
    truth = pd.read_csv(lab)
    for p in sorted(d.glob('falcon_eps*.csv')):
        eps = float(p.stem.replace('falcon_eps', ''))
        c = pd.read_csv(p, comment='#', usecols=['identifier', 'cluster'])
        rows.append(dict(dataset=ds, tool='falcon', epsilon=eps, clusters=int(c.loc[c.cluster >= 0, 'cluster'].nunique()), **score(c, truth, total)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(A / 'falcon_scores.csv', index=False)
