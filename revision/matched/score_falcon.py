"""Score every available Falcon 0.1.3 (defaults) output with experiments/reanalyze.score and the chaining
diagnostics of matched/run_matched.py, under the labels and denominators used for RedshiftMS.

Sources: the option-study runs (artifacts/redshiftms-revision-20261127/falcon/<DS>/falcon_eps<e>.csv) and,
for epsilons missing there on the two benchmark sets, the archived sweep of 5 August 2026 (same Falcon
version, defaults, same inputs). usage: score_falcon.py OUT.csv
"""
import importlib.util, sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from reanalyze import score
spec = importlib.util.spec_from_file_location('rm', Path(__file__).with_name('run_matched.py'))
src = Path(spec.origin).read_text().split('binary, preset, indir')[0]
ns = {'__file__': spec.origin}; exec(src, ns); diagnostics = ns['diagnostics']

A = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/falcon')
OLD = Path('/scr/kaldra/muhlir/projects_old/oxidems/manuscript/reproduce/results/sweep_falcon013_20260805_000821')
H = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/human_labels')
V2 = Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111/target_labels_v2')
TOTAL = pd.read_csv('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/falcon_scores.csv').groupby('dataset').raw_total.first().to_dict()
rows = []
for ds in ['PXD023047', 'PXD021518', 'PXD004452', 'PXD000865', 'PXD000561']:
    lab = H / f'{ds}_corrected.csv'
    truth = pd.read_csv(lab if lab.exists() else V2 / f'{ds}.csv')
    files = {float(p.stem.removeprefix('falcon_eps')): (p, 'option_study') for p in (A / ds).glob('falcon_eps*.csv')}
    if (OLD / ds).exists():
        for d in (OLD / ds).glob('eps_*'):
            e = float(d.name[4:]); f = d / 'falcon' / 'falcon_out.csv'
            if e not in files and f.exists(): files[e] = (f, 'sweep_20260805')
    for e, (p, source) in sorted(files.items()):
        c = pd.read_csv(p, comment='#', usecols=['identifier', 'cluster'])
        rows.append(dict(dataset=ds, tool='falcon', config='falcon_default', epsilon=e, source=source,
                         **score(c, truth, TOTAL[ds]), **diagnostics(c, truth)))
        print(ds, e, source, f"rate={rows[-1]['clustering_rate']:.4f} pe={rows[-1]['pair_error']:.5f} max={rows[-1]['max_cluster']}", flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1], index=False)
