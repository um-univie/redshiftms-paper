"""Run a RedshiftMS option grid on one dataset and score every output against target-supported peptide
labels, deleting each cluster CSV after scoring (outputs of the 13 M-spectrum sets are ~1.4 GB each).

usage: run_grid.py BINARY INPUT_DIR LABELS.csv TOTAL OUT.csv CONFIGS [EPSILONS]
  CONFIGS   comma-separated names from CONFIG below (or 'all')
  EPSILONS  comma-separated, default 0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.5

Scores follow experiments/reanalyze.score (purity and pair error over labelled clustered spectra,
identity completeness over peptides with >= 2 labels, clustering rate over TOTAL input spectra).
Rows already present in OUT.csv are skipped, so a job can be resumed.
"""
import os, subprocess, sys, time
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from reanalyze import score

# name -> extra CLI arguments. Adaptive-alpha configs ignore epsilon; they run once per alpha value.
CONFIG = {
    'base': [],
    'complete': ['--linkage', 'complete'],
    'overlap0.2': ['--min-neighbor-overlap', '0.2'],
    'overlap0.5': ['--min-neighbor-overlap', '0.5'],
    'overlap1_smaller': ['--min-neighbor-overlap', '1', '--overlap-measure', 'smaller'],
    'shared4': ['--min-shared-peaks', '4'],
    'shared6': ['--min-shared-peaks', '6'],
    'rep0.7': ['--rep-min-cosine', '0.7'],
    'rep0.8': ['--rep-min-cosine', '0.8'],
    'minnb3': ['--min-neighbors', '3'],
    'exact': ['--exact'],
    'complete_shared4': ['--linkage', 'complete', '--min-shared-peaks', '4'],
    'overlap0.5_shared4': ['--min-neighbor-overlap', '0.5', '--min-shared-peaks', '4'],
    'complete_overlap0.5': ['--linkage', 'complete', '--min-neighbor-overlap', '0.5'],
    'complete_overlap0.5_shared4': ['--linkage', 'complete', '--min-neighbor-overlap', '0.5', '--min-shared-peaks', '4'],
    'complete_graph': ['--linkage', 'complete', '--linkage-similarity', 'graph'],
    'preset016': [],
    'complete_graph_overlap0.5': ['--linkage', 'complete', '--linkage-similarity', 'graph', '--min-neighbor-overlap', '0.5'],
    'complete_graph_overlap1_smaller': ['--linkage', 'complete', '--linkage-similarity', 'graph', '--min-neighbor-overlap', '1', '--overlap-measure', 'smaller'],
}
ADAPTIVE = {f'adaptive{a}': ['--adaptive-alpha', str(a)] for a in (1e-06, 1e-05, 0.0001, 0.0003, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0)}

binary, indir, labels_path, total, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), Path(sys.argv[5])
names = list(CONFIG) + list(ADAPTIVE) if sys.argv[6] == 'all' else sys.argv[6].split(',')
eps_list = [float(e) for e in (sys.argv[7] if len(sys.argv) > 7 else '0.02,0.05,0.1,0.15,0.2,0.3,0.4,0.5').split(',')]
truth = pd.read_csv(labels_path)
assert not truth.USI.duplicated().any()
done = set()
if out.exists():
    prev = pd.read_csv(out); done = set(zip(prev.config, prev.epsilon))
work = Path(os.environ.get('TMPDIR', '/tmp'))
for name in names:
    extra = CONFIG[name] if name in CONFIG else ADAPTIVE[name]
    for eps in ([0.05] if name in ADAPTIVE else eps_list):  # epsilon unused under adaptive alpha
        if (name, eps) in done: continue
        csv = work / f'{name}_{eps}.csv'
        cmd = [binary, '-p', 'proteomics', '--epsilon', str(eps), *extra, indir, '-o', str(csv)]
        t0 = time.time(); p = subprocess.run(cmd, capture_output=True, text=True); wall = time.time() - t0
        if p.returncode != 0:
            print('FAILED', name, eps, p.stderr[-2000:], flush=True); continue
        c = pd.read_csv(csv, comment='#', usecols=['identifier', 'cluster'])
        r = dict(config=name, epsilon=eps, args=' '.join(extra), wall_s=round(wall, 1), clusters=int(c.loc[c.cluster >= 0, 'cluster'].nunique()),
                 **score(c, truth, total))
        csv.unlink()
        pd.DataFrame([r]).to_csv(out, mode='a', header=not out.exists(), index=False)
        print(name, eps, f"purity={r['purity']:.4f} rate={r['clustering_rate']:.4f} compl={r['identity_completeness']:.4f} pe={r['pair_error']:.4f} {wall:.0f}s", flush=True)
