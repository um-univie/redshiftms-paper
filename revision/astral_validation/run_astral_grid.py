"""Astral option grid on one half of the benchmark (water or methanol runs), scored per run subset.

usage: run_astral_grid.py TOOL BINARY INPUT_DIR HALF OUT.csv CONFIGS EPSILONS
  TOOL      redshift | falcon
  HALF      water | methanol  (runs 001-024 are water, 025-048 methanol extracts)
  CONFIGS   comma-separated names from REDSHIFT / FALCON below

RedshiftMS uses the metabolomics preset of main (unknown charges kept; PRESET overrides the preset) plus the listed options;
Falcon 0.1.3 uses defaults at 20 ppm / 0.05 Da (msrt) or RedshiftMS-matched preprocessing (matched),
optionally with --rt_tol. Rows already in OUT.csv are skipped.
"""
import os, subprocess, sys, time, shutil
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from astral_metrics import truth, load, score

A = '/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/astral_validation'
MATCHED = ['--min_mz', '50', '--min_peaks', '3', '--min_mz_range', '50', '--min_intensity', '0', '--scaling', 'off']
REDSHIFT = {
    'base': [], 'complete': ['--linkage', 'complete'], 'overlap0.5': ['--min-neighbor-overlap', '0.5'],
    'overlap1_smaller': ['--min-neighbor-overlap', '1', '--overlap-measure', 'smaller'],
    'shared4': ['--min-shared-peaks', '4'], 'shared6': ['--min-shared-peaks', '6'],
    'rep0.7': ['--rep-min-cosine', '0.7'], 'minnb3': ['--min-neighbors', '3'], 'exact': ['--exact'],
    'rt10': ['--rt-tolerance', '10'], 'rt30': ['--rt-tolerance', '30'],
    'complete_rt30': ['--linkage', 'complete', '--rt-tolerance', '30'],
    'shared4_rt30': ['--min-shared-peaks', '4', '--rt-tolerance', '30'],
    'complete_shared4': ['--linkage', 'complete', '--min-shared-peaks', '4'],
    'complete_shared4_rt30': ['--linkage', 'complete', '--min-shared-peaks', '4', '--rt-tolerance', '30'],
    'dropunknown': ['--drop-unknown-charge'],
    'complete_exact': ['--linkage', 'complete', '--linkage-similarity', 'exact'],
    'complete_graph': ['--linkage', 'complete', '--linkage-similarity', 'graph'],
    'preset016': [],
    'single': ['--linkage', 'single'],
}
FALCON = {'msrt': ['--precursor_tol', '20', 'ppm', '--fragment_tol', '0.05'],
          'matched': ['--precursor_tol', '20', 'ppm', '--fragment_tol', '0.05', *MATCHED],
          'msrt_rt30': ['--precursor_tol', '20', 'ppm', '--fragment_tol', '0.05', '--rt_tol', '30'],
          'matched_rt30': ['--precursor_tol', '20', 'ppm', '--fragment_tol', '0.05', *MATCHED, '--rt_tol', '30']}

tool, binary, indir, half, out = sys.argv[1:6]
names = sys.argv[6].split(','); eps_list = [float(e) for e in sys.argv[7].split(',')]
runs = sorted(p.stem for p in Path(indir).glob('*.mgf'))
assert len(runs) == 24 and all((int(r[:3]) <= 24) == (half == 'water') for r in runs), runs
t = truth(A, runs); total = len(t)
out = Path(out); done = set()
if out.exists():
    prev = pd.read_csv(out); done = set(zip(prev.config, prev.epsilon))
work = Path(os.environ.get('TMPDIR', '/tmp'))
mgfs = sorted(str(p) for p in Path(indir).glob('*.mgf'))
for name in names:
    for eps in eps_list:
        if (name, eps) in done: continue
        d = work / f'{tool}_{name}_{eps}'; shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        if tool == 'redshift':
            cmd = [binary, '-p', os.environ.get('PRESET', 'metabolomics'), '--epsilon', str(eps), *REDSHIFT[name], indir, '-o', str(d / 'c.csv')]; res = d / 'c.csv'
        else:
            cmd = [binary, *mgfs, 'falcon_out', '--eps', str(eps), *FALCON[name]]; res = d / 'falcon_out.csv'
        t0 = time.time(); p = subprocess.run(cmd, capture_output=True, text=True, cwd=d); wall = time.time() - t0
        if p.returncode != 0:
            print('FAILED', name, eps, p.stderr[-2000:], flush=True); continue
        r = dict(tool=tool, half=half, config=name, epsilon=eps, wall_s=round(wall, 1), total=total, **score(load(res), t, total))
        shutil.rmtree(d)
        pd.DataFrame([r]).to_csv(out, mode='a', header=not out.exists(), index=False)
        print(name, eps, {k: round(v, 4) for k, v in r.items() if isinstance(v, float)}, flush=True)
