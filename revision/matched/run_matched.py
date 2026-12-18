"""RedshiftMS epsilon sweep under one preset, scored against peptide labels, with chaining diagnostics.

usage: run_matched.py BINARY PRESET INPUT_DIR LABELS.csv TOTAL OUT.csv CONFIGS EPSILONS [KEEP_DIR]

PRESET 'default' is Falcon 0.1.3's configuration (same preprocessing, 20 ppm, 0.05 Da, 800-d hash,
single linkage, min_samples 2); the configs below change only how links become clusters.
Scores follow experiments/reanalyze.score. Diagnostics: number of clusters, largest cluster, and the
fraction of clusters with >= 2 labelled members that contain more than one peptide (mixed clusters).
Rows already present in OUT.csv are skipped. With KEEP_DIR, cluster assignments are kept there.
"""
import os, shutil, subprocess, sys, time
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from reanalyze import score

CONFIG = {
    'single': ['--linkage', 'single'],
    'complete_exact': ['--linkage', 'complete', '--linkage-similarity', 'exact'],
    'complete_graph': ['--linkage', 'complete', '--linkage-similarity', 'graph'],
    'overlap0.5': ['--linkage', 'single', '--min-neighbor-overlap', '0.5'],
    'preset': [],
}

def diagnostics(c, truth):
    c = c[c.cluster >= 0]
    sizes = c.groupby('cluster').size()
    j = c.merge(truth[['USI', 'PeptideSequence']], left_on='identifier', right_on='USI')
    lab = j.groupby('cluster').PeptideSequence.agg(['size', 'nunique'])
    lab = lab[lab['size'] >= 2]
    mixed = lab[lab['nunique'] > 1]
    return dict(clusters=int(len(sizes)), max_cluster=int(sizes.max()) if len(sizes) else 0,
                p99_cluster=float(sizes.quantile(.99)) if len(sizes) else 0.0,
                labelled_clusters=int(len(lab)), mixed_cluster_fraction=len(mixed) / len(lab) if len(lab) else float('nan'),
                peptides_per_mixed_cluster=float(mixed['nunique'].mean()) if len(mixed) else 0.0)

binary, preset, indir, labels_path, total, out = sys.argv[1:7]
total = int(total); out = Path(out)
names = sys.argv[7].split(','); eps_list = [float(e) for e in sys.argv[8].split(',')]
keep = Path(sys.argv[9]) if len(sys.argv) > 9 else None
truth = pd.read_csv(labels_path)
assert not truth.USI.duplicated().any()
done = set()
if out.exists():
    prev = pd.read_csv(out); done = set(zip(prev.config, prev.epsilon))
work = Path(os.environ.get('TMPDIR', '/tmp'))
for name in names:
    for eps in eps_list:
        if (name, eps) in done: continue
        csv = work / f'{preset}_{name}_{eps}.csv'
        cmd = [binary, '-p', preset, '--epsilon', str(eps), *CONFIG[name], indir, '-o', str(csv)]
        t0 = time.time(); p = subprocess.run(cmd, capture_output=True, text=True); wall = time.time() - t0
        if p.returncode != 0:
            print('FAILED', name, eps, p.stderr[-2000:], flush=True); continue
        c = pd.read_csv(csv, comment='#', usecols=['identifier', 'cluster'])
        r = dict(preset=preset, config=name, epsilon=eps, args=' '.join(CONFIG[name]), wall_s=round(wall, 1),
                 **score(c, truth, total), **diagnostics(c, truth))
        if keep: keep.mkdir(parents=True, exist_ok=True); shutil.move(str(csv), keep / csv.name)
        else: csv.unlink()
        pd.DataFrame([r]).to_csv(out, mode='a', header=not out.exists(), index=False)
        print(name, eps, f"purity={r['purity']:.4f} rate={r['clustering_rate']:.4f} pe={r['pair_error']:.5f} "
              f"mixed={r['mixed_cluster_fraction']:.4f} max={r['max_cluster']} {wall:.0f}s", flush=True)
