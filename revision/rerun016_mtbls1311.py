"""MTBLS1311 reference-mapped subset with RedshiftMS 0.1.6 and Falcon.

Reruns the EX05 analysis with the released metabolomics preset of RedshiftMS
0.1.6 and adds Falcon on the same spectra. Labels, scan export and scoring are
the frozen ones of EX05 (score_mtbls1311.score); nothing here is tuned on the
scores. The plan file is written before any clustering run.

Falcon requires a precursor charge, and no MTBLS1311 spectrum has one. For
Falcon only, every spectrum gets charge 1. Polarities are clustered separately,
so all spectra in a run share that charge and are bucketed by precursor m/z
as before. RedshiftMS keeps unknown charges by default in 0.1.6.

Configurations:
  redshift016_preset       : -p metabolomics (complete linkage, eps 0.3), primary
  redshift016_eps{e}       : -p metabolomics --epsilon e
  redshift016_single_eps{e}: the same with --linkage single (first run separately, metrics_single.csv)
  falcon_defaults_eps{e}   : Falcon 0.1.3 defaults (20 ppm, 0.05 Da), eps e; eps 0.1 is Falcon's default
  falcon_matched_eps{e}    : Falcon with the RedshiftMS metabolomics preprocessing, as for Astral
"""
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from score_mtbls1311 import check, read, score  # noqa: E402

PREP = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/prepared')
LABELS = Path('/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-labels-20261110/annotations')
A = Path('/scr/kaldra/muhlir/artifacts')
REDSHIFT = A / 'redshiftms-revision-20261127/bin/redshift-ms-0.1.6-a74736a'
REDSHIFT_SHA = '7d40ee4618ae7e0dccf3ae0df96d23b0f6d7c77de613337d3a385e55b141a112'
FALCON = A / 'redshiftms-revision-20261109/falcon-env/bin/falcon'
OUT = A / 'redshiftms-mtbls1311-016-20261218'
EPSILONS = [0.1, 0.2, 0.3, 0.5]
FALCON_MATCHED = ['--min_mz', '50', '--min_peaks', '3', '--min_mz_range', '50',
                  '--min_intensity', '0', '--scaling', 'off']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def falcon_mgf(src, dst):
    """Copy an MGF, giving each spectrum charge 1 and a USI-compatible title."""
    stem = src.name[:-len('.mgf')]
    out, scan = [], None
    for line in src.read_text().splitlines():
        if line.startswith('SCANS='):
            scan = line.split('=', 1)[1]
        if line.startswith('TITLE='):
            continue
        if line == 'END IONS':
            assert scan is not None
            out[begin + 1:begin + 1] = [f'TITLE={stem}:scan:{scan}', 'CHARGE=1+']
            scan = None
        if line == 'BEGIN IONS':
            begin = len(out)
        out.append(line)
    dst.write_text('\n'.join(out) + '\n')


def main():
    check()
    assert os.environ.get('SLURM_JOB_ID'), 'Submit a scheduled compute job'
    assert sha(REDSHIFT) == REDSHIFT_SHA
    OUT.mkdir(exist_ok=False)
    runs = {}
    for mode, tag in [('positive', 'POS'), ('negative', 'NEG')]:
        mgfs = sorted(PREP.glob(f'SWATH-{tag}-MODE-*.mgf'))
        assert len(mgfs) == 3
        fdir = OUT / 'falcon_inputs' / mode
        fdir.mkdir(parents=True)
        for m in mgfs:
            falcon_mgf(m, fdir / m.name)
        runs[(mode, 'redshift016_preset')] = [str(REDSHIFT), '-p', 'metabolomics', *map(str, mgfs)]
        for e in EPSILONS:
            runs[(mode, f'redshift016_eps{e}')] = [str(REDSHIFT), '-p', 'metabolomics', '--epsilon', str(e), *map(str, mgfs)]
            runs[(mode, f'redshift016_single_eps{e}')] = [str(REDSHIFT), '-p', 'metabolomics', '--linkage', 'single',
                                                          '--epsilon', str(e), *map(str, mgfs)]
            fin = sorted(str(p) for p in fdir.glob('*.mgf'))
            runs[(mode, f'falcon_defaults_eps{e}')] = [str(FALCON), *fin, 'falcon_out', '--eps', str(e)]
            runs[(mode, f'falcon_matched_eps{e}')] = [str(FALCON), *fin, 'falcon_out', '--eps', str(e), *FALCON_MATCHED]
    plan = dict(job=os.environ['SLURM_JOB_ID'], redshift_sha256=REDSHIFT_SHA, falcon=str(FALCON),
                script_sha256=sha(__file__), primary='redshift016_preset vs falcon_defaults_eps0.1, RT window 10 s',
                commands={f'{m}/{c}': cmd for (m, c), cmd in runs.items()},
                note='Falcon inputs carry charge 1 on every spectrum; labels and scoring unchanged from EX05.')
    (OUT / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')

    scanmap = read(PREP / 'spectrum_map.csv')
    raw = {m: sum(r['polarity'] == m for r in scanmap) for m in ['positive', 'negative']}
    labels = {w: read(LABELS / f'labels_rt{w}s.csv') for w in [5, 10, 20]}
    rows = []
    for (mode, config), cmd in runs.items():
        d = OUT / 'runs' / mode / config
        d.mkdir(parents=True)
        if config.startswith('redshift'):
            cmd = cmd + ['-o', str(d / 'clusters.csv')]
        t0 = time.perf_counter()
        with (d / 'run.log').open('w') as log:
            res = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=d)
        wall = time.perf_counter() - t0
        assert res.returncode == 0, (mode, config, (d / 'run.log').read_text()[-2000:])
        path = d / ('clusters.csv' if config.startswith('redshift') else 'falcon_out.csv')
        assignments = read(path)
        ids = {r['identifier'] for r in scanmap if r['polarity'] == mode}
        got = {r['identifier'] for r in assignments}
        assert got <= ids, (config, list(got - ids)[:3])
        for w, lab in labels.items():
            sel = [r for r in lab if r['polarity'] == mode]
            rows.append(dict(polarity=mode, config=config, rt_window_seconds=w, wall_seconds=round(wall, 3),
                             **score(assignments, sel, raw[mode])))
        for junk in d.glob('*.parquet'):
            junk.unlink()
        print(mode, config, f'{wall:.2f}s', flush=True)
    with (OUT / 'metrics.csv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print((OUT / 'metrics.csv').read_text())


if __name__ == '__main__':
    main()
