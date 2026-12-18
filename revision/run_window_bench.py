"""Windowed-default experiment: dense all-pairs GEMM per partition (archived behavior) vs the
exact sorted-mass windowed edge search (windowed_mass_edges + graph_dbscan) routed per
partition by size. Same binary for all configurations (src_win: archived source plus an
env-controlled router; unset = archived code path, verified identical to the archived
binary's assignments). Exclusive node, inputs staged node-locally and verified, page cache
warmed, repeated runs, 1 and all threads. Records per-stage wall times printed by the CLI
(REVISION_STAGE) and peak RSS.

usage: run_window_bench.py DATASET REPEATS THREADS[,THREADS...] CONFIG[,CONFIG...]
CONFIG = dense | win:MIN_N:BLOCK | v013 | v013dense | knn:MIN_N:K | dw:T:CHUNK:K
"""
from pathlib import Path
import hashlib, json, os, platform, re, shutil, subprocess, sys, time
ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
PREV = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
BIN = ROOT / 'target_win/release/redshift-ms'
BIN013 = ROOT / 'target_013/release/redshift-ms'
BINKNN = ROOT / 'bin/redshift-ms-0.1.3-knn-experiment'
BINDW = ROOT / 'bin/redshift-ms-0.1.3-densewin-experiment'
ds, repeats, threads, configs = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(','), sys.argv[4].split(',')
job = os.environ['SLURM_JOB_ID']
OUT = ROOT / 'window_bench' / f'{ds}_{job}'; OUT.mkdir(parents=True)
LOCAL = Path(f'/scratch/tbi/muhlir/window_bench_{job}'); LOCAL.mkdir(parents=True)
try:
    if ds == 'PXD000561':
        idx = {q.name: q for q in Path('/scr/kaldra/muhlir/data/mass_spec_data/PXD000561_mgf').rglob('*.mgf')}
        man = [dict(path=str(idx[l.split('\t')[0]]), bytes=int(l.split('\t')[1])) for l in (ROOT / 'audit/PXD000561/bytes.tsv').read_text().splitlines()]
    else:
        man = [x for x in json.loads((PREV / 'audit_input_manifest.json').read_text()) if x['dataset'] == ds]
    t = time.time()
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(8) as ex: list(ex.map(lambda x: shutil.copyfile(x['path'], LOCAL / Path(x['path']).name), man))
    got = {p.name: p.stat().st_size for p in LOCAL.glob('*.mgf')}
    want = {Path(x['path']).name: x['bytes'] for x in man}
    assert got == want, (len(got), len(want))
    files = sorted(str(p) for p in LOCAL.glob('*.mgf'))
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    (OUT / 'provenance.json').write_text(json.dumps(dict(
        job=job, host=platform.node(), dataset=ds, files=len(files), bytes=sum(got.values()), staging_seconds=time.time() - t,
        binary=str(BIN), binary_sha256=sha(BIN), binary_013_sha256=sha(BIN013), binary_knn_sha256=sha(BINKNN), binary_dw_sha256=sha(BINDW), cpu=next(l for l in Path('/proc/cpuinfo').read_text().splitlines() if l.startswith('model name')).split(':')[1].strip(),
        repeats=repeats, threads=threads, configs=configs), indent=2))
    print('staged', len(files), sum(got.values()), flush=True)
    for rep in range(1, repeats + 1):
        for th in threads:
            for cfg in configs:
                for f in files:
                    with open(f, 'rb') as fh:
                        while fh.read(8 << 20): pass
                name = f'{cfg.replace(":", "_")}_t{th}_r{rep}'; dest = OUT / name; dest.mkdir()
                env = dict(os.environ, RAYON_NUM_THREADS=th, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
                [env.pop(v, None) for v in ('REDSHIFT_WIN_MIN_N', 'REDSHIFT_WIN_BLOCK', 'REDSHIFT_KNN_MIN_N', 'REDSHIFT_KNN_K', 'REDSHIFT_DENSE_WINDOW', 'REDSHIFT_DENSE_CHUNK', 'REDSHIFT_DENSE_K')]
                binary, extra = BIN, []
                if cfg.startswith('win:'):
                    _, mn, b = cfg.split(':'); env.update(REDSHIFT_WIN_MIN_N=mn, REDSHIFT_WIN_BLOCK=b)
                elif cfg == 'v013':  # 0.1.3 release default
                    binary = BIN013
                elif cfg.startswith('knn:'):  # experiment: IVF top-k per partition >= MIN, then exact mass filter
                    _, mn, k = cfg.split(':'); binary = BINKNN; env.update(REDSHIFT_KNN_MIN_N=mn, REDSHIFT_KNN_K=k)
                elif cfg.startswith('dw:'):  # experiment: IVF inside dense mass windows (> T spectra), chunks of C rows, top K
                    _, t_, c_, k_ = cfg.split(':'); binary = BINDW; env.update(REDSHIFT_DENSE_WINDOW=t_, REDSHIFT_DENSE_CHUNK=c_, REDSHIFT_DENSE_K=k_)
                elif cfg == 'v013dense':  # 0.1.3, dense banded path for every partition
                    binary, extra = BIN013, ['--windowed-min-partition', '1000000000']
                cpus = sorted(os.sched_getaffinity(0))[:int(th)]
                cmd = ['/usr/bin/time', '-v', 'taskset', '-c', ','.join(map(str, cpus)), str(binary), '-p', 'proteomics',
                       '--low-mem-threshold', '999999999', *extra, *files, '-o', str(dest / 'clusters.csv')]
                t0 = time.perf_counter()
                with (dest / 'stdout.log').open('w') as so, (dest / 'stderr.log').open('w') as se:
                    r = subprocess.run(cmd, env=env, stdout=so, stderr=se, timeout=6 * 3600)
                wall = time.perf_counter() - t0
                err = (dest / 'stderr.log').read_text()
                stages = {k: float(v) for k, v in re.findall(r'REVISION_STAGE (\S+) ([0-9.]+)', err)}
                rss = int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', err).group(1))
                rec = dict(dataset=ds, config=cfg, threads=int(th), repeat=rep, exit_code=r.returncode, wall=wall, max_rss_kb=rss, **{f'stage_{k}': v for k, v in stages.items()})
                (dest / 'record.json').write_text(json.dumps(rec, indent=2)); assert r.returncode == 0, dest
                if rep > 1 or th != threads[-1]:
                    (dest / 'clusters.csv').unlink()  # keep one output per config for quality scoring
                print(json.dumps(rec), flush=True)
    (OUT / 'COMPLETE').write_text('all runs exit 0\n')
finally:
    shutil.rmtree(LOCAL, ignore_errors=True)
