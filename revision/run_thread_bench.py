"""Thread scaling, old vs new 0.1.3 ingest/write code (release binaries, wall time + peak RSS).

usage: run_thread_bench.py DATASET THREADS REPEATS MODES BINARIES
  MODES     comma list of inmem_list | inmem_dir | lowmem_dir (lowmem = CLI default above 200k spectra)
  BINARIES  comma list of name=path
Inputs staged node-locally (or the node's own verified copy) and checked by name + bytes.
Every run: page cache warmed, affinity to the first N logical CPUs, RAYON_NUM_THREADS=N.
Rep 0 is a warm-up. One output per (binary, mode) at the highest thread count is kept and
checked for identical cluster membership across binaries and modes.
"""
from pathlib import Path
import csv, json, os, platform, re, shutil, subprocess, sys, time
ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
PREV = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
ds, threads, repeats, modes = sys.argv[1], [int(t) for t in sys.argv[2].split(',')], int(sys.argv[3]), sys.argv[4].split(',')
bins = dict(x.split('=', 1) for x in sys.argv[5].split(','))
job = os.environ['SLURM_JOB_ID']
OUT = ROOT / 'thread_bench' / f'{ds}_{job}'; OUT.mkdir(parents=True)
LOCAL = Path(f'/scratch/tbi/muhlir/thread_bench_{job}'); INDIR = LOCAL / 'in'; INDIR.mkdir(parents=True)
try:
    if ds == 'PXD000561':
        want = {l.split('\t')[0]: int(l.split('\t')[1]) for l in (ROOT / 'audit/PXD000561/bytes.tsv').read_text().splitlines()}
        src = {p.name: p for p in Path('/scr/kaldra/muhlir/data/mass_spec_data/PXD000561_mgf').rglob('*.mgf')}
        local_copy = Path('/scratch/tbi/muhlir/oxidems_bench_data/PXD000561_mgf')
        if local_copy.exists(): src = {p.name: p for p in local_copy.rglob('*.mgf')}
    else:
        man = [x for x in json.loads((PREV / 'audit_input_manifest.json').read_text()) if x['dataset'] == ds]
        want = {Path(x['path']).name: x['bytes'] for x in man}; src = {Path(x['path']).name: Path(x['path']) for x in man}
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(8) as ex: list(ex.map(lambda n: shutil.copyfile(src[n], INDIR / n), want))
    got = {p.name: p.stat().st_size for p in INDIR.glob('*.mgf')}; assert got == want, (len(got), len(want))
    files = sorted(str(p) for p in INDIR.glob('*.mgf'))
    sha = lambda p: subprocess.run(['sha256sum', p], capture_output=True, text=True).stdout.split()[0]
    (OUT / 'provenance.json').write_text(json.dumps(dict(job=job, host=platform.node(), dataset=ds, files=len(files), bytes=sum(got.values()),
        threads=threads, repeats=repeats, modes=modes, binaries={k: dict(path=v, sha256=sha(v)) for k, v in bins.items()},
        topology=subprocess.run(['lscpu'], capture_output=True, text=True).stdout), indent=2))
    cpus = sorted(os.sched_getaffinity(0))
    rows = []
    for rep in range(0, repeats + 1):
        for th in threads:
            for mode in modes:
                for name, b in bins.items():
                    for f in files:
                        with open(f, 'rb') as fh:
                            while fh.read(8 << 20): pass
                    d = LOCAL / 'run'; shutil.rmtree(d, ignore_errors=True); d.mkdir()
                    inputs = files if mode == 'inmem_list' else [str(INDIR)]
                    extra = ['--low-mem-threshold', '999999999'] if mode.startswith('inmem') else ['--spill-dir', str(d / 'spill')]
                    cmd = ['/usr/bin/time', '-v', 'taskset', '-c', ','.join(map(str, cpus[:th])), b, '-p', 'proteomics', *extra, *inputs, '-o', str(d / 'out.csv')]
                    t0 = time.perf_counter()
                    r = subprocess.run(cmd, env=dict(os.environ, RAYON_NUM_THREADS=str(th)), capture_output=True, text=True, timeout=6 * 3600)
                    wall = time.perf_counter() - t0
                    assert r.returncode == 0, (name, mode, th, r.stderr[-2000:])
                    rss = int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', r.stderr).group(1))
                    sysT = float(re.search(r'System time \(seconds\): ([0-9.]+)', r.stderr).group(1)); usr = float(re.search(r'User time \(seconds\): ([0-9.]+)', r.stderr).group(1))
                    row = dict(dataset=ds, binary=name, mode=mode, threads=th, repeat=rep, wall=wall, user=usr, sys=sysT, max_rss_kb=rss)
                    rows.append(row); print(json.dumps(row), flush=True)
                    with (OUT / 'times.csv').open('a') as fh:
                        w = csv.DictWriter(fh, fieldnames=list(row)); fh.tell() == 0 and w.writeheader(); w.writerow(row)
                    if rep == 1 and th == max(threads): shutil.copyfile(d / 'out.csv', OUT / f'{name}_{mode}.csv')
    # cluster-membership equivalence across all kept outputs
    def groups(p):
        g = {}
        for row in csv.reader(l for l in open(p) if not l.startswith('#')):
            if row[0] == 'identifier': continue
            g.setdefault(row[-1], set()).add(row[0])
        return {frozenset(v) for k, v in g.items() if k not in ('-1', '')}
    outs = sorted(OUT.glob('*_*.csv')); outs = [o for o in outs if o.name != 'times.csv']
    ref = groups(outs[0])
    eq = {o.stem: groups(o) == ref for o in outs}
    (OUT / 'equivalence.json').write_text(json.dumps(dict(reference=outs[0].stem, identical=eq), indent=2))
    print(eq, flush=True)
    (OUT / 'COMPLETE').write_text('ok\n')
finally:
    shutil.rmtree(LOCAL, ignore_errors=True)
