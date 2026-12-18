"""Why does RedshiftMS scale sub-linearly on a large dataset? Per-stage wall time, process CPU
time and user-space counters (cycles, instructions, L1D/L2; accumulating library, pass A) at
1..48 threads on PXD021518, in-memory ingest and the default low-memory ingest.

Binary: target_win (archived 0.1.2 source + env-controlled windowed route; prints per-stage
wall times and calls revision_perf_mark at stage boundaries), run with the 0.1.3 routing
(REDSHIFT_WIN_MIN_N=256, REDSHIFT_WIN_BLOCK=256). Inputs staged node-locally and verified.
Thread budget: affinity to the first N logical CPUs (topology recorded) + RAYON_NUM_THREADS.
"""
from pathlib import Path
import json, os, platform, shutil, subprocess, sys, time
ROOT = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
PREV = Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
BIN = ROOT / 'target_win/release/redshift-ms'
LIB = ROOT / 'bin/librevision_perf_haswell_accum.so'
job = os.environ['SLURM_JOB_ID']
OUT = ROOT / 'scaling_profile' / job; OUT.mkdir(parents=True)
LOCAL = Path(f'/scratch/tbi/muhlir/scaling_profile_{job}'); INDIR = LOCAL / 'in'; INDIR.mkdir(parents=True)
threads = [int(t) for t in sys.argv[1].split(',')]; repeats = int(sys.argv[2])
modes = sys.argv[3].split(',') if len(sys.argv) > 3 else ['inmem', 'lowmem']  # inmem = file list, inmem_dir = directory input (parallel files)
try:
    man = [x for x in json.loads((PREV / 'audit_input_manifest.json').read_text()) if x['dataset'] == 'PXD021518']
    for x in man: shutil.copyfile(x['path'], INDIR / Path(x['path']).name)
    got = {p.name: p.stat().st_size for p in INDIR.glob('*.mgf')}
    assert got == {Path(x['path']).name: x['bytes'] for x in man}
    files = sorted(str(p) for p in INDIR.glob('*.mgf'))
    (OUT / 'topology.txt').write_text(subprocess.run(['lscpu', '-e=CPU,CORE,SOCKET,NODE'], capture_output=True, text=True).stdout
                                      + subprocess.run(['lscpu'], capture_output=True, text=True).stdout)
    cpus_all = sorted(os.sched_getaffinity(0))
    (OUT / 'provenance.json').write_text(json.dumps(dict(job=job, host=platform.node(), files=len(files), bytes=sum(got.values()),
        threads=threads, repeats=repeats, modes=modes, binary=str(BIN), library=str(LIB)), indent=2))
    for rep in range(0, repeats + 1):  # rep 0 = warm-up (not analysed)
        for mode in modes:
            for th in threads:
                for f in files:
                    with open(f, 'rb') as fh:
                        while fh.read(8 << 20): pass
                dest = OUT / f'{mode}_t{th}_r{rep}'; dest.mkdir()
                env = dict(os.environ, LD_PRELOAD=str(LIB), REVISION_PERF_SET='A', RAYON_NUM_THREADS=str(th),
                           REDSHIFT_WIN_MIN_N='256', REDSHIFT_WIN_BLOCK='256')
                extra = ['--low-mem-threshold', '999999999'] if mode.startswith('inmem') else ['--spill-dir', str(LOCAL / f'spill_{mode}_{th}_{rep}')]
                inputs = [str(INDIR)] if mode.endswith('_dir') else files
                cmd = ['/usr/bin/time', '-v', 'taskset', '-c', ','.join(map(str, cpus_all[:th])), str(BIN), '-p', 'proteomics', *extra, *inputs, '-o', str(dest / 'clusters.csv')]
                t0 = time.perf_counter()
                with (dest / 'stdout.log').open('w') as so, (dest / 'stderr.log').open('w') as se:
                    r = subprocess.run(cmd, env=env, stdout=so, stderr=se, timeout=4 * 3600)
                (dest / 'record.json').write_text(json.dumps(dict(mode=mode, threads=th, repeat=rep, exit_code=r.returncode, wall=time.perf_counter() - t0), indent=2))
                assert r.returncode == 0, dest
                (dest / 'clusters.csv').unlink()
                shutil.rmtree(LOCAL / f'spill_{mode}_{th}_{rep}', ignore_errors=True)
                print('done', mode, th, rep, flush=True)
    (OUT / 'COMPLETE').write_text('ok\n')
finally:
    shutil.rmtree(LOCAL, ignore_errors=True)
