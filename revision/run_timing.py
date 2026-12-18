"""EX01-03: exclusive-node matched CPU-budget timings; raw records are append-only."""
import hashlib, json, os, platform, random, re, shutil, subprocess, time
from pathlib import Path
import psutil
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
REPO=Path('/scr/kaldra/muhlir/projects/redshiftms-manuscript')
OUT=ROOT/'timing';OUT.mkdir(exist_ok=True)
BIN=ROOT/'target/release/redshift-ms'
FILES=sorted(Path('/scr/kaldra/muhlir/data/mass_spec_data/PXD023047_mgf').glob('*.mgf'))
assert len(FILES)==18
assert os.environ.get('SLURM_JOB_ID'), 'Timings require the submitted exclusive-node job'
cpus=sorted(os.sched_getaffinity(0));assert len(cpus)>=80
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest() if hasattr(hashlib,'file_digest') else hashlib.sha256(p.read_bytes()).hexdigest()
manifest=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in FILES]
(OUT/'provenance.json').write_text(json.dumps(dict(host=platform.node(),platform=platform.platform(),job=os.environ['SLURM_JOB_ID'],cpus=cpus,inputs=manifest,binary_sha256=sha(BIN),storage='shared /scr/kaldra path; all inputs read before every run to warm page cache',output='cluster assignments only for both tools; no representative spectra',versions=subprocess.check_output(['uv','pip','freeze','--python',str(ROOT/'falcon-env/bin/python')],text=True),cpu_info=Path('/proc/cpuinfo').read_text()),indent=2))

def run(tool,n,rep):
    dest=OUT/f'{tool}_t{n}_r{rep}';dest.mkdir(exist_ok=False)
    # Symmetric warm input cache; no privilege-dependent cache flushing.
    for p in FILES:
        with p.open('rb') as fh:
            while fh.read(8*1024*1024):pass
    env=dict(os.environ,TMPDIR=str(dest),NUMBA_CACHE_DIR=str(ROOT/'numba-cache'),MPLCONFIGDIR=str(ROOT/'mpl'),RAYON_NUM_THREADS=str(n),OMP_NUM_THREADS=str(n),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',LOKY_MAX_CPU_COUNT=str(n))
    if tool=='redshift':
        cmd=[str(BIN),'-p','proteomics','--low-mem-threshold','999999999','--filter-stats',*[str(p) for p in FILES],'-o',str(dest/'clusters.csv')]
    else:
        cmd=['uv','run','--no-project','--python',str(ROOT/'falcon-env/bin/python'),str(REPO/'experiments/falcon_timed.py'),*[str(p) for p in FILES],str(dest/'clusters'),'--work_dir',str(dest/'work')]
    cmd=['taskset','-c',','.join(map(str,cpus[:n])),'/usr/bin/time','-v',*cmd]
    start=time.monotonic(); peak=0;peak_threads=0;status='completed'
    with (dest/'stdout.log').open('w') as so,(dest/'stderr.log').open('w') as se:
        p=subprocess.Popen(cmd,stdout=so,stderr=se,env=env,start_new_session=True)
        parent=psutil.Process(p.pid)
        while p.poll() is None:
            try:
                family=[parent,*parent.children(recursive=True)]
                rss=0;ths=0
                for proc in family:
                    try:rss+=proc.memory_info().rss;ths+=proc.num_threads()
                    except psutil.Error:pass
                peak=max(peak,rss);peak_threads=max(peak_threads,ths)
            except psutil.Error:pass
            if time.monotonic()-start>7200:
                import signal
                os.killpg(p.pid,signal.SIGTERM);status='timeout';p.wait();break
            time.sleep(.02)
    wall=time.monotonic()-start
    stderr=(dest/'stderr.log').read_text()
    stages={}
    for stage,seconds in re.findall(r'REVISION_STAGE (\S+) ([0-9.]+)',stderr):stages[stage]=stages.get(stage,0)+float(seconds)
    record=dict(tool=tool,cpus=n,repeat=rep,warmup=rep==0,wall_seconds=wall,exit_code=p.returncode,status=status if p.returncode==0 else 'failed' if status!='timeout' else status,sampled_process_tree_peak_rss_bytes=peak,peak_threads=peak_threads,stages=stages,command=cmd,directory=str(dest))
    (dest/'record.json').write_text(json.dumps(record,indent=2))
    with (OUT/'records.jsonl').open('a') as fh:fh.write(json.dumps(record)+'\n')
    print(json.dumps(record),flush=True)
    if p.returncode:raise RuntimeError(f'{tool} failed: inspect {dest}')

# Warm-up and five measurements per Redshift CPU budget. Randomized measured order.
for n in [1,2,4,8,16,40,80]:run('redshift',n,0)
cells=[(n,r) for n in [1,2,4,8,16,40,80] for r in range(1,6)]
random.Random(20261109).shuffle(cells)
for n,r in cells:run('redshift',n,r)
# Three repetitions are adequate to expose spread; retain first-run/JIT costs.
# Input cache is warm for both; Falcon package/Numba cache state is recorded by order.
for rep in range(1,4):run('falcon',1,rep)
(OUT/'COMPLETE').write_text('All timing cells completed. Analysis and manuscript integration still required.\n')
