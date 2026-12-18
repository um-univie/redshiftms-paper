"""EX03 follow-up: per-stage Zen 2 L2/L3 counters, same workload and protocol as run_profile.py.

Reuses the 9 November instrumented RedshiftMS binary, Falcon environment and
falcon_timed.py unchanged; only the preloaded counter library differs.
"""
from pathlib import Path
import hashlib,json,os,platform,subprocess
OLD=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
REPO=Path('/scr/kaldra/muhlir/projects/redshiftms-manuscript')
LIB=ROOT/'bin/librevision_perf_zen2.so'
OUT=ROOT/'profile_l2l3';OUT.mkdir(exist_ok=False)
assert os.environ.get('SLURM_JOB_ID')
cpuinfo=Path('/proc/cpuinfo').read_text()
family=int(next(l for l in cpuinfo.splitlines() if l.startswith('cpu family')).split(':')[1])
model=int(next(l for l in cpuinfo.splitlines() if l.startswith('model\t')).split(':')[1])
# Raw encodings are only valid for Zen 2; refuse to record numbers on any other core.
assert 'AuthenticAMD' in cpuinfo and family==0x17 and model==0x31,(family,model)
files=sorted(Path('/scr/kaldra/muhlir/data/mass_spec_data/PXD023047_mgf').glob('*.mgf'))
assert len(files)==18,len(files)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
(OUT/'provenance.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],host=platform.node(),cpu_family=family,cpu_model=model,cpu=min(os.sched_getaffinity(0)),binary_sha256=sha(OLD/'target/release/redshift-ms'),library_sha256=sha(LIB),library_source_sha256=sha(REPO/'experiments/perf_stages_zen2.c'),perf_event_paranoid=Path('/proc/sys/kernel/perf_event_paranoid').read_text().strip(),events={'L2_dc_accesses':'raw 0x60 umask 0xC8','L2_dc_misses':'raw 0x64 umask 0x08','L1D_fill_from_L3':'raw 0x43 umask 0x02','L1D_fill_beyond_L3':'raw 0x43 umask 0x58'},counter_scope='user-space only; inherited threads; scaled for time enabled/running; no timing pooled with EX01/EX02'),indent=2))
for rep in range(1,4):
 for tool in ['redshift','falcon']:
  dest=OUT/f'{tool}_r{rep}';dest.mkdir()
  for f in files:
   with f.open('rb') as fh:
    while fh.read(8*1024*1024):pass
  env=dict(os.environ,LD_PRELOAD=str(LIB),TMPDIR=str(dest),NUMBA_CACHE_DIR=str(OLD/'numba-cache'),MPLCONFIGDIR=str(OLD/'mpl'),RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',LOKY_MAX_CPU_COUNT='1')
  cmd=[str(OLD/'target/release/redshift-ms'),'-p','proteomics','--low-mem-threshold','999999999',*[str(f) for f in files],'-o',str(dest/'clusters.csv')] if tool=='redshift' else ['uv','run','--no-project','--python',str(OLD/'falcon-env/bin/python'),str(REPO/'experiments/falcon_timed.py'),*[str(f) for f in files],str(dest/'clusters'),'--work_dir',str(dest/'work')]
  cmd=['taskset','-c',str(min(os.sched_getaffinity(0))),*cmd]
  with (dest/'stdout.log').open('w') as so,(dest/'stderr.log').open('w') as se:r=subprocess.run(cmd,env=env,stdout=so,stderr=se,timeout=1800)
  (dest/'record.json').write_text(json.dumps(dict(tool=tool,repeat=rep,exit_code=r.returncode,command=cmd),indent=2));assert r.returncode==0
  err=(dest/'stderr.log').read_text()
  assert 'REVISION_PERF_UNAVAILABLE' not in err,'counter unavailable: see '+str(dest/'stderr.log')
  assert err.count('REVISION_PERF ')>=12,'too few counter readings'
  print('DONE',tool,rep,flush=True)
(OUT/'COMPLETE').write_text('Three repetitions per tool completed.\n')
