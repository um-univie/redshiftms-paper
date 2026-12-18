"""EX03 representative single-CPU per-stage user-space PMU measurements."""
from pathlib import Path
import hashlib,json,os,subprocess
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109');REPO=Path('/scr/kaldra/muhlir/projects/redshiftms-manuscript');OUT=ROOT/'profile';OUT.mkdir(exist_ok=True)
assert os.environ.get('SLURM_JOB_ID')
files=sorted(Path('/scr/kaldra/muhlir/data/mass_spec_data/PXD023047_mgf').glob('*.mgf'))
(OUT/'provenance.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],cpu=min(os.sched_getaffinity(0)),binary_sha256=hashlib.sha256((ROOT/'target/release/redshift-ms').read_bytes()).hexdigest(),library_sha256=hashlib.sha256((ROOT/'bin/librevision_perf.so').read_bytes()).hexdigest(),counter_scope='user-space only; inherited threads; scaled for time enabled/running; no benchmark timing pooled with EX01/EX02'),indent=2))
for rep in range(1,4):
 for tool in ['redshift','falcon']:
  dest=OUT/f'{tool}_r{rep}';dest.mkdir()
  for f in files:
   with f.open('rb') as fh:
    while fh.read(8*1024*1024):pass
  env=dict(os.environ,LD_PRELOAD=str(ROOT/'bin/librevision_perf.so'),TMPDIR=str(dest),NUMBA_CACHE_DIR=str(ROOT/'numba-cache'),MPLCONFIGDIR=str(ROOT/'mpl'),RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',LOKY_MAX_CPU_COUNT='1')
  cmd=[str(ROOT/'target/release/redshift-ms'),'-p','proteomics','--low-mem-threshold','999999999',*[str(f) for f in files],'-o',str(dest/'clusters.csv')] if tool=='redshift' else ['uv','run','--no-project','--python',str(ROOT/'falcon-env/bin/python'),str(REPO/'experiments/falcon_timed.py'),*[str(f) for f in files],str(dest/'clusters'),'--work_dir',str(dest/'work')]
  cmd=['taskset','-c',str(min(os.sched_getaffinity(0))),*cmd]
  with (dest/'stdout.log').open('w') as so,(dest/'stderr.log').open('w') as se:r=subprocess.run(cmd,env=env,stdout=so,stderr=se,timeout=1800)
  (dest/'record.json').write_text(json.dumps(dict(tool=tool,repeat=rep,exit_code=r.returncode,command=cmd),indent=2));assert r.returncode==0
  print('DONE',tool,rep,flush=True)
(OUT/'COMPLETE').write_text('Three repetitions per tool completed.\n')
