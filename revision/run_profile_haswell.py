"""EX03 complete per-stage cache profile (IPC, L1D, L2, LLC) on Haswell-EP, one exclusive node.

Same workload and protocol as run_profile.py (PXD023047, one pinned CPU, page cache
warmed, 9 November instrumented binaries reused unchanged); counters split into two
passes (A: L1D+L2, B: LLC) so no event is multiplexed. Three repetitions per tool/pass.
"""
from pathlib import Path
import hashlib,json,os,platform,subprocess
OLD=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109')
ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123')
REPO=Path('/scr/kaldra/muhlir/projects/redshiftms-manuscript')
LIB=ROOT/'bin/librevision_perf_haswell.so'
OUT=ROOT/'profile_haswell';OUT.mkdir(exist_ok=False)
assert os.environ.get('SLURM_JOB_ID')
cpuinfo=Path('/proc/cpuinfo').read_text()
family=int(next(l for l in cpuinfo.splitlines() if l.startswith('cpu family')).split(':')[1])
model=int(next(l for l in cpuinfo.splitlines() if l.startswith('model\t')).split(':')[1])
# Raw L2_RQSTS umasks are Haswell-specific; refuse any other core.
assert 'GenuineIntel' in cpuinfo and family==6 and model==63,(family,model)
files=sorted(Path('/scr/kaldra/muhlir/data/mass_spec_data/PXD023047_mgf').glob('*.mgf'))
assert len(files)==18,len(files)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
(OUT/'provenance.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],host=platform.node(),cpu_model_name=next(l for l in cpuinfo.splitlines() if l.startswith('model name')).split(':')[1].strip(),cpu_family=family,cpu_model=model,cpu=min(os.sched_getaffinity(0)),binary_sha256=sha(OLD/'target/release/redshift-ms'),library_sha256=sha(LIB),library_source_sha256=sha(REPO/'experiments/perf_stages_haswell.c'),perf_event_paranoid=Path('/proc/sys/kernel/perf_event_paranoid').read_text().strip(),passes={'A':'cycles, instructions, L1D read access/miss (generic), L2_RQSTS.ALL_DEMAND_DATA_RD raw 0x24/0xE1, L2_RQSTS.DEMAND_DATA_RD_MISS raw 0x24/0x21','B':'cycles, instructions, LLC read access/miss (generic HW_CACHE_LL)'},counter_scope='user-space only; inherited threads; scaled for time enabled/running; not pooled with EX01/EX02 timings'),indent=2))
for rep in range(1,4):
 for pas in ['A','B']:
  for tool in ['redshift','falcon']:
   dest=OUT/f'{tool}_{pas}_r{rep}';dest.mkdir()
   for f in files:
    with f.open('rb') as fh:
     while fh.read(8*1024*1024):pass
   env=dict(os.environ,LD_PRELOAD=str(LIB),REVISION_PERF_SET=pas,TMPDIR=str(dest),NUMBA_CACHE_DIR=str(OLD/'numba-cache'),MPLCONFIGDIR=str(OLD/'mpl'),RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',LOKY_MAX_CPU_COUNT='1')
   cmd=[str(OLD/'target/release/redshift-ms'),'-p','proteomics','--low-mem-threshold','999999999',*[str(f) for f in files],'-o',str(dest/'clusters.csv')] if tool=='redshift' else ['uv','run','--no-project','--python',str(OLD/'falcon-env/bin/python'),str(REPO/'experiments/falcon_timed.py'),*[str(f) for f in files],str(dest/'clusters'),'--work_dir',str(dest/'work')]
   cmd=['taskset','-c',str(min(os.sched_getaffinity(0))),*cmd]
   with (dest/'stdout.log').open('w') as so,(dest/'stderr.log').open('w') as se:r=subprocess.run(cmd,env=env,stdout=so,stderr=se,timeout=3600)
   (dest/'record.json').write_text(json.dumps(dict(tool=tool,counter_pass=pas,repeat=rep,exit_code=r.returncode,command=cmd),indent=2));assert r.returncode==0
   err=(dest/'stderr.log').read_text()
   assert 'REVISION_PERF_UNAVAILABLE' not in err,'counter unavailable: see '+str(dest/'stderr.log')
   print('DONE',tool,pas,rep,flush=True)
(OUT/'COMPLETE').write_text('Three repetitions per tool and counter pass completed.\n')
