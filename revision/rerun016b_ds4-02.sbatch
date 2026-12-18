#!/bin/bash
# RedshiftMS 0.1.6 (final, core 3db9017) reruns of the proteomics-preset timings on ds4-02 (same hardware as
# the paper's benchmark node ds4-01: dual Xeon Gold 6230, 80 threads; ds4-01 is drained), exclusive,
# node-local inputs verified first. 0.1.5 and the frozen 0.1.6 build run the same day for reference.
# Same protocol as rerun015_ds4.sbatch; 0.1.6 changes the proteomics preset (complete linkage
# on graph similarities, epsilon 0.3), so every -p proteomics timing is repeated. The default
# preset (PXD000561 scaling series) is unchanged and not rerun.
#  1. Comparison table: PXD023047 and PXD021518, hashed and --exact, 1 warm-up + 10 runs
#     (0.1.6) and 1 + 5 (0.1.5, same day).
#  2. Thread sweep, PXD023047 hashed, 1/2/4/8/16/40/80 threads, 1 warm-up + 5 runs (0.1.6).
#  3. Full PXD000561 selection, proteomics preset, low-memory ingest, hashed: 1 warm-up + 3 runs
#     each of 0.1.6 and 0.1.5 (cost of complete linkage at scale).
#SBATCH --job-name=rerun016b
#SBATCH --chdir=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=24:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/rerun016b-%j.log
set -euo pipefail
L=/scratch/tbi/muhlir/oxidems_bench_data
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OUT=$A/rerun016b/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/rerun016b_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
MEASURE=/scr/kaldra/muhlir/projects_old/oxidems/redshiftms-paper/slurm/measure_anon_rss.sh
declare -A BIN=([v016]=${V016_BIN:-/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/bin/redshift-ms-a95802b-core3db9017}
                [v016frozen]=${V016FROZEN_BIN:-/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/bin/redshift-ms-a95802b-core2528f22}
                [v015]=$A/bin/redshift-ms-0.1.5)
for k in v016 v016frozen v015; do cp ${BIN[$k]} $W/redshift-$k; BIN[$k]=$W/redshift-$k; done
{ hostname; lscpu | grep -E 'Model name|^CPU\(s\)'; for k in v016 v016frozen v015; do echo "$k $(sha256sum ${BIN[$k]})"; ${BIN[$k]} --version; done; } > $OUT/provenance.txt
# stage PXD023047 and the PXD000561 list on this node (verified against the audit manifests below)
python3 - $L <<'PY2'
import json, shutil, sys
from pathlib import Path
L = Path(sys.argv[1])
m = [e for e in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if e['dataset'] == 'PXD023047']
(L / 'PXD023047').mkdir(exist_ok=True)
for e in m:
    t = L / 'PXD023047' / Path(e['path']).name
    if not t.exists() or t.stat().st_size != e['bytes']: shutil.copy(e['path'], t)
(L / 'pxd561_all_mgf.txt').write_text('\n'.join(sorted(str(p) for p in (L / 'PXD000561_mgf').rglob('*.mgf'))) + '\n')
PY2

# ---- verify inputs and build the PXD000561 fractions ----
uv run --no-project python - "$L" "$OUT" "$W" <<'PY'
import json,sys,random
from pathlib import Path
L,out,W=map(Path,sys.argv[1:])
m=json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json'))
res={}
for ds in ['PXD023047','PXD021518']:
    want={Path(x['path']).name:x['bytes'] for x in m if x['dataset']==ds}
    got={p.name:p.stat().st_size for p in (L/ds).rglob('*.mgf')}
    assert got==want,(ds,len(got),len(want))
    res[ds]=dict(files=len(got),bytes=sum(got.values()))
want={l.split('\t')[0]:int(l.split('\t')[1]) for l in open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/audit/PXD000561/bytes.tsv').read().splitlines()}
local={p.name:p for p in (L/'PXD000561_mgf').rglob('*.mgf')}
assert {k:v.stat().st_size for k,v in local.items()}==want
lines=[l.strip() for l in open(L/'pxd561_all_mgf.txt')]
assert len(lines)==2211 and {Path(l).name for l in lines}==set(want)
for frac in [20,40,60,80,100]:
    random.seed(42); x=list(lines); random.shuffle(x); sel=x[:2211*frac//100]
    d=W/f'frac_{frac}'; d.mkdir()
    for l in sel: (d/Path(l).name).symlink_to(local[Path(l).name])
    (out/f'frac_{frac}_files.txt').write_text('\n'.join(Path(l).name for l in sel)+'\n')
    res[f'PXD000561_frac{frac}']=dict(files=len(sel),bytes=sum(want[Path(l).name] for l in sel))
(out/'inputs_verified.json').write_text(json.dumps(res,indent=1)); print(res)
PY

# ---- 1+2: comparison table and thread sweep ----
echo "dataset,binary,mode,threads,rep,wall_s,max_rss_kb" > $OUT/table_times.csv
run() { # ds bin mode threads rep [extra...]
  local ds=$1 b=$2 mode=$3 th=$4 rep=$5; shift 5; local d=$W/run; rm -rf $d; mkdir -p $d
  local ex=("$@"); [ $mode = exact ] && ex+=(--exact)
  local inp=$L/$ds; [[ $ds = /* ]] && inp=$ds
  ( cd $d && RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o $d/time.txt taskset -c 0-$((th-1)) \
      ${BIN[$b]} -p proteomics "${ex[@]}" $inp -o out.csv > run.log 2>&1 )
  read wall rss < $d/time.txt; echo "$ds,$b,$mode,$th,$rep,$wall,$rss" | tee -a $OUT/table_times.csv
  [ $rep = 1 ] && cp $d/out.csv $OUT/table_$(basename $ds)_${b}_${mode}_t${th}.csv; true; }
for ds in PXD023047 PXD021518; do
  for mode in hashed exact; do
    for rep in $(seq 0 10); do run $ds v016 $mode 80 $rep; done
    for rep in $(seq 0 5); do run $ds v016frozen $mode 80 $rep; done
    for rep in $(seq 0 5); do run $ds v015 $mode 80 $rep; done
  done
done
for th in 1 2 4 8 16 40 80; do for rep in $(seq 0 5); do run PXD023047 v016 hashed $th $rep; done; done
# thread scaling on the full PXD000561 selection (final build), 1 warm-up shared with section 3
for th in 10 20 40 80; do for rep in 1 2; do
  rm -rf $W/spill; mkdir -p $W/spill
  run $W/frac_100 v016 hashed $th $rep --low-mem-threshold 0 --spill-dir $W/spill
done; done

# ---- 3: full PXD000561 selection, proteomics preset, low-mem hashed ----
for b in v016 v016frozen v015; do for rep in 0 1 2 3; do
  rm -rf $W/spill; mkdir -p $W/spill
  run $W/frac_100 $b hashed 80 $rep --low-mem-threshold 0 --spill-dir $W/spill
done; done
touch $OUT/COMPLETE
