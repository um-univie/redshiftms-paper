#!/bin/bash
# Thread scaling on the paper's benchmark node (ds4-01, Xeon Gold 6230, 80 logical CPUs).
#  - RedshiftMS 0.1.3 candidate: PXD021518 at 1,2,4,8,16,40,80 threads (warm-up + 3 repeats);
#    PXD000561 (full scaling selection) at 4,8,16,40,80 threads (warm-up at 80 + 1 repeat).
#  - Falcon 0.1.3, paper invocation: PXD023047 at 1,2,4,8,16,40,80 threads (warm-up + 2).
# Thread budget = affinity (taskset to the first N logical CPUs) plus RAYON/NUMBA/OMP thread
# counts. Inputs verified (names + bytes) before any run. Wall time and peak RSS via /usr/bin/time.
#SBATCH --job-name=ds4-scaling
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=14:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/ds4-scaling-%j.log
set -euo pipefail
L=/scratch/tbi/muhlir/oxidems_bench_data
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OUT=$A/ds4_scaling/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/ds4_scaling_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
BIN=$A/bin/redshift-ms-0.1.3-candidate
MAMBA="$L/ms-cluster-benchmark/.bin/micromamba"; export MAMBA_ROOT_PREFIX="$L/ms-cluster-benchmark/.micromamba"
{ lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Core|Socket'; sha256sum $BIN; $BIN --version; } > $OUT/provenance.txt
uv run --no-project python - "$L" "$OUT" "$A" <<'PY'
import json,sys
from pathlib import Path
L,out,A=Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3])
m=json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json'))
res={}
for ds in ['PXD023047','PXD021518']:
    want={Path(x['path']).name:x['bytes'] for x in m if x['dataset']==ds}
    got={p.name:p.stat().st_size for p in (L/ds).glob('*.mgf')}
    assert got==want,(ds,len(got),len(want)); res[ds]=dict(files=len(got),bytes=sum(got.values()))
want={l.split('\t')[0]:int(l.split('\t')[1]) for l in (A/'audit/PXD000561/bytes.tsv').read_text().splitlines()}
got={p.name:p.stat().st_size for p in (L/'PXD000561_mgf').rglob('*.mgf')}
assert got==want,('PXD000561',len(got),len(want),len(set(got)^set(want)))
res['PXD000561']=dict(files=len(got),bytes=sum(got.values()))
(out/'inputs_verified.json').write_text(json.dumps(res,indent=1));print(res,flush=True)
PY
echo "dataset,tool,threads,rep,wall_s,max_rss_kb" > $OUT/times.csv
run() { # ds tool threads rep cmd...
  local ds=$1 tool=$2 th=$3 rep=$4; shift 4; local d=$W/${ds}_${tool}_t${th}_r${rep}; mkdir -p $d
  ( cd $d && RAYON_NUM_THREADS=$th NUMBA_NUM_THREADS=$th OMP_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o $d/time.txt \
      taskset -c 0-$((th-1)) "$@" > $d/run.log 2>&1 )
  read wall rss < $d/time.txt; echo "$ds,$tool,$th,$rep,$wall,$rss" | tee -a $OUT/times.csv; rm -rf $d; }
for th in 1 2 4 8 16 40 80; do
  for rep in 0 1 2 3; do run PXD021518 redshift013 $th $rep $BIN -p proteomics $L/PXD021518 -o out.csv; done
done
run PXD000561 redshift013 80 0 $BIN -p proteomics $(find $L/PXD000561_mgf -name "*.mgf" | sort) -o out.csv
for th in 80 40 16 8 4; do run PXD000561 redshift013 $th 1 $BIN -p proteomics $(find $L/PXD000561_mgf -name "*.mgf" | sort) -o out.csv; done
for th in 1 2 4 8 16 40 80; do
  for rep in 0 1 2; do
    run PXD023047 falcon $th $rep "$MAMBA" run -r "$MAMBA_ROOT_PREFIX" -n falcon_013 falcon $L/PXD023047/*.mgf falcon_out --export_representatives
  done
done
touch $OUT/COMPLETE
