#!/bin/bash
# Regression and thread-count check on the paper's own benchmark node (ds4-01, Xeon Gold 6230,
# 80 threads), using the node-local inputs and Falcon environment staged for the paper.
#  - RedshiftMS: paper binary (built on this node 4 Aug, sha256 a9ae3849...) vs archived 0.1.2
#    (fd51eec + 427eb43) vs 0.1.3 candidate; 1 and 80 threads; warm-up + repeats.
#  - Falcon 0.1.3: exactly the paper's invocation (CLI via micromamba, --export_representatives,
#    all threads) and the same pinned to one CPU.
# Inputs are verified (names + bytes) against the 9 November manifest before any run.
#SBATCH --job-name=ds4-regression
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=10:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/ds4-regression-%j.log
set -euo pipefail
L=/scratch/tbi/muhlir/oxidems_bench_data
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OUT=$A/ds4_regression/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/ds4_regression_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
declare -A BIN=([paper]=$L/src/redshiftms/target/release/redshift-ms
                [v012]=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/target/release/redshift-ms
                [v013]=$A/bin/redshift-ms-0.1.3-candidate)
MAMBA="$L/ms-cluster-benchmark/.bin/micromamba"; export MAMBA_ROOT_PREFIX="$L/ms-cluster-benchmark/.micromamba"
{ lscpu | grep -E 'Model name|^CPU\(s\)'; for k in paper v012 v013; do echo "$k $(sha256sum ${BIN[$k]})"; ${BIN[$k]} --version; done; } > $OUT/provenance.txt
# Verify inputs.
uv run --no-project python - "$L" "$OUT" <<'PY'
import json,sys
from pathlib import Path
L,out=Path(sys.argv[1]),Path(sys.argv[2])
m=json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json'))
res={}
for ds in ['PXD023047','PXD021518']:
    want={Path(x['path']).name:x['bytes'] for x in m if x['dataset']==ds}
    got={p.name:p.stat().st_size for p in (L/ds).rglob('*.mgf')}
    assert got==want,(ds,len(got),len(want),set(want)^set(got))
    res[ds]=dict(files=len(got),bytes=sum(got.values()))
(out/'inputs_verified.json').write_text(json.dumps(res,indent=1));print(res)
PY
echo "dataset,tool,threads,rep,wall_s,max_rss_kb" > $OUT/times.csv
run() { # ds tool threads rep cmd...
  local ds=$1 tool=$2 th=$3 rep=$4; shift 4; local d=$W/${ds}_${tool}_t${th}_r${rep}; mkdir -p $d
  local cpus=0-79; [ "$th" = 1 ] && cpus=0
  ( cd $d && RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o $d/time.txt taskset -c $cpus "$@" > $d/run.log 2>&1 )
  read wall rss < $d/time.txt; echo "$ds,$tool,$th,$rep,$wall,$rss" | tee -a $OUT/times.csv
  [ "$rep" = 1 ] && [ -f $d/out.csv ] && cp $d/out.csv $OUT/${ds}_${tool}_t${th}.csv; rm -rf $d/falcon_out* $d/out.csv; }
for ds in PXD023047 PXD021518; do
  reps=5; [ $ds = PXD021518 ] && reps=3
  for th in 80 1; do
    for rep in $(seq 0 $reps); do      # rep 0 = warm-up
      for k in paper v012 v013; do run $ds $k $th $rep ${BIN[$k]} -p proteomics $L/$ds -o out.csv; done
    done
  done
done
# Falcon on PXD023047, paper invocation; warm-up + 3 at 80 threads, 3 pinned to one CPU.
for th in 80 1; do
  for rep in 0 1 2 3; do
    run PXD023047 falcon $th $rep env OMP_NUM_THREADS=$([ $th = 1 ] && echo 1 || echo 80) NUMBA_NUM_THREADS=$th \
      "$MAMBA" run -r "$MAMBA_ROOT_PREFIX" -n falcon_013 falcon $L/PXD023047/*.mgf falcon_out --export_representatives
  done
done
touch $OUT/COMPLETE
