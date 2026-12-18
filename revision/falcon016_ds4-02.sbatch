#!/bin/bash
# Falcon 0.1.3 against RedshiftMS 0.1.6 (release build: CLI 8bef898, core 369f418) on the same node and day.
# ds4-02 (dual Xeon Gold 6230, 80 threads, same hardware as the paper's ds4-01, which is drained), exclusive,
# node-local inputs verified against the 9 November manifest.
#  - Falcon: paper invocation (falcon <mgf> out --export_representatives, defaults), shared falcon-env
#    (falcon-ms 0.1.3). PXD023047: warm-up + 3 at 80 threads, warm-up + 3 pinned to one CPU.
#    PXD021518: 2 runs pinned to one CPU (Falcon is fastest on one thread; its 80-thread time is the paper's).
#  - RedshiftMS 0.1.6 proteomics preset: PXD023047 and PXD021518 at 1, 40 and 80 threads, warm-up + 5.
#SBATCH --job-name=falcon016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=16:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/falcon016-%j.log
set -euo pipefail
L=/scratch/tbi/muhlir/oxidems_bench_data
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
OUT=$A/falcon016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/falcon016_$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
FALCON=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/falcon
RS=$W/redshift-ms; cp ${RS_BIN:-$A/bin/redshift-ms-0.1.6-8bef898} $RS
{ hostname; lscpu | grep -E 'Model name|^CPU\(s\)'; sha256sum $RS; $RS --version; echo "falcon $($FALCON --help >/dev/null 2>&1; /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python -c 'import falcon; print(falcon.__version__)')"; } | tee $OUT/provenance.txt
python3 - $L $OUT <<'PY'
import json, sys
from pathlib import Path
L, out = Path(sys.argv[1]), Path(sys.argv[2])
m = json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json'))
res = {}
for ds in ['PXD023047', 'PXD021518']:
    want = {Path(x['path']).name: x['bytes'] for x in m if x['dataset'] == ds}
    got = {p.name: p.stat().st_size for p in (L / ds).glob('*.mgf')}
    assert got == want, (ds, len(got), len(want))
    res[ds] = dict(files=len(got), bytes=sum(got.values()))
(out / 'inputs_verified.json').write_text(json.dumps(res, indent=1)); print(res)
PY
echo "dataset,tool,threads,rep,wall_s,max_rss_kb" > $OUT/times.csv
run() { # ds tool threads rep cmd...
  local ds=$1 tool=$2 th=$3 rep=$4; shift 4; local d=$W/${ds}_${tool}_t${th}_r${rep}; mkdir -p $d
  local cpus=0-$((th-1))
  ( cd $d && RAYON_NUM_THREADS=$th OMP_NUM_THREADS=$th NUMBA_NUM_THREADS=$th MKL_NUM_THREADS=$th OPENBLAS_NUM_THREADS=$th \
      /usr/bin/time -f "%e %M" -o $d/time.txt taskset -c $cpus "$@" > $d/run.log 2>&1 )
  read wall rss < $d/time.txt; echo "$ds,$tool,$th,$rep,$wall,$rss" | tee -a $OUT/times.csv
  [ "$rep" = 1 ] && [ -f $d/out.csv ] && cp $d/out.csv $OUT/${ds}_${tool}_t${th}.csv; rm -rf $d; true; }
# RedshiftMS 0.1.6 first (short)
for ds in PXD023047 PXD021518; do for th in 80 40 1; do for rep in $(seq 0 5); do
  run $ds redshift016 $th $rep $RS -p proteomics $L/$ds -o out.csv
done; done; done
# Falcon PXD023047
for th in 1 80; do for rep in 0 1 2 3; do
  run PXD023047 falcon $th $rep $FALCON $L/PXD023047/*.mgf falcon_out --export_representatives
done; done
# Falcon PXD021518, one CPU
for rep in 1 2; do
  run PXD021518 falcon 1 $rep $FALCON $L/PXD021518/*.mgf falcon_out --export_representatives
done
touch $OUT/COMPLETE
