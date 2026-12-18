#!/bin/bash
# Thread utilisation over time for RedshiftMS (core main 1653f8d): every 0.5 s the cores in use
# (utime+stime from /proc/PID/stat), bytes read (/proc/PID/io) and RSS. Full PXD000561 (low-mem) with the
# proteomics and default presets, PXD021518 (in-memory route) with the proteomics preset, 80 threads.
# Then a thread sweep of the proteomics preset on PXD000561 to see scaling.
#SBATCH --job-name=util016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=8:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/util016-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data
OUT=$A/util016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/util016_$SLURM_JOB_ID; mkdir -p $W/in561; trap 'rm -rf $W' EXIT
BIN=$W/rs; cp ${BIN_SRC:-$A/bin/redshift-ms-a95802b-core1653f8d} $BIN; sha256sum $BIN | tee $OUT/provenance.txt
[ "$(find $L/PXD000561_mgf -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL 561 count"; exit 1; }
find $L/PXD000561_mgf -name '*.mgf' -exec ln -s {} $W/in561/ \;
# PXD021518: stage the 32 benchmark files (same manifest as the comparison table) and verify sizes
mkdir -p $L/PXD021518
python3 - $L/PXD021518 <<'PY'
import json, shutil, sys
from pathlib import Path
d = Path(sys.argv[1])
m = [e for e in json.load(open('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json')) if e['dataset'] == 'PXD021518']
for e in m:
    t = d / Path(e['path']).name
    if not t.exists() or t.stat().st_size != e['bytes']: shutil.copy(e['path'], t)
assert {p.name: p.stat().st_size for p in d.glob('*.mgf')} == {Path(e['path']).name: e['bytes'] for e in m}
print('PXD021518 verified', len(m))
PY
trace() { # pid out
  local pid=$1 out=$2 tck t0 p0=0 r0=0
  tck=$(getconf CLK_TCK); t0=$(date +%s.%N)
  echo "t cores read_mb rss_gb" > $out
  while kill -0 $pid 2>/dev/null; do
    local st io rss t
    st=$(awk '{print $14+$15+$16+$17}' /proc/$pid/stat 2>/dev/null || true); [ -n "$st" ] || break
    io=$(awk '/^read_bytes/{print $2}' /proc/$pid/io 2>/dev/null || true); [ -n "$io" ] || io=$r0
    rss=$(awk '/^VmRSS/{print $2}' /proc/$pid/status 2>/dev/null || true); [ -n "$rss" ] || rss=0
    t=$(date +%s.%N)
    awk -v t=$t -v t0=$t0 -v st=$st -v p0=$p0 -v io=$io -v r0=$r0 -v rss=$rss -v tck=$tck \
      'BEGIN{printf "%.1f %.2f %.1f %.2f\n", t-t0, (st-p0)/tck/0.5, (io-r0)/1048576, rss/1048576}' >> $out || true
    p0=$st; r0=$io; sleep 0.5
  done; }
run() { # name threads input [extra...]
  local name=$1 th=$2 inp=$3; shift 3; local d=$W/run; rm -rf $d; mkdir -p $d/spill
  cd $d
  RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o time.txt $BIN "$@" $inp -o out.csv > stdout.log 2> stderr.log &
  local tp=$!; sleep 0.3
  local pid; pid=$(pgrep -P $tp -n) || pid=$tp
  trace $pid $OUT/trace_$name.txt
  wait $tp || true
  echo "$name $th $(cat time.txt) $(grep -vc '^#' out.csv) $(uv run --no-project --with pandas python /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/canon_hash.py out.csv)" | tee -a $OUT/summary.txt
  cp stdout.log $OUT/stdout_$name.log; cp stderr.log $OUT/stderr_$name.log; cd $W; }
LM="--low-mem-threshold 0 --spill-dir $W/run/spill"
[ -n "${SKIP_WARMUP:-}" ] || run warmup 80 $W/in561 -p default $LM
run p561_proteomics_t80 80 $W/in561 -p proteomics $LM
run p561_default_t80 80 $W/in561 -p default $LM
run p21518_proteomics_t80 80 $L/PXD021518 -p proteomics
run p21518_proteomics_t80_exact 80 $L/PXD021518 -p proteomics --exact
for th in 40 20 10; do run p561_proteomics_t$th $th $W/in561 -p proteomics $LM; done
touch $OUT/COMPLETE
