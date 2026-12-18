#!/bin/bash
# Thread utilisation of the RedshiftMS 0.1.6 release (tag v0.1.6, CLI a74736a, oxidems 0.3.2), and whether the
# node-local disk limits it. Every 0.5 s: cores in use (utime+stime), bytes read and written by the process
# (/proc/PID/io read_bytes/write_bytes, i.e. real disk traffic), threads running (R) and in uninterruptible
# wait (D) from /proc/PID/task/*/stat, RSS and the node's Dirty+Writeback memory. Full PXD000561 (low-mem)
# with the proteomics and default presets, spill directory on the node-local disk and on /dev/shm (tmpfs);
# PXD021518 (in-memory route); proteomics thread sweep 40/20/10 on PXD000561.
# Then the thread_bench protocol (run_thread_bench.py, default preset, low-mem) for the scaling figure.
#SBATCH --job-name=util017
#SBATCH --partition=main
#SBATCH --nodelist=ds4-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=8:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/util017-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data
OUT=$A/util017/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/util017_$SLURM_JOB_ID; mkdir -p $W/in561; SHM=/dev/shm/util017_$SLURM_JOB_ID; trap 'rm -rf $W $SHM' EXIT
BIN=$W/rs; cp ${BIN_SRC:-$A/bin/redshift-ms-0.1.6-a74736a} $BIN; sha256sum $BIN | tee $OUT/provenance.txt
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
  local pid=$1 out=$2 tck t0 p0=0 r0=0 w0=0
  tck=$(getconf CLK_TCK); t0=$(date +%s.%N)
  echo "t cores read_mb write_mb rss_gb run_thr d_thr dirty_wb_mb" > $out
  while kill -0 $pid 2>/dev/null; do
    local st rd wr rss t states dw
    st=$(awk '{print $14+$15+$16+$17}' /proc/$pid/stat 2>/dev/null || true); [ -n "$st" ] || break
    rd=$(awk '/^read_bytes/{print $2}' /proc/$pid/io 2>/dev/null || true); [ -n "$rd" ] || rd=$r0
    wr=$(awk '/^write_bytes/{print $2}' /proc/$pid/io 2>/dev/null || true); [ -n "$wr" ] || wr=$w0
    rss=$(awk '/^VmRSS/{print $2}' /proc/$pid/status 2>/dev/null || true); [ -n "$rss" ] || rss=0
    states=$(cat /proc/$pid/task/*/stat 2>/dev/null | awk '{s=$0; sub(/.*\) /,"",s); split(s,a," "); if(a[1]=="R")r++; if(a[1]=="D")d++} END{print r+0, d+0}') || states="0 0"
    dw=$(awk '/^(Dirty|Writeback):/{s+=$2} END{print s/1024}' /proc/meminfo) || dw=0
    t=$(date +%s.%N)
    awk -v t=$t -v t0=$t0 -v st=$st -v p0=$p0 -v rd=$rd -v r0=$r0 -v wr=$wr -v w0=$w0 -v rss=$rss -v tck=$tck -v states="$states" -v dw=$dw \
      'BEGIN{printf "%.1f %.2f %.1f %.1f %.2f %s %.0f\n", t-t0, (st-p0)/tck/0.5, (rd-r0)/1048576, (wr-w0)/1048576, rss/1048576, states, dw}' >> $out || true
    p0=$st; r0=$rd; w0=$wr; sleep 0.5
  done; }
run() { # name threads input [extra...]
  local name=$1 th=$2 inp=$3; shift 3; local d=$W/run; rm -rf $d $SHM; mkdir -p $d/spill $SHM/spill
  cd $d
  RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o time.txt $BIN "$@" $inp -o out.csv > stdout.log 2> stderr.log &
  local tp=$!; sleep 0.3
  local pid; pid=$(pgrep -P $tp -n) || pid=$tp
  trace $pid $OUT/trace_$name.txt
  wait $tp || true
  echo "$name $th $(cat time.txt) $(grep -vc '^#' out.csv) $(uv run --no-project --with pandas python /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/canon_hash.py out.csv)" | tee -a $OUT/summary.txt
  cp stdout.log $OUT/stdout_$name.log; cp stderr.log $OUT/stderr_$name.log; cd $W; }
LM="--low-mem-threshold 0 --spill-dir $W/run/spill"
LMS="--low-mem-threshold 0 --spill-dir $SHM/spill"
{ lsblk -d -o NAME,ROTA,SIZE,MODEL; df -h /scratch/tbi /dev/shm; free -g; } > $OUT/node_storage.txt 2>&1 || true
[ -n "${SKIP_WARMUP:-}" ] || run warmup 80 $W/in561 -p default $LM
for rep in 1 2; do
  run p561_proteomics_t80_disk_r$rep 80 $W/in561 -p proteomics $LM
  run p561_proteomics_t80_shm_r$rep 80 $W/in561 -p proteomics $LMS
  run p561_default_t80_disk_r$rep 80 $W/in561 -p default $LM
  run p561_default_t80_shm_r$rep 80 $W/in561 -p default $LMS
done
run p21518_proteomics_t80 80 $L/PXD021518 -p proteomics
for th in 40 20 10; do run p561_proteomics_t$th $th $W/in561 -p proteomics $LM; done
touch $OUT/COMPLETE_UTIL
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/run_thread_bench.py PXD021518 1,2,4,8,16,40,80 2 lowmem_dir v016=$BIN
uv run --no-project python experiments/run_thread_bench.py PXD000561 8,16,40,80 1 lowmem_dir v016=$BIN
touch $OUT/COMPLETE
