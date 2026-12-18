#!/bin/bash
# Where does RedshiftMS 0.1.6 (release 8bef898, core 369f418) spend its time, next to 0.1.5 (1c9e00f)?
# Stack samples (eu-stack, all threads) and a /proc trace (cores busy, RSS) of profiling builds (release + debuginfo).
# Variants: v015 (0.1.5 preset), v016 (0.1.6 preset), v016old (0.1.6 code with the 0.1.5 preset settings).
# First checks that the profiling builds give the release builds' clusters (canonical hash).
#SBATCH --job-name=prof016b
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=6:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/prof016b-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data
CANON=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/canon_hash.py
OUT=$A/prof016b/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/prof016b_$SLURM_JOB_ID; mkdir -p $W/in561; trap 'rm -rf $W' EXIT
cp $A/bin/prof/redshift-ms-0.1.5-1c9e00f-profiling $W/p015; cp $A/bin/prof/redshift-ms-0.1.6-8bef898-profiling $W/p016
cp $A/bin/redshift-ms-0.1.5 $W/r015 2>/dev/null || cp /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/bin/redshift-ms-0.1.5 $W/r015
cp $A/bin/redshift-ms-0.1.6-8bef898 $W/r016
sha256sum $W/p015 $W/p016 $W/r015 $W/r016 | tee $OUT/provenance.txt
[ "$(find $L/PXD000561_mgf -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL 561 count"; exit 1; }
find $L/PXD000561_mgf -name '*.mgf' -exec ln -s {} $W/in561/ \;
for ds in PXD023047 PXD021518; do echo "$ds $(ls $L/$ds/*.mgf | wc -l) files"; done | tee -a $OUT/provenance.txt
OLD="-p proteomics -e 0.05 --linkage single --drop-unknown-charge"
args() { case $1 in v015) echo "$W/p015 -p proteomics";; v016) echo "$W/p016 -p proteomics";; v016old) echo "$W/p016 $OLD";;
  r015) echo "$W/r015 -p proteomics";; r016) echo "$W/r016 -p proteomics";; esac; }
hash() { uv run --no-project --with pandas python $CANON $1; }
# 0. equivalence of profiling and release builds
for v in r015 v015 r016 v016; do d=$W/eq_$v; mkdir -p $d; (cd $d && RAYON_NUM_THREADS=40 $(args $v) $L/PXD021518 -o out.csv >/dev/null 2>&1)
  echo "equiv PXD021518 $v $(hash $d/out.csv)" | tee -a $OUT/summary.txt; rm -rf $d; done
trace() { local pid=$1 out=$2 tck t0 p0=0; tck=$(getconf CLK_TCK); t0=$(date +%s.%N); echo "t cores rss_gb" > $out
  while kill -0 $pid 2>/dev/null; do local st rss t
    st=$(awk '{print $14+$15}' /proc/$pid/stat 2>/dev/null || true); [ -n "$st" ] || break
    rss=$(awk '/^VmRSS/{print $2}' /proc/$pid/status 2>/dev/null || true); [ -n "$rss" ] || rss=0; t=$(date +%s.%N)
    awk -v t=$t -v t0=$t0 -v st=$st -v p0=$p0 -v rss=$rss -v tck=$tck 'BEGIN{printf "%.2f %.2f %.2f\n", t-t0, (st-p0)/tck/0.2, rss/1048576}' >> $out || true
    p0=$st; sleep 0.2; done; }
stacks() { local pid=$1 out=$2 dt=$3 t0; t0=$(date +%s.%N)
  while kill -0 $pid 2>/dev/null; do echo "### $(echo "$(date +%s.%N) - $t0" | bc)"; eu-stack -p $pid 2>/dev/null || true; sleep $dt; done | gzip > $out; }
run() { # name variant threads input dt [extra]
  local name=$1 v=$2 th=$3 inp=$4 dt=$5; shift 5; local d=$W/run; rm -rf $d; mkdir -p $d/spill; cd $d
  RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o time.txt taskset -c 0-$((th-1)) $(args $v) "$@" $inp -o out.csv > stdout.log 2> stderr.log &
  local tp=$! pid=""; for i in $(seq 50); do pid=$(pgrep -P $tp -n 2>/dev/null || true); [ -n "$pid" ] && break; sleep 0.01; done
  [ -n "$pid" ] || pid=$tp
  trace $pid $OUT/trace_$name.txt & local trp=$!
  stacks $pid $OUT/stacks_$name.txt.gz $dt & local skp=$!
  wait $tp || true; wait $trp $skp || true
  echo "$name $v $th $(cat time.txt) $(hash out.csv)" | tee -a $OUT/summary.txt
  cp stdout.log $OUT/stdout_$name.log; cp stderr.log $OUT/stderr_$name.log; cd $W; }
# warm-up (page cache)
for ds in PXD023047 PXD021518; do (cd $W && RAYON_NUM_THREADS=80 $W/r016 -p proteomics $L/$ds -o /dev/null >/dev/null 2>&1 || true); done
# 1. single thread (clean CPU profile)
for v in v015 v016 v016old; do
  for r in 1 2 3; do run p23047_t1_${v}_r$r $v 1 $L/PXD023047 0.02; done
  run p21518_t1_$v $v 1 $L/PXD021518 0.2
done
# 2. 40 threads on PXD021518 (in-memory route)
for v in v015 v016 v016old; do for r in 1 2 3; do run p21518_t40_${v}_r$r $v 40 $L/PXD021518 0.1; done; done
# 3. full PXD000561, low-mem, 80 threads
LM="--low-mem-threshold 0 --spill-dir $W/run/spill"
for v in v015 v016; do run p561_t80_$v $v 80 $W/in561 1 $LM; done
touch $OUT/COMPLETE
