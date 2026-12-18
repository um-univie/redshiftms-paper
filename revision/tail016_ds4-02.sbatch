#!/bin/bash
# RedshiftMS 0.1.6 release (8bef898 / core 369f418) against the same CLI on the tail fixes (core perf/016-tail):
# parallel complete linkage + graph similarities for large groups, parallel spill-key sort (id tie-break),
# hasher copied instead of rebuilt, no scheduler thread without slow batches, partition files removed as read,
# shards removed in the background, output formatted per cluster. Wall time, peak RSS and canonical cluster hash,
# variants interleaved; one /proc trace per variant on PXD000561.
#SBATCH --job-name=tail016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=6:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/tail016-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data
CANON=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/canon_hash.py
OUT=$A/tail016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/tail016_$SLURM_JOB_ID; mkdir -p $W/in561; trap 'rm -rf $W' EXIT
cp $A/bin/redshift-ms-0.1.6-8bef898 $W/rel; cp $A/bin/variants/${TAILBIN:-redshift-ms-0.1.6-tail2} $W/tail
sha256sum $W/rel $W/tail | tee $OUT/provenance.txt
[ "$(find $L/PXD000561_mgf -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL 561 count"; exit 1; }
find $L/PXD000561_mgf -name '*.mgf' -exec ln -s {} $W/in561/ \;
for ds in PXD023047 PXD021518; do echo "$ds $(ls $L/$ds/*.mgf | wc -l) files"; done | tee -a $OUT/provenance.txt
echo "dataset,preset,variant,threads,rep,wall_s,max_rss_kb,hash" > $OUT/times.csv
trace() { local pid=$1 out=$2 tck t0 p0=0; tck=$(getconf CLK_TCK); t0=$(date +%s.%N); echo "t cores rss_gb" > $out
  while kill -0 $pid 2>/dev/null; do local st rss t t1
    st=$(awk '{print $14+$15}' /proc/$pid/stat 2>/dev/null || true); [ -n "$st" ] || break
    rss=$(awk '/^VmRSS/{print $2}' /proc/$pid/status 2>/dev/null || true); [ -n "$rss" ] || rss=0; t=$(date +%s.%N)
    awk -v t=$t -v t0=$t0 -v tp=${tprev:-$t0} -v st=$st -v p0=$p0 -v rss=$rss -v tck=$tck 'BEGIN{d=t-tp; if(d<=0)d=1; printf "%.2f %.2f %.2f\n", t-t0, (st-p0)/tck/d, rss/1048576}' >> $out || true
    p0=$st; tprev=$t; sleep 0.25; done; }
run() { # ds preset variant threads rep input tracefile [extra]
  local ds=$1 pr=$2 v=$3 th=$4 rep=$5 inp=$6 tr=$7; shift 7; local d=$W/run; rm -rf $d; mkdir -p $d/spill; cd $d
  RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o time.txt taskset -c 0-$((th-1)) $W/$v -p $pr "$@" $inp -o out.csv > stdout.log 2> stderr.log &
  local tp=$!
  if [ -n "$tr" ]; then local pid=""; for i in $(seq 100); do pid=$(pgrep -P $tp -n 2>/dev/null || true); [ -n "$pid" ] && break; sleep 0.01; done
    trace ${pid:-$tp} $OUT/$tr; fi
  wait $tp || { echo "FAIL $ds $pr $v $th $rep"; cat stderr.log; }
  read wall rss < time.txt
  local h=$(uv run --no-project --with pandas python $CANON out.csv)
  echo "$ds,$pr,$v,$th,$rep,$wall,$rss,$h" | tee -a $OUT/times.csv
  [ "$rep" = 1 ] && { head -3 out.csv > $OUT/head_${ds}_${pr}_$v.txt; cp stdout.log $OUT/stdout_${ds}_${pr}_${v}_t$th.log; }
  [ -d spill ] && [ -n "$(ls -A spill)" ] && echo "spill not empty: $ds $v $(find spill | wc -l)" | tee -a $OUT/notes.txt
  cd $W; }
LM="--low-mem-threshold 0 --spill-dir $W/run/spill"
for v in rel tail; do run PXD023047 proteomics $v 80 0 $L/PXD023047 ""; done   # warm-up
for rep in 1 2 3 4 5; do for v in rel tail; do
  run PXD023047 proteomics $v 40 $rep $L/PXD023047 ""
  run PXD021518 proteomics $v 40 $rep $L/PXD021518 ""
done; done
for rep in 1 2 3; do for v in rel tail; do run PXD023047 proteomics $v 1 $rep $L/PXD023047 ""; done; done
for v in rel tail; do run PXD021518 proteomics $v 1 1 $L/PXD021518 ""; done
run PXD000561 default rel 80 0 $W/in561 "" $LM   # warm-up
for rep in 1 2 3 4 5; do for v in rel tail; do
  tr=""; [ $rep = 1 ] && tr=trace_561_$v.txt
  run PXD000561 proteomics $v 80 $rep $W/in561 "$tr" $LM
done; done
for v in rel tail; do run PXD000561 default $v 80 1 $W/in561 "" $LM; done
touch $OUT/COMPLETE
