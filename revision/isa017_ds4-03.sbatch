#!/bin/bash
# Instruction-set builds of the RedshiftMS 0.1.6 release on the benchmark hardware (Xeon Gold 6230, AVX-512):
# the official GitHub release assets for x86-64 (baseline), x86-64-v3 (avx2) and x86-64-v4 (avx512), and the
# locally built baseline binary used for the paper's 0.1.6 timings (a74736a). Interleaved, proteomics preset:
# PXD023047 on 1 thread (5 runs), PXD021518 at 40 threads (5), full PXD000561 low-mem at 80 threads (3).
# Rep 0 is a warm-up. Cluster hashes must agree across builds.
#SBATCH --job-name=isa017
#SBATCH --partition=main
#SBATCH --nodelist=ds4-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=8:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/isa017-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data
CANON=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/canon_hash.py
OUT=$A/isa017/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/isa017_$SLURM_JOB_ID; mkdir -p $W/in561; trap 'rm -rf $W' EXIT
R=$A/bin/release-v0.1.6
cp $R/redshift-ms-linux-x86_64 $W/base; cp $R/redshift-ms-linux-x86_64-avx2 $W/avx2; cp $R/redshift-ms-linux-x86_64-avx512 $W/avx512
cp $A/bin/redshift-ms-0.1.6-a74736a $W/local
{ hostname; lscpu | grep -E 'Model name|Flags' | sed 's/Flags:.*\(avx512[a-z]*\).*/avx512 present/'; sha256sum $W/base $W/avx2 $W/avx512 $W/local; } | tee $OUT/provenance.txt
[ -f $L/STAGED_OK ] || [ "$(find $L/PXD000561_mgf -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL 561 count"; exit 1; }
find $L/PXD000561_mgf -name '*.mgf' -exec ln -s {} $W/in561/ \;
echo "dataset,build,threads,rep,wall_s,max_rss_kb,hash" > $OUT/times.csv
run() { # ds input threads rep build [extra]
  local ds=$1 inp=$2 th=$3 rep=$4 b=$5; shift 5; local d=$W/run; rm -rf $d; mkdir -p $d/spill; cd $d
  RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o time.txt taskset -c 0-$((th-1)) $W/$b -p proteomics "$@" $inp -o out.csv > run.log 2>&1 || echo "FAIL $ds $b $rep"
  read wall rss < time.txt; local h=NA; [ "$rep" = 1 ] && h=$(uv run --no-project --with pandas python $CANON out.csv)
  echo "$ds,$b,$th,$rep,$wall,$rss,$h" | tee -a $OUT/times.csv; cd $W; }
for rep in 0 1 2 3 4 5; do for b in base avx2 avx512 local; do run PXD023047 $L/PXD023047 1 $rep $b; done; done
for rep in 0 1 2 3 4 5; do for b in base avx2 avx512 local; do run PXD021518 $L/PXD021518 40 $rep $b; done; done
LM="--low-mem-threshold 0 --spill-dir $W/run/spill"
for rep in 0 1 2 3; do for b in base avx2 avx512 local; do run PXD000561 $W/in561 80 $rep $b $LM; done; done
touch $OUT/COMPLETE
