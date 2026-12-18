#!/bin/bash
# RedshiftMS 0.1.6 release against the tail fixes (tail3: parallel graph similarities, parallel spill-key sort with
# id tie-break, hasher copied, no scheduler thread without slow batches, partition files removed as read, output per
# cluster) and the same without the sort change (tail3-oldsort). Interleaved; PXD000561 proteomics preset x5,
# PXD021518 at 40 threads x3; cluster differences of PXD000561 against the release.
#SBATCH --job-name=tail016b
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=6:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/tail016b-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data
E=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments
OUT=$A/tail016b/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/tail016b_$SLURM_JOB_ID; mkdir -p $W/in561 $W/keep; trap 'rm -rf $W' EXIT
cp $A/bin/redshift-ms-0.1.6-8bef898 $W/rel; cp $A/bin/variants/redshift-ms-0.1.6-tail3 $W/tail3; cp $A/bin/variants/redshift-ms-0.1.6-tail3-oldsort $W/oldsort
sha256sum $W/rel $W/tail3 $W/oldsort | tee $OUT/provenance.txt
[ "$(find $L/PXD000561_mgf -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL 561 count"; exit 1; }
find $L/PXD000561_mgf -name '*.mgf' -exec ln -s {} $W/in561/ \;
echo "dataset,variant,threads,rep,wall_s,max_rss_kb,hash" > $OUT/times.csv
run() { # ds variant threads rep input [extra]
  local ds=$1 v=$2 th=$3 rep=$4 inp=$5; shift 5; local d=$W/run; rm -rf $d; mkdir -p $d/spill; cd $d
  RAYON_NUM_THREADS=$th /usr/bin/time -f "%e %M" -o time.txt taskset -c 0-$((th-1)) $W/$v -p proteomics "$@" $inp -o out.csv > stdout.log 2> stderr.log || { echo "FAIL $ds $v"; cat stderr.log; }
  read wall rss < time.txt
  local h=$(uv run --no-project --with pandas python $E/canon_hash.py out.csv)
  echo "$ds,$v,$th,$rep,$wall,$rss,$h" | tee -a $OUT/times.csv
  [ "$rep" = 1 ] && [ "$ds" = PXD000561 ] && mv out.csv $W/keep/$v.csv
  cd $W; }
LM="--low-mem-threshold 0 --spill-dir $W/run/spill"
for v in rel tail3; do run PXD021518 $v 40 0 $L/PXD021518; done
for rep in 1 2 3; do for v in rel tail3 oldsort; do run PXD021518 $v 40 $rep $L/PXD021518; done; done
run PXD000561 rel 80 0 $W/in561 $LM
for rep in 1 2 3 4 5; do for v in rel tail3 oldsort; do run PXD000561 $v 80 $rep $W/in561 $LM; done; done
for v in tail3 oldsort; do echo "== rel vs $v"; uv run --no-project --with pandas --with scikit-learn python $E/compare_clusters.py $W/keep/rel.csv $W/keep/$v.csv; done | tee $OUT/compare.txt
touch $OUT/COMPLETE
