#!/bin/bash
# Routing variants of RedshiftMS 0.1.6 (core 8a5aa2e) on the full PXD000561 selection, low-mem hashed, 80 threads.
# The 0.1.5 merge kept main's dense/windowed routing (windowed from 8192 spectra and >= 4 tolerance widths,
# 4096-wide blocks); 0.1.5 itself used windowed edges from 256 spectra with 256-wide blocks. Both admit the
# same pairs, so outputs must be identical; this measures the cost. Variants (bin/variants/):
#   base            same commits, built the same way (control)
#   r256            WINDOWED_DENSE_MIN_SPECTRA 8192 -> 256
#   r256b256        + WINDOWED_EDGES_BLOCK_SIZE 4096 -> 256
#   r256b256nospan  + no span condition (0.1.5 routing)
#   sparse          complete linkage on graph similarities without the k x k matrix (branch perf/sparse-complete-linkage)
#   sparse_r256b256nospan  both
#   sparsepar[_r256b256nospan]  + clusters of a batch split in parallel
#SBATCH --job-name=route016
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=14:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/route016-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
L=/scratch/tbi/muhlir/oxidems_bench_data/PXD000561_mgf
OUT=$A/route016/$SLURM_JOB_ID; mkdir -p $OUT
W=/scratch/tbi/muhlir/route016_$SLURM_JOB_ID; mkdir -p $W/in $W/out; trap 'rm -rf $W' EXIT
VARIANTS=${VARIANTS:-base sparsepar r256b256nospan sparsepar_r256b256nospan r256 r256b256}
for v in $VARIANTS; do cp $A/bin/variants/redshift-ms-a95802b-$v $W/rs-$v; done
sha256sum $W/rs-* | tee $OUT/provenance.txt
[ "$(find $L -name '*.mgf' | wc -l)" -eq 2211 ] || { echo "FAIL input count"; exit 1; }
find $L -name '*.mgf' -exec ln -s {} $W/in/ \;
echo "variant,config,wall_s,max_rss_kb,rows,canon_hash" > $OUT/times.csv
run() { # variant config [extra...]
  local v=$1 c=$2; shift 2; local d=$W/run; rm -rf $d; mkdir -p $d/spill
  ( cd $d && RAYON_NUM_THREADS=80 /usr/bin/time -f "%e %M" -o time.txt $W/rs-$v -p proteomics \
      --low-mem-threshold 0 --spill-dir $d/spill "$@" $W/in -o out.csv > stdout.log 2> stderr.log )
  read wall rss < $d/time.txt
  local h; h=$(uv run --no-project --with pandas python /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/canon_hash.py $d/out.csv)
  echo "$v,$c,$wall,$rss,$(($(grep -vc '^#' $d/out.csv)-1)),$h" | tee -a $OUT/times.csv; }
run ${VARIANTS%% *} warmup --linkage single -e 0.05 --drop-unknown-charge
for v in $VARIANTS; do
  run $v old  --linkage single -e 0.05 --drop-unknown-charge
  run $v e03single --linkage single -e 0.3
  run $v preset
done
touch $OUT/COMPLETE
