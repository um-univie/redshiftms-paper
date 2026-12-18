#!/bin/bash
# Synthetic crossover: exact windowed matmul vs IVF kNN inside one dense precursor window
# (src_knn/oxidems/examples/knn_crossover.rs). Exclusive node, same CPU model as the paper node.
#SBATCH --job-name=knn-crossover
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=10:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/knn-crossover-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
OUT=$A/knn_crossover/$SLURM_JOB_ID; mkdir -p $OUT
B=$A/bin/knn_crossover
{ lscpu | grep -E 'Model name|^CPU\(s\)'; sha256sum $B; sha256sum $A/src_knn/oxidems/examples/knn_crossover.rs; } > $OUT/provenance.txt
for seed in 1 2; do
  for k in 64 128; do
    RAYON_NUM_THREADS=80 $B 1000,2000,5000,10000,20000,50000,100000,200000 $k 0.05 $seed > $OUT/t80_k${k}_s${seed}.csv
    RAYON_NUM_THREADS=1 taskset -c 0 $B 1000,2000,5000,10000,20000,50000 $k 0.05 $seed > $OUT/t1_k${k}_s${seed}.csv
  done
done
touch $OUT/COMPLETE
