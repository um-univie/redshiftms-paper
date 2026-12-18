#!/bin/bash
# Pairwise-similarity kernels by matrix size on the benchmark hardware (AVX-512): SYRK-style triangular product
# and full SGEMM on 800-d hashed vectors (sequential and rayon), the windowed search, and sparse A*A^T on binned
# peaks (faer sparse_sparse_matmul), on contiguous mass-sorted charge-2 spectra of PXD021518 (n = 256..32768).
# Test binary: core perf/016-tail + kernel_bench test (oxidems 0.3.2 code).
#SBATCH --job-name=kernelbench
#SBATCH --partition=main
#SBATCH --nodelist=ds4-03
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=4:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127/logs/kernelbench-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261127
OUT=$A/kernelbench/$SLURM_JOB_ID; mkdir -p $OUT
B=$A/bin/prof/kernel_bench-0.3.2; sha256sum $B | tee $OUT/provenance.txt; lscpu | grep 'Model name' >> $OUT/provenance.txt
cd /scr/kaldra/muhlir/tmp/corevar/tail
BENCH_MGF_DIR=/scratch/tbi/muhlir/oxidems_bench_data/PXD021518 RAYON_NUM_THREADS=80 $B kernel_bench --ignored --nocapture --test-threads=1 2>&1 \
  | grep -vE '^Processing' | tee $OUT/run.log
grep -E '^[0-9]+,' $OUT/run.log | sed '1i n,kernel,seconds,result_density' > $OUT/kernels.csv
touch $OUT/COMPLETE
