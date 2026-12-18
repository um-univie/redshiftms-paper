#!/bin/bash
# Empirical complexity of Falcon's per-bucket IVF search (faiss 1.8.0 from the Falcon env).
#SBATCH --job-name=falcon-complexity
#SBATCH --partition=main
#SBATCH --nodelist=ds4-02
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=0
#SBATCH --time=10:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/falcon-complexity-%j.log
set -euo pipefail
A=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123
PY=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python
S=/scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/falcon_ivf_complexity.py
OUT=$A/falcon_complexity/$SLURM_JOB_ID; mkdir -p $OUT; cd $OUT
lscpu | grep -E 'Model name|^CPU\(s\)' > provenance.txt; sha256sum $S >> provenance.txt
OMP_NUM_THREADS=80 OPENBLAS_NUM_THREADS=80 $PY -I $S t80.csv 50,1000,2000,5000,10000,20000,50000,100000,200000 80 > t80.log
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 0 $PY -I $S t1.csv 50,1000,2000,5000,10000,20000,50000 1 > t1.log
touch COMPLETE
