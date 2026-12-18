#!/bin/bash
# PXD004452 acquisition-mode audit; its MGF files exist only on ds4-01's node-local disk.
#SBATCH --job-name=acq-4452
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/acq-4452-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
L=/scratch/tbi/muhlir/oxidems_bench_data
LIST=$L/input_lists/PXD004452.txt
test -s $LIST
D=$(dirname "$(head -1 $LIST)")
echo "list $(wc -l < $LIST) files; first dir $D"
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments
mkdir -p /scr/kaldra/muhlir/tmp/acq4452; rm -f /scr/kaldra/muhlir/tmp/acq4452/*
head -200 $LIST | xargs -I{} ln -s {} /scr/kaldra/muhlir/tmp/acq4452/
uv run --no-project python acquisition_mode_audit.py /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/acq_mode/acquisition_mode_pxd004452.csv \
  "PXD004452=/scr/kaldra/muhlir/tmp/acq4452/*.mgf"
