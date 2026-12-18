#!/bin/bash
#SBATCH --job-name=rescore015
#SBATCH --partition=main
#SBATCH --nodelist=ds2-03
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261123/logs/rescore015-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/scr/kaldra/muhlir/cache/mpl
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python python rescore015.py "$1"
