#!/bin/bash
#SBATCH --job-name=redshift-mtbls1311-prepare
#SBATCH --partition=main
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/logs/prepare-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-20261109/tmp
export OPENBLAS_NUM_THREADS=1
export RAYON_NUM_THREADS=2
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project --python /scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/falcon-env/bin/python python experiments/prepare_mtbls1311.py
