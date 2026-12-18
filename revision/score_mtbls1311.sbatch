#!/bin/bash
#SBATCH --job-name=redshift-mtbls1311-score
#SBATCH --partition=main
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-labels-20261110/logs/score-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
export TMPDIR=/scr/kaldra/muhlir/artifacts/redshiftms-mtbls1311-labels-20261110/tmp
cd /scr/kaldra/muhlir/projects/redshiftms-manuscript
uv run --no-project python experiments/score_mtbls1311.py
