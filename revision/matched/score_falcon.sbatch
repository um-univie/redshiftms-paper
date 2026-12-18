#!/bin/bash
#SBATCH --job-name=matched-falcon-score
#SBATCH --partition=main
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/scr/kaldra/muhlir/playground/slurm/matched/falcon-score-%j.log
set -euo pipefail
export UV_CACHE_DIR=/scr/kaldra/muhlir/cache/uv
uv run --no-project --with pandas --with numpy python /scr/kaldra/muhlir/projects/redshiftms-manuscript/experiments/matched/score_falcon.py \
  /scr/kaldra/muhlir/artifacts/redshiftms-matched-20261212/quality/falcon_default.csv
